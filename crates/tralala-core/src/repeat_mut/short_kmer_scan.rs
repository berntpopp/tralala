//! Fast 3-part junction/core `k`-mer scanner, boundary-group builder, and homopolymer control indexer.

use rustc_hash::{FxHashMap, FxHashSet};

use crate::catalog::{LocusSpec, UnitDef};
use crate::num::usize_to_f64;
use crate::repeat_mut::short_index::{HeadEdit, ShortKmerRole};
use crate::repeat_mut::short_tpl::MutantUnitTemplate;
use crate::seq::for_each_canonical_kmer;

pub(crate) struct ChainTopology {
    pub(crate) valid_prev: Vec<Vec<usize>>,
    pub(crate) valid_next: Vec<Vec<usize>>,
    pub(crate) has_prev: Vec<bool>,
    pub(crate) has_next: Vec<bool>,
    pub(crate) cyclic: Vec<bool>,
}

pub(crate) struct BuildEnv<'a> {
    pub(crate) units: &'a [UnitDef],
    pub(crate) topo: ChainTopology,
    pub(crate) dedup_tails: Vec<Vec<Vec<u8>>>,
    pub(crate) dedup_heads: Vec<Vec<Vec<u8>>>,
    pub(crate) all_tails: Vec<Vec<u8>>,
    pub(crate) all_heads: Vec<Vec<u8>>,
    pub(crate) k: usize,
    pub(crate) filter_set: FxHashSet<u64>,
    pub(crate) roles: FxHashMap<u64, Vec<ShortKmerRole>>,
    pub(crate) templates: Vec<MutantUnitTemplate>,
    pub(crate) head_edits: Vec<HeadEdit>,
}

pub(crate) fn push_role(
    map: &mut FxHashMap<u64, Vec<ShortKmerRole>>,
    kmer: u64,
    role: ShortKmerRole,
) {
    let list = map.entry(kmer).or_default();
    if !list.contains(&role) {
        list.push(role);
    }
}

pub(crate) fn compute_chain_topology(
    units_len: usize,
    trans_sparse: &[Vec<(u16, f64)>],
) -> ChainTopology {
    let mut cyclic = vec![false; units_len];
    for s in 0..units_len {
        let mut vis = vec![false; units_len];
        let mut st: Vec<usize> = trans_sparse[s]
            .iter()
            .map(|&(d, _)| usize::from(d))
            .collect();
        while let Some(c) = st.pop() {
            if c == s {
                cyclic[s] = true;
                break;
            }
            if !vis[c] {
                vis[c] = true;
                st.extend(trans_sparse[c].iter().map(|&(n, _)| usize::from(n)));
            }
        }
    }
    let (mut valid_next, mut valid_prev) =
        (vec![Vec::new(); units_len], vec![Vec::new(); units_len]);
    for (u, row) in trans_sparse.iter().enumerate() {
        for &(dst, _) in row {
            let d = usize::from(dst);
            if !valid_next[u].contains(&d) {
                valid_next[u].push(d);
            }
            if !valid_prev[d].contains(&u) {
                valid_prev[d].push(u);
            }
        }
    }
    let raw_prev: Vec<bool> = valid_prev.iter().map(|v| !v.is_empty()).collect();
    let raw_next: Vec<bool> = valid_next.iter().map(|v| !v.is_empty()).collect();
    let has_prev: Vec<bool> = (0..units_len)
        .map(|u| raw_prev[u] || !raw_next[u])
        .collect();
    let has_next: Vec<bool> = (0..units_len)
        .map(|u| raw_next[u] || !raw_prev[u])
        .collect();
    let hubs: Vec<usize> = (0..units_len).filter(|&i| cyclic[i]).collect();
    let fallback: Vec<usize> = if hubs.is_empty() {
        (0..units_len).collect()
    } else {
        hubs
    };
    for u in 0..units_len {
        if valid_next[u].is_empty() {
            valid_next[u].clone_from(&fallback);
        }
        if valid_prev[u].is_empty() {
            valid_prev[u].clone_from(&fallback);
        }
    }
    ChainTopology {
        valid_prev,
        valid_next,
        has_prev,
        has_next,
        cyclic,
    }
}

pub(crate) fn dedup_unit_slices(
    units: &[UnitDef],
    indices: &[usize],
    len: usize,
    is_tail: bool,
) -> Vec<Vec<u8>> {
    let mut seen = FxHashSet::default();
    let mut out = Vec::new();
    for &idx in indices {
        let seq = &units[idx].seq;
        let sl = if is_tail {
            &seq[seq.len().saturating_sub(len)..]
        } else {
            &seq[..seq.len().min(len)]
        };
        if !sl.is_empty() && seen.insert(sl.to_vec()) {
            out.push(sl.to_vec());
        }
    }
    out
}

pub(crate) fn collect_wt_and_decoy_filter(
    locus: &LocusSpec,
    units: &[UnitDef],
    k: usize,
) -> FxHashSet<u64> {
    let mut set = FxHashSet::default();
    let mut buf = Vec::with_capacity(160);
    for u in units {
        for v in units {
            buf.clear();
            buf.extend_from_slice(&u.seq);
            buf.extend_from_slice(&v.seq);
            for_each_canonical_kmer(&buf, k, |_, km, _| {
                set.insert(km);
            });
        }
    }
    for decoy in &locus.decoy_sequences {
        for_each_canonical_kmer(decoy, k, |_, km, _| {
            set.insert(km);
        });
    }
    set
}

fn register_junction_pair(
    tail: &[u8],
    head: &[u8],
    k: usize,
    interior_kmers: &FxHashSet<u64>,
    roles_and_gid: (&mut FxHashMap<u64, Vec<ShortKmerRole>>, u16),
) -> usize {
    let (roles, g_id) = roles_and_gid;
    let mut junc = Vec::with_capacity(tail.len() + head.len());
    junc.extend_from_slice(tail);
    junc.extend_from_slice(head);
    let mut w = 0_usize;
    for_each_canonical_kmer(&junc, k, |_, km, _| {
        if !interior_kmers.contains(&km) {
            push_role(roles, km, ShortKmerRole::Boundary(g_id));
            w += 1;
        }
    });
    w
}

fn collect_interior_cyclic_kmers(
    units: &[UnitDef],
    trans_sparse: &[Vec<(u16, f64)>],
    cyclic: &[bool],
    k: usize,
) -> FxHashSet<u64> {
    let mut interior = FxHashSet::default();
    let mut buf = Vec::with_capacity(160);
    for (u_i, row) in trans_sparse.iter().enumerate().filter(|&(i, _)| cyclic[i]) {
        for &(v_u16, _) in row.iter().filter(|&&(v, _)| cyclic[usize::from(v)]) {
            buf.clear();
            buf.extend_from_slice(&units[u_i].seq);
            buf.extend_from_slice(&units[usize::from(v_u16)].seq);
            for_each_canonical_kmer(&buf, k, |_, km, _| {
                interior.insert(km);
            });
        }
    }
    interior
}

pub(crate) fn build_boundary_groups(
    units: &[UnitDef],
    trans_sparse: &[Vec<(u16, f64)>],
    end_states: &[u16],
    env: &mut BuildEnv<'_>,
) -> (usize, f64) {
    let k = env.k;
    let interior_kmers = collect_interior_cyclic_kmers(units, trans_sparse, &env.topo.cyclic, k);
    let (mut group_cnt, mut total_win) = (0_usize, 0_usize);
    for (u_i, row) in trans_sparse.iter().enumerate() {
        if env.topo.cyclic[u_i] || row.is_empty() {
            continue;
        }
        let g_id = u16::try_from(group_cnt).unwrap_or(0);
        let tail = &units[u_i].seq[units[u_i].seq.len().saturating_sub(k - 1)..];
        let mut best_w = 0_usize;
        for &(v_u16, _) in row {
            let v_seq = &units[usize::from(v_u16)].seq;
            let head = &v_seq[..v_seq.len().min(k - 1)];
            best_w = best_w.max(register_junction_pair(
                tail,
                head,
                k,
                &interior_kmers,
                (&mut env.roles, g_id),
            ));
        }
        if best_w > 0 {
            group_cnt += 1;
            total_win += best_w;
        }
    }
    if end_states.len() == 1 && !env.topo.cyclic[usize::from(end_states[0])] {
        let sink = usize::from(end_states[0]);
        let g_id = u16::try_from(group_cnt).unwrap_or(0);
        let head = &units[sink].seq[..units[sink].seq.len().min(k - 1)];
        let mut best_w = 0_usize;
        for (u_i, row) in trans_sparse.iter().enumerate() {
            if row.iter().any(|&(d, _)| usize::from(d) == sink) {
                let tail = &units[u_i].seq[units[u_i].seq.len().saturating_sub(k - 1)..];
                best_w = best_w.max(register_junction_pair(
                    tail,
                    head,
                    k,
                    &interior_kmers,
                    (&mut env.roles, g_id),
                ));
            }
        }
        if best_w > 0 {
            group_cnt += 1;
            total_win += best_w;
        }
    }
    let avg = if group_cnt > 0 {
        usize_to_f64(total_win) / usize_to_f64(group_cnt)
    } else {
        usize_to_f64(k - 1)
    };
    (group_cnt, avg)
}

pub(crate) fn build_minus_one_seq(
    wt_seq: &[u8],
    diff_l0: usize,
    net_len: i32,
    mut_seq: &[u8],
) -> Option<Vec<u8>> {
    if net_len != 1 || mut_seq.len() != wt_seq.len() + 1 {
        return None;
    }
    let ins_b = *mut_seq.get(diff_l0)?;
    let del_pos = if diff_l0 < wt_seq.len() && wt_seq[diff_l0] == ins_b {
        Some(diff_l0)
    } else if diff_l0 > 0 && wt_seq[diff_l0 - 1] == ins_b {
        Some(diff_l0 - 1)
    } else {
        None
    }?;
    let mut out = wt_seq.to_vec();
    out.remove(del_pos);
    Some(out)
}

#[inline]
fn kmer_spans_bounds(x: isize, k_i: isize, anc_l: isize, anc_r: isize, both: bool) -> bool {
    if both {
        x <= anc_l && x + k_i >= anc_r
    } else {
        x + k_i > anc_l && x < anc_r
    }
}

fn collect_small_unit_mut_kmers(
    u_mut: &[u8],
    diff_bounds: (usize, usize),
    tails: &[Vec<u8>],
    heads: &[Vec<u8>],
    env: &BuildEnv<'_>,
) -> (Vec<u64>, f64) {
    let k = env.k;
    let (mut kmers, mut win_sum, mut ctx_cnt) = (Vec::new(), 0_usize, 0_usize);
    let mut tri = Vec::with_capacity(2 * k + u_mut.len());
    let t_list: Vec<&[u8]> = if tails.is_empty() {
        vec![&[][..]]
    } else {
        tails.iter().map(Vec::as_slice).collect()
    };
    let h_list: Vec<&[u8]> = if heads.is_empty() {
        vec![&[][..]]
    } else {
        heads.iter().map(Vec::as_slice).collect()
    };
    for tail in &t_list {
        for head in &h_list {
            tri.clear();
            tri.extend_from_slice(tail);
            tri.extend_from_slice(u_mut);
            tri.extend_from_slice(head);
            let anc_l = (tail.len() + diff_bounds.0).saturating_sub(1);
            let anc_r = (tail.len() + diff_bounds.1 + 1).min(tri.len());
            let both = anc_r.saturating_sub(anc_l) <= k;
            let mut w_here = 0_usize;
            for_each_canonical_kmer(&tri, k, |pos, km, _| {
                let spans = if both {
                    pos <= anc_l && pos + k >= anc_r
                } else {
                    pos + k > anc_l && pos < anc_r
                };
                if spans && !env.filter_set.contains(&km) {
                    kmers.push(km);
                    w_here += 1;
                }
            });
            if w_here > 0 {
                win_sum += w_here;
                ctx_cnt += 1;
            }
        }
    }
    kmers.sort_unstable();
    kmers.dedup();
    let avg = if ctx_cnt > 0 {
        usize_to_f64(win_sum) / usize_to_f64(ctx_cnt)
    } else {
        usize_to_f64(k - 1)
    };
    (kmers, avg)
}

fn scan_junction_flanks(
    flanks: &[Vec<u8>],
    unit_piece: &[u8],
    is_left: bool,
    bounds_ctx: (usize, isize, isize, isize, bool),
    out: (&FxHashSet<u64>, &mut Vec<u64>),
) -> usize {
    let (u_off, k_i, anc_l, anc_r, both) = bounds_ctx;
    let (filter_set, kmers) = out;
    let k = usize::try_from(k_i).unwrap_or(31);
    let u_off_i = isize::try_from(u_off).unwrap_or(0);
    let mut buf = Vec::with_capacity(2 * k);
    let mut hits = 0_usize;
    for fl in flanks {
        buf.clear();
        if is_left {
            buf.extend_from_slice(fl);
            buf.extend_from_slice(unit_piece);
        } else {
            buf.extend_from_slice(unit_piece);
            buf.extend_from_slice(fl);
        }
        let fl_i = isize::try_from(fl.len()).unwrap_or(0);
        for_each_canonical_kmer(&buf, k, |pos, km, _| {
            let p_i = isize::try_from(pos).unwrap_or(0);
            let x = if is_left { p_i - fl_i } else { u_off_i + p_i };
            if kmer_spans_bounds(x, k_i, anc_l, anc_r, both) && !filter_set.contains(&km) {
                kmers.push(km);
                hits += 1;
            }
        });
    }
    hits
}

fn finalize_mut_kmer_avg(
    mut kmers: Vec<u64>,
    win_counts: (usize, usize, usize),
    flank_lens: (usize, usize),
    k: usize,
) -> (Vec<u64>, f64) {
    let (core_w, left_w, right_w) = win_counts;
    let (n_tails, n_heads) = flank_lens;
    kmers.sort_unstable();
    kmers.dedup();
    let avg_l = if n_tails == 0 {
        0.0
    } else {
        usize_to_f64(left_w) / usize_to_f64(n_tails)
    };
    let avg_r = if n_heads == 0 {
        0.0
    } else {
        usize_to_f64(right_w) / usize_to_f64(n_heads)
    };
    let total_avg = usize_to_f64(core_w) + avg_l + avg_r;
    let eff = if total_avg > 0.0 {
        total_avg
    } else {
        usize_to_f64(k - 1)
    };
    (kmers, eff)
}

pub(crate) fn collect_unit_mut_kmers(
    u_mut: &[u8],
    diff_bounds: (usize, usize),
    tails: &[Vec<u8>],
    heads: &[Vec<u8>],
    env: &BuildEnv<'_>,
) -> (Vec<u64>, f64) {
    let k = env.k;
    if u_mut.len() < k - 1 {
        return collect_small_unit_mut_kmers(u_mut, diff_bounds, tails, heads, env);
    }
    let k_i = isize::try_from(k).unwrap_or(31);
    let m_i = isize::try_from(u_mut.len()).unwrap_or(0);
    let left_pos = isize::try_from(diff_bounds.0).unwrap_or(0);
    let right_pos = isize::try_from(diff_bounds.1).unwrap_or(0);
    let anc_l = if tails.is_empty() {
        (left_pos - 1).max(0)
    } else {
        left_pos - 1
    };
    let anc_r = if heads.is_empty() {
        (right_pos + 1).min(m_i)
    } else {
        right_pos + 1
    };
    let both = anc_r - anc_l <= k_i;
    let mut kmers = Vec::new();
    let mut core_w = 0_usize;
    for_each_canonical_kmer(u_mut, k, |pos, km, _| {
        let x = isize::try_from(pos).unwrap_or(0);
        if kmer_spans_bounds(x, k_i, anc_l, anc_r, both) && !env.filter_set.contains(&km) {
            kmers.push(km);
            core_w += 1;
        }
    });
    let left_w = if !tails.is_empty() && diff_bounds.0 < k {
        scan_junction_flanks(
            tails,
            &u_mut[..k - 1],
            true,
            (0, k_i, anc_l, anc_r, both),
            (&env.filter_set, &mut kmers),
        )
    } else {
        0
    };
    let right_w = if !heads.is_empty() && diff_bounds.1 + k > u_mut.len() {
        let u_off = u_mut.len() - (k - 1);
        scan_junction_flanks(
            heads,
            &u_mut[u_off..],
            false,
            (u_off, k_i, anc_l, anc_r, both),
            (&env.filter_set, &mut kmers),
        )
    } else {
        0
    };
    finalize_mut_kmer_avg(
        kmers,
        (core_w, left_w, right_w),
        (tails.len(), heads.len()),
        k,
    )
}

fn scan_window_around_edit<F: FnMut(u64, bool)>(
    seq: &[u8],
    edit_pos0: usize,
    neighbors: (&[Vec<u8>], &[Vec<u8>]),
    k: usize,
    mut emit: F,
) {
    let (tails, heads) = neighbors;
    let p = edit_pos0.min(seq.len());
    let c_left = p.saturating_sub(k - 1);
    let c_right = (p + k).min(seq.len());
    if c_right >= c_left + k {
        for_each_canonical_kmer(&seq[c_left..c_right], k, |_, km, rc| emit(km, rc));
    }
    let mut buf = Vec::with_capacity(2 * k);
    if p < k - 1 && seq.len() >= k - 1 {
        let head_u = &seq[..(p + k).min(seq.len()).min(k - 1)];
        for tail in tails {
            let take_t = (k - 1 - p).min(tail.len());
            buf.clear();
            buf.extend_from_slice(&tail[tail.len() - take_t..]);
            buf.extend_from_slice(head_u);
            if buf.len() >= k {
                for_each_canonical_kmer(&buf, k, |_, km, rc| emit(km, rc));
            }
        }
    }
    if p + k > seq.len() && seq.len() >= k - 1 {
        let u_off = p.saturating_sub(k - 1).max(seq.len() - (k - 1));
        let tail_u = &seq[u_off..];
        let need_h = (p + k).saturating_sub(seq.len());
        for head in heads {
            buf.clear();
            buf.extend_from_slice(tail_u);
            buf.extend_from_slice(&head[..head.len().min(need_h)]);
            if buf.len() >= k {
                for_each_canonical_kmer(&buf, k, |_, km, rc| emit(km, rc));
            }
        }
    }
}

pub(crate) fn register_wt_and_minus_for_unit(
    hyp_idx: u16,
    u_seq: &[u8],
    edit_pos0: usize,
    u_minus: Option<&[u8]>,
    neighbors_and_env: (&[Vec<u8>], &[Vec<u8>], &mut BuildEnv<'_>),
) {
    let (tails, heads, env) = neighbors_and_env;
    let k = env.k;
    scan_window_around_edit(u_seq, edit_pos0, (tails, heads), k, |km, idx_is_rc| {
        push_role(
            &mut env.roles,
            km,
            ShortKmerRole::WildType {
                hyp_idx,
                idx_is_rc,
                interior: false,
            },
        );
    });
    if let Some(um) = u_minus {
        scan_window_around_edit(um, edit_pos0, (tails, heads), k, |km, _| {
            if !env.filter_set.contains(&km) {
                push_role(&mut env.roles, km, ShortKmerRole::MinusSlip(hyp_idx));
            }
        });
    }
}

pub(crate) fn push_mut_template(
    env: &mut BuildEnv<'_>,
    hyp_idx: u16,
    tpl: MutantUnitTemplate,
    kmers: Vec<u64>,
) {
    let ctx_idx = u16::try_from(env.templates.len()).unwrap_or(u16::MAX);
    env.templates.push(tpl);
    for km in kmers {
        push_role(
            &mut env.roles,
            km,
            ShortKmerRole::Mutant { hyp_idx, ctx_idx },
        );
    }
}

fn register_homopolymer_run(
    seq: &[u8],
    run: (usize, usize),
    heads: &[Vec<u8>],
    mut_claimed: &FxHashSet<u64>,
    env: &mut BuildEnv<'_>,
) {
    let (run_beg, run_end) = run;
    let k = env.k;
    let bucket = u8::try_from((run_end - run_beg).min(8)).unwrap_or(8);
    let mut u_plus = seq.to_vec();
    u_plus.insert(run_beg, seq[run_beg]);
    let mut tri = Vec::with_capacity(2 * k + seq.len());
    for head in heads.iter().take(4) {
        tri.clear();
        tri.extend_from_slice(&u_plus);
        tri.extend_from_slice(head);
        let (anc_l, anc_r) = (run_beg.saturating_sub(1), (run_end + 2).min(tri.len()));
        let mut cand_kms = Vec::new();
        let mut any_claimed = false;
        for_each_canonical_kmer(&tri, k, |pos, km, _| {
            if pos <= anc_l && pos + k >= anc_r && !env.filter_set.contains(&km) {
                any_claimed |= mut_claimed.contains(&km);
                cand_kms.push(km);
            }
        });
        if any_claimed || cand_kms.is_empty() {
            continue;
        }
        for km in cand_kms {
            push_role(&mut env.roles, km, ShortKmerRole::ControlPlus(bucket));
        }
        let (wl, wr) = (run_beg.saturating_sub(k - 1), (run_beg + k).min(seq.len()));
        if wr >= wl + k {
            for_each_canonical_kmer(&seq[wl..wr], k, |_, km, _| {
                push_role(&mut env.roles, km, ShortKmerRole::ControlWt(bucket));
            });
        }
    }
}

pub(crate) fn add_bucketed_control_homopolymers(env: &mut BuildEnv<'_>) {
    let mut_claimed: FxHashSet<u64> = env
        .roles
        .iter()
        .filter_map(|(&km, r)| {
            r.iter()
                .any(|x| matches!(x, ShortKmerRole::Mutant { .. }))
                .then_some(km)
        })
        .collect();
    for u_i in 0..env.units.len() {
        let seq = env.units[u_i].seq.clone();
        let heads = env.dedup_heads[u_i].clone();
        let mut i = 0_usize;
        while i < seq.len() {
            let mut j = i + 1;
            while j < seq.len() && seq[j] == seq[i] {
                j += 1;
            }
            if j - i >= 3 {
                register_homopolymer_run(&seq, (i, j), &heads, &mut_claimed, env);
            }
            i = j;
        }
    }
}

fn collect_non_cyclic_edge_kmers(
    units: &[UnitDef],
    trans_sparse: &[Vec<(u16, f64)>],
    cyclic: &[bool],
    k: usize,
) -> FxHashSet<u64> {
    let (mut edge, mut buf) = (FxHashSet::default(), Vec::with_capacity(160));
    for (u_i, row) in trans_sparse.iter().enumerate() {
        for &(v_u16, _) in row {
            let v_i = usize::from(v_u16);
            if cyclic[u_i] && cyclic[v_i] {
                continue;
            }
            let (us, vs) = (&units[u_i].seq, &units[v_i].seq);
            buf.clear();
            buf.extend_from_slice(if cyclic[u_i] {
                &us[us.len().saturating_sub(k - 1)..]
            } else {
                us
            });
            buf.extend_from_slice(if cyclic[v_i] {
                &vs[..vs.len().min(k - 1)]
            } else {
                vs
            });
            for_each_canonical_kmer(&buf, k, |_, km, _| {
                edge.insert(km);
            });
        }
    }
    edge
}

/// Tags `WildType` `k`-mers strictly from cyclic interior units/junctions (absent from all
/// non-cyclic chain units and junctions, #107), returning the surviving cyclic `k`-mer share.
pub(crate) fn tag_interior_wt_kmers(
    units: &[UnitDef],
    trans_sparse: &[Vec<(u16, f64)>],
    env: &mut BuildEnv<'_>,
) -> Option<f64> {
    if !env.topo.cyclic.iter().any(|&c| c) {
        return None;
    }
    let cyclic_km = collect_interior_cyclic_kmers(units, trans_sparse, &env.topo.cyclic, env.k);
    let edge_km = collect_non_cyclic_edge_kmers(units, trans_sparse, &env.topo.cyclic, env.k);
    for (&km, roles) in &mut env.roles {
        let is_int = cyclic_km.contains(&km) && !edge_km.contains(&km);
        for r in roles.iter_mut() {
            if let ShortKmerRole::WildType { interior, .. } = r {
                *interior = is_int;
            }
        }
    }
    let surv = cyclic_km.iter().filter(|km| !edge_km.contains(km)).count();
    Some((usize_to_f64(surv) / usize_to_f64(cyclic_km.len().max(1))).clamp(0.25, 1.0))
}
