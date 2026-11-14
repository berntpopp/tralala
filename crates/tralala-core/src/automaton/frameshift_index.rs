//! Diagnostic junction `k`-mer index compiler for `FrameshiftIndex` (`Opus C4`).

use rustc_hash::{FxHashMap, FxHashSet};

use crate::catalog::{CompiledSegment, IntraUnitVariant, LocusSpec, UnitDef};
use crate::num::usize_to_f64;
use crate::seq::for_each_canonical_kmer;

/// Category tag stored in the unified diagnostic canonical `k`-mer lookup table.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum KmerRole {
    /// Conserved single-copy boundary junction group `0..num_boundary_groups`.
    Boundary(u16),
    /// Exact mutant `k`-mer for `locus.variants[v_idx]`.
    Mutant(u16),
    /// Wild-type counterpart `k`-mer at the edit window of `locus.variants[v_idx]`.
    WildType(u16),
    /// `-1` contraction counterpart `k`-mer at the edit window of `locus.variants[v_idx]`.
    MinusSlip(u16),
    /// Non-variant control homopolymer `+1` expansion `k`-mer.
    ControlPlus,
    /// Wild-type counterpart of a control homopolymer window.
    ControlWt,
}

/// Per-variant metadata compiled into `FrameshiftIndex`.
#[derive(Debug, Clone)]
pub(crate) struct CompiledVariantSig {
    /// Variant name (e.g. `"dupC"`).
    pub(crate) name: String,
    /// Whether this variant is pathogenic / likely pathogenic under `LocusSpec` rules.
    pub(crate) is_pathogenic: bool,
    /// Mean number of distinct diagnostic `k`-mer offsets per mutant copy (`~29..31`).
    pub(crate) avg_mut_windows: f64,
}

/// Internal compiled data of `FrameshiftIndex`.
#[derive(Debug, Clone)]
pub(crate) struct FrameshiftTables {
    pub(crate) k: usize,
    pub(crate) kmer_roles: FxHashMap<u64, Vec<KmerRole>>,
    pub(crate) num_boundary_groups: usize,
    pub(crate) avg_boundary_windows: f64,
    pub(crate) variants: Vec<CompiledVariantSig>,
}

struct KmerBuildCtx<'a> {
    units: &'a [UnitDef],
    k: usize,
    filter_set: &'a FxHashSet<u64>,
    roles: &'a mut FxHashMap<u64, Vec<KmerRole>>,
    scratch: Vec<u8>,
}

fn push_role(map: &mut FxHashMap<u64, Vec<KmerRole>>, kmer: u64, role: KmerRole) {
    let entry = map.entry(kmer).or_default();
    if !entry.contains(&role) {
        entry.push(role);
    }
}

fn find_primary_repeat(locus: &LocusSpec) -> Option<&CompiledSegment> {
    locus
        .branches
        .first()?
        .segments
        .iter()
        .find(|s| matches!(s, CompiledSegment::Repeat { .. }))
}

fn compute_cyclic_mask(units_len: usize, trans_sparse: &[Vec<(u16, f64)>]) -> Vec<bool> {
    let mut cyclic = vec![false; units_len];
    for start in 0..units_len {
        let mut visited = vec![false; units_len];
        let mut stack: Vec<usize> = trans_sparse[start]
            .iter()
            .map(|&(dst, _)| usize::from(dst))
            .collect();
        while let Some(cur) = stack.pop() {
            if cur == start {
                cyclic[start] = true;
                break;
            }
            if !visited[cur] {
                visited[cur] = true;
                for &(nxt, _) in &trans_sparse[cur] {
                    stack.push(usize::from(nxt));
                }
            }
        }
    }
    cyclic
}

fn collect_all_wt_dimer_kmers(units: &[UnitDef], k: usize) -> FxHashSet<u64> {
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
    set
}

fn build_boundary_groups(
    units: &[UnitDef],
    trans_sparse: &[Vec<(u16, f64)>],
    end_states: &[u16],
    k: usize,
    roles: &mut FxHashMap<u64, Vec<KmerRole>>,
) -> (usize, f64) {
    let cyclic = compute_cyclic_mask(units.len(), trans_sparse);
    let mut interior_kmers = FxHashSet::default();
    let mut buf = Vec::with_capacity(160);
    for (u_i, row) in trans_sparse.iter().enumerate() {
        for &(v_u16, _) in row {
            let v_i = usize::from(v_u16);
            if cyclic[u_i] && cyclic[v_i] {
                buf.clear();
                buf.extend_from_slice(&units[u_i].seq);
                buf.extend_from_slice(&units[v_i].seq);
                for_each_canonical_kmer(&buf, k, |_, km, _| {
                    interior_kmers.insert(km);
                });
            }
        }
    }

    let mut ctx = KmerBuildCtx {
        units,
        k,
        filter_set: &interior_kmers,
        roles,
        scratch: Vec::with_capacity(2 * k),
    };
    let mut group_cnt = 0_usize;
    let mut total_win = 0_usize;
    for (u_i, row) in trans_sparse.iter().enumerate() {
        if cyclic[u_i] || row.is_empty() {
            continue;
        }
        let g_id = u16::try_from(group_cnt).unwrap_or(0);
        let win = add_junction_edges(u_i, row, g_id, &mut ctx);
        if win > 0 {
            group_cnt += 1;
            total_win += win;
        }
    }
    if end_states.len() == 1 {
        let sink = usize::from(end_states[0]);
        if !cyclic[sink] {
            let g_id = u16::try_from(group_cnt).unwrap_or(0);
            let win = add_sink_edges(sink, trans_sparse, g_id, &mut ctx);
            if win > 0 {
                group_cnt += 1;
                total_win += win;
            }
        }
    }
    let avg_win = if group_cnt > 0 {
        usize_to_f64(total_win) / usize_to_f64(group_cnt)
    } else {
        usize_to_f64(k - 1)
    };
    (group_cnt, avg_win)
}

fn add_junction_edges(
    u_i: usize,
    row: &[(u16, f64)],
    g_id: u16,
    ctx: &mut KmerBuildCtx<'_>,
) -> usize {
    let mut best_for_branch = 0_usize;
    let u_seq = &ctx.units[u_i].seq;
    let tail = &u_seq[u_seq.len().saturating_sub(ctx.k - 1)..];
    let mut junc = Vec::with_capacity(2 * ctx.k);
    for &(v_u16, _) in row {
        let v_seq = &ctx.units[usize::from(v_u16)].seq;
        junc.clear();
        junc.extend_from_slice(tail);
        junc.extend_from_slice(&v_seq[..v_seq.len().min(ctx.k - 1)]);
        let mut w = 0_usize;
        for_each_canonical_kmer(&junc, ctx.k, |_, km, _| {
            if !ctx.filter_set.contains(&km) {
                push_role(ctx.roles, km, KmerRole::Boundary(g_id));
                w += 1;
            }
        });
        best_for_branch = best_for_branch.max(w);
    }
    best_for_branch
}

fn add_sink_edges(
    sink: usize,
    trans_sparse: &[Vec<(u16, f64)>],
    g_id: u16,
    ctx: &mut KmerBuildCtx<'_>,
) -> usize {
    let mut best_w = 0_usize;
    let v_seq = &ctx.units[sink].seq;
    let head = &v_seq[..v_seq.len().min(ctx.k - 1)];
    let mut junc = Vec::with_capacity(2 * ctx.k);
    for (u_i, row) in trans_sparse.iter().enumerate() {
        if !row.iter().any(|&(d, _)| usize::from(d) == sink) {
            continue;
        }
        let u_seq = &ctx.units[u_i].seq;
        junc.clear();
        junc.extend_from_slice(&u_seq[u_seq.len().saturating_sub(ctx.k - 1)..]);
        junc.extend_from_slice(head);
        let mut w = 0_usize;
        for_each_canonical_kmer(&junc, ctx.k, |_, km, _| {
            if !ctx.filter_set.contains(&km) {
                push_role(ctx.roles, km, KmerRole::Boundary(g_id));
                w += 1;
            }
        });
        best_w = best_w.max(w);
    }
    best_w
}

fn anchored_edit_bounds(
    tri: &[u8],
    tail_len: usize,
    var: &IntraUnitVariant,
    mut_len: usize,
) -> (usize, usize) {
    let first_start0 = (var.edits[0].start_1based.saturating_sub(1)) as usize;
    let raw_l = tail_len + first_start0.min(mut_len);
    let ins_span = var.edits.iter().map(|e| e.ins.len()).sum::<usize>().max(1);
    let raw_r = (raw_l + ins_span).min(tri.len());

    // Expand across any homopolymer run so the k-mer includes both flanking anchor bases!
    let mut anc_l = raw_l;
    if anc_l < tri.len() {
        let b = tri[anc_l];
        while anc_l > 0 && tri[anc_l - 1] == b {
            anc_l -= 1;
        }
        anc_l = anc_l.saturating_sub(1);
    }
    let mut anc_r = raw_r;
    if anc_r > 0 && anc_r <= tri.len() {
        let b = tri[anc_r - 1];
        while anc_r < tri.len() && tri[anc_r] == b {
            anc_r += 1;
        }
        anc_r = (anc_r + 1).min(tri.len());
    }
    (anc_l, anc_r)
}

fn register_variant_kmers(v_idx: u16, var: &IntraUnitVariant, ctx: &mut KmerBuildCtx<'_>) -> f64 {
    let Some(first_edit) = var.edits.first() else {
        return 0.0;
    };
    let edit_pos0 = (first_edit.start_1based.saturating_sub(1)) as usize;
    let k = ctx.k;
    let mut win_sum = 0_usize;
    let mut ctx_cnt = 0_usize;

    for u in ctx.units {
        if !var.allowed_units.iter().any(|a| a == &u.symbol) {
            continue;
        }
        let Ok(u_mut) = var.apply_to_unit(&u.seq) else {
            continue;
        };
        let u_minus_opt = build_minus_one_homopolymer(&u.seq, var);
        for prev_u in ctx.units {
            let tail = &prev_u.seq[prev_u.seq.len().saturating_sub(k - 1)..];
            for next_u in ctx.units {
                let head = &next_u.seq[..next_u.seq.len().min(k - 1)];
                ctx.scratch.clear();
                ctx.scratch.extend_from_slice(tail);
                ctx.scratch.extend_from_slice(&u_mut);
                ctx.scratch.extend_from_slice(head);
                let (anc_l, anc_r) =
                    anchored_edit_bounds(&ctx.scratch, tail.len(), var, u_mut.len());
                let must_span_both = anc_r.saturating_sub(anc_l) <= k;
                let mut w_here = 0_usize;
                for_each_canonical_kmer(&ctx.scratch, k, |pos, km, _| {
                    let spans = if must_span_both {
                        pos <= anc_l && pos + k >= anc_r
                    } else {
                        pos + k > anc_l && pos < anc_r
                    };
                    if spans && !ctx.filter_set.contains(&km) {
                        push_role(ctx.roles, km, KmerRole::Mutant(v_idx));
                        w_here += 1;
                    }
                });
                if w_here > 0 {
                    win_sum += w_here;
                    ctx_cnt += 1;
                }
                add_wt_and_minus_window(
                    v_idx,
                    (tail, &u.seq, head),
                    u_minus_opt.as_deref(),
                    edit_pos0,
                    ctx,
                );
            }
        }
    }
    if ctx_cnt > 0 {
        usize_to_f64(win_sum) / usize_to_f64(ctx_cnt)
    } else {
        usize_to_f64(k - 1)
    }
}

fn add_wt_and_minus_window(
    v_idx: u16,
    flanked_wt: (&[u8], &[u8], &[u8]),
    u_minus: Option<&[u8]>,
    edit_pos0: usize,
    ctx: &mut KmerBuildCtx<'_>,
) {
    let (tail, u_seq, head) = flanked_wt;
    let k = ctx.k;
    let center = tail.len() + edit_pos0;
    ctx.scratch.clear();
    ctx.scratch.extend_from_slice(tail);
    ctx.scratch.extend_from_slice(u_seq);
    ctx.scratch.extend_from_slice(head);
    let left = center.saturating_sub(k - 1);
    let right = (center + k).min(ctx.scratch.len());
    if right - left >= k {
        for_each_canonical_kmer(&ctx.scratch[left..right], k, |_, km, _| {
            push_role(ctx.roles, km, KmerRole::WildType(v_idx));
        });
    }
    if let Some(um) = u_minus {
        ctx.scratch.clear();
        ctx.scratch.extend_from_slice(tail);
        ctx.scratch.extend_from_slice(um);
        ctx.scratch.extend_from_slice(head);
        for_each_canonical_kmer(&ctx.scratch, k, |_, km, _| {
            if !ctx.filter_set.contains(&km) {
                push_role(ctx.roles, km, KmerRole::MinusSlip(v_idx));
            }
        });
    }
}

fn build_minus_one_homopolymer(u_seq: &[u8], var: &IntraUnitVariant) -> Option<Vec<u8>> {
    if var.net_len != 1 || var.edits.len() != 1 || var.edits[0].ins.len() != 1 {
        return None;
    }
    let ins_b = var.edits[0].ins[0];
    let idx = (var.edits[0].start_1based.saturating_sub(1)) as usize;
    let del_pos = if idx < u_seq.len() && u_seq[idx] == ins_b {
        Some(idx)
    } else if idx > 0 && u_seq[idx - 1] == ins_b {
        Some(idx - 1)
    } else {
        None
    }?;
    let mut out = u_seq.to_vec();
    out.remove(del_pos);
    Some(out)
}

fn register_single_control_run(
    u_seq: &[u8],
    run: (usize, u8),
    mut_claimed: &FxHashSet<u64>,
    ctx: &mut KmerBuildCtx<'_>,
) {
    let (run_start, base) = run;
    let k = ctx.k;
    let mut u_plus = u_seq.to_vec();
    u_plus.insert(run_start, base);

    for next_u in ctx.units.iter().take(4) {
        ctx.scratch.clear();
        ctx.scratch.extend_from_slice(&u_plus);
        ctx.scratch
            .extend_from_slice(&next_u.seq[..next_u.seq.len().min(k - 1)]);
        let plus_left = run_start.saturating_sub(k - 1);
        let plus_right = (run_start + k + 1).min(ctx.scratch.len());
        if plus_right - plus_left >= k {
            for_each_canonical_kmer(&ctx.scratch[plus_left..plus_right], k, |_, km, _| {
                if !ctx.filter_set.contains(&km) && !mut_claimed.contains(&km) {
                    push_role(ctx.roles, km, KmerRole::ControlPlus);
                }
            });
        }
        let wt_left = run_start.saturating_sub(k - 1);
        let wt_right = (run_start + k).min(u_seq.len());
        if wt_right - wt_left >= k {
            for_each_canonical_kmer(&u_seq[wt_left..wt_right], k, |_, km, _| {
                push_role(ctx.roles, km, KmerRole::ControlWt);
            });
        }
    }
}

fn add_control_homopolymer_kmers(ctx: &mut KmerBuildCtx<'_>) {
    let mut mut_claimed = FxHashSet::default();
    for (&km, rlist) in ctx.roles.iter() {
        if rlist.iter().any(|r| matches!(r, KmerRole::Mutant(_))) {
            mut_claimed.insert(km);
        }
    }
    for u in ctx.units {
        for run in find_homopolymers(&u.seq, 5, 6) {
            register_single_control_run(&u.seq, run, &mut_claimed, ctx);
        }
    }
}

fn find_homopolymers(seq: &[u8], min_len: usize, max_len: usize) -> Vec<(usize, u8)> {
    let mut out = Vec::new();
    let mut i = 0_usize;
    while i < seq.len() {
        let b = seq[i];
        let mut j = i + 1;
        while j < seq.len() && seq[j] == b {
            j += 1;
        }
        let run_len = j - i;
        if (min_len..=max_len).contains(&run_len) {
            out.push((i, b));
        }
        i = j;
    }
    out
}

/// Compiles `FrameshiftTables` for a `LocusSpec` if it has frameshift variants and VNTR units.
pub(crate) fn compile_tables(locus: &LocusSpec) -> Option<FrameshiftTables> {
    if !locus.variants.iter().any(|v| v.is_frameshift) {
        return None;
    }
    let CompiledSegment::Repeat {
        units,
        trans_ln_sparse,
        end_states,
        ..
    } = find_primary_repeat(locus)?
    else {
        return None;
    };
    let min_u = units.iter().map(|u| u.seq.len()).min()?;
    if min_u < 14 {
        return None;
    }
    let k = (2 * min_u - 2).clamp(24, 31);
    let wt_all = collect_all_wt_dimer_kmers(units, k);
    let mut roles: FxHashMap<u64, Vec<KmerRole>> = FxHashMap::default();
    let (num_boundary_groups, avg_boundary_windows) =
        build_boundary_groups(units, trans_ln_sparse, end_states, k, &mut roles);

    let mut ctx = KmerBuildCtx {
        units,
        k,
        filter_set: &wt_all,
        roles: &mut roles,
        scratch: Vec::with_capacity(256),
    };
    let mut variants = Vec::new();
    for var in locus.variants.iter().filter(|v| v.is_frameshift) {
        let v16 = u16::try_from(variants.len()).unwrap_or(0);
        let avg_mut_windows = register_variant_kmers(v16, var, &mut ctx);
        variants.push(CompiledVariantSig {
            name: var.id.clone(),
            is_pathogenic: locus.is_pathogenic_variant(var, 1),
            avg_mut_windows,
        });
    }
    add_control_homopolymer_kmers(&mut ctx);

    Some(FrameshiftTables {
        k,
        kmer_roles: roles,
        num_boundary_groups,
        avg_boundary_windows,
        variants,
    })
}
