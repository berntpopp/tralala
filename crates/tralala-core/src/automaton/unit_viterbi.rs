//! Myers64-precomputed compact unit-boundary DAG Viterbi (`|u| > 12 bp`, `Opus I8`).

use crate::automaton::base_dp::RawDpPath;
use crate::automaton::variant_scan::UnitSpanRecord;
use crate::automaton::{PackSliceView, qual_emission_ln};
use crate::catalog::{ClassBranch, CompiledSegment, UnitDef};
use crate::seq::{base_to_2bit, revcomp_bytes};
use crate::simd::{build_peq64, myers64_end_costs_with_peq};

const FIRST_UNIT_SENTINEL: u16 = u16::MAX;
const LN_ZERO_REPEAT: f64 = -5.5;

/// Compact 8-byte backpointer for a completed unit at `(pos, unit_idx)`.
#[derive(Debug, Clone, Copy)]
struct UnitBp {
    prev_pos: u32,
    prev_unit: u16,
    edits: u8,
}

#[derive(Debug, Clone, Copy)]
struct BndStep {
    prev_pos: u32,
    edits: u16,
    fixed_units: u32,
    last_unit: u16,
}

/// Reusable scratch buffers for `unit_viterbi`.
#[derive(Debug, Default)]
pub(crate) struct UnitViterbiScratch {
    peqs: Vec<[u64; 4]>,
    end_costs: Vec<u8>,
    qual_prefix_match: Vec<f64>,
    qual_prefix_err: Vec<f64>,
    bnd_cur: Vec<f64>,
    bnd_next: Vec<f64>,
    bnd_trace: Vec<BndStep>,
    rep_scores: Vec<f64>,
    rep_bp: Vec<UnitBp>,
    prefix_ln: Vec<f64>,
    prefix_unit: Vec<u16>,
}

/// Anchored global Myers64 edit distance between `pattern` (`len <= 64`) and `text`.
#[must_use]
pub fn myers64_global_dist(peq: &[u64; 4], pat_len: usize, text: &[u8]) -> u32 {
    if pat_len == 0 {
        return u32::try_from(text.len()).unwrap_or(u32::MAX);
    }
    let mut pv = u64::MAX;
    let mut mv = 0_u64;
    let mut score = u32::try_from(pat_len).unwrap_or(64);
    let last_bit = 1_u64 << (pat_len - 1);

    for &b in text {
        let eq = base_to_2bit(b).map_or(0, |c| peq[usize::from(c)]);
        let xv = eq | mv;
        let xh = (((eq & pv).wrapping_add(pv)) ^ pv) | eq;
        let mut ph = mv | !(xh | pv);
        let mut mh = pv & xh;
        if (ph & last_bit) != 0 {
            score += 1;
        } else if (mh & last_bit) != 0 {
            score -= 1;
        }
        // Global top-row boundary `D[0, j] = j` shifts in horizontal diff `dh_0 = +1` (`ph_0 = 1`).
        ph = (ph << 1) | 1;
        mh <<= 1;
        pv = mh | !(xv | ph);
        mv = ph & xv;
    }
    score
}

fn scalar_global_dist(pat: &[u8], text: &[u8]) -> u32 {
    let m = pat.len();
    let mut prev: Vec<u32> = (0..=u32::try_from(m).unwrap_or(0)).collect();
    let mut cur = vec![0_u32; m + 1];
    for (j, &tb) in text.iter().enumerate() {
        cur[0] = u32::try_from(j + 1).unwrap_or(u32::MAX);
        for (i, &pb) in pat.iter().enumerate() {
            let sub = prev[i] + u32::from(pb != tb);
            let ins = prev[i + 1] + 1;
            let del = cur[i] + 1;
            cur[i + 1] = sub.min(ins).min(del);
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    prev[m]
}

fn build_qual_prefixes(slice_len: usize, quals_pack: Option<&[u8]>, sc: &mut UnitViterbiScratch) {
    sc.qual_prefix_match.clear();
    sc.qual_prefix_err.clear();
    sc.qual_prefix_match.reserve(slice_len + 1);
    sc.qual_prefix_err.reserve(slice_len + 1);
    sc.qual_prefix_match.push(0.0);
    sc.qual_prefix_err.push(0.0);

    let mut acc_m = 0.0_f64;
    let mut acc_e = 0.0_f64;
    for i in 0..slice_len {
        let q = quals_pack.and_then(|qs| qs.get(i).copied()).unwrap_or(30);
        let (ln_m, ln_mm) = qual_emission_ln(q);
        acc_m += ln_m;
        acc_e += ln_mm - ln_m;
        sc.qual_prefix_match.push(acc_m);
        sc.qual_prefix_err.push(acc_e);
    }
}

#[inline]
fn span_emission_ln(start_pos: usize, end_pos: usize, edits: u32, sc: &UnitViterbiScratch) -> f64 {
    let span_len = end_pos - start_pos;
    if span_len == 0 {
        return -5.5 * f64::from(edits);
    }
    let all_match = sc.qual_prefix_match[end_pos] - sc.qual_prefix_match[start_pos];
    if edits == 0 {
        return all_match;
    }
    let avg_err_delta = (sc.qual_prefix_err[end_pos] - sc.qual_prefix_err[start_pos])
        / f64::from(u32::try_from(span_len).unwrap_or(1));
    f64::from(edits).mul_add(avg_err_delta, all_match)
}

fn precompute_unit_myers(units: &[UnitDef], slice_pack: &[u8], sc: &mut UnitViterbiScratch) {
    let n = slice_pack.len();
    sc.peqs.clear();
    sc.peqs.reserve(units.len());
    sc.end_costs.clear();
    sc.end_costs.resize(units.len() * n, u8::MAX);

    for (u_i, u) in units.iter().enumerate() {
        if let Ok(pat_len) = u8::try_from(u.seq.len())
            && u.seq.len() <= 64
        {
            let peq = build_peq64(&u.seq).unwrap_or([0_u64; 4]);
            let dst = &mut sc.end_costs[u_i * n..(u_i + 1) * n];
            let _ = myers64_end_costs_with_peq(&peq, pat_len, slice_pack, dst);
            sc.peqs.push(peq);
        } else {
            sc.peqs.push([0_u64; 4]);
        }
    }
}

fn compute_unit_prefixes(pos: usize, seg: &CompiledSegment, sc: &mut UnitViterbiScratch) -> bool {
    let CompiledSegment::Repeat {
        units,
        start_ln,
        trans_ln_sparse,
        trans_floor_ln,
        ..
    } = seg
    else {
        return false;
    };
    let units_len = units.len();
    sc.prefix_ln.clear();
    sc.prefix_ln.resize(units_len, f64::NEG_INFINITY);
    sc.prefix_unit.clear();
    sc.prefix_unit.resize(units_len, FIRST_UNIT_SENTINEL);

    let bnd_here = sc.bnd_cur[pos];
    let mut any_active = bnd_here.is_finite();
    if bnd_here.is_finite() {
        for (u, &s_ln) in start_ln.iter().enumerate() {
            sc.prefix_ln[u] = 0.5_f64.mul_add(s_ln, bnd_here);
        }
    }

    let row_base = pos * units_len;
    let mut best_prev_val = f64::NEG_INFINITY;
    let mut best_prev_u = 0_u16;
    for u_prev in 0..units_len {
        let s = sc.rep_scores[row_base + u_prev];
        if s > best_prev_val {
            best_prev_val = s;
            best_prev_u = u16::try_from(u_prev).unwrap_or(0);
        }
    }
    if !best_prev_val.is_finite() {
        return any_active;
    }
    any_active = true;

    // `Opus I8`: O(nnz + |Sigma|) epsilon-floor max transition!
    let floor_cand = 0.5_f64.mul_add(*trans_floor_ln, best_prev_val);
    for u_next in 0..units_len {
        if floor_cand > sc.prefix_ln[u_next] {
            sc.prefix_ln[u_next] = floor_cand;
            sc.prefix_unit[u_next] = best_prev_u;
        }
    }
    for (u_prev, row) in trans_ln_sparse.iter().enumerate() {
        let from_val = sc.rep_scores[row_base + u_prev];
        if !from_val.is_finite() {
            continue;
        }
        let prev_u16 = u16::try_from(u_prev).unwrap_or(0);
        for &(u_next, ln_p) in row {
            let dst = usize::from(u_next);
            let cand = 0.5_f64.mul_add(ln_p, from_val);
            if cand > sc.prefix_ln[dst] {
                sc.prefix_ln[dst] = cand;
                sc.prefix_unit[dst] = prev_u16;
            }
        }
    }
    any_active
}

struct RepeatStepCtx<'a> {
    seg_idx: usize,
    units: &'a [UnitDef],
    end_states: &'a [u16],
    floor_ln: f64,
    band: usize,
    is_partial: bool,
}

fn relax_unit_transitions_from_pos(
    pos: usize,
    slice_pack: &[u8],
    rctx: &RepeatStepCtx<'_>,
    sc: &mut UnitViterbiScratch,
) {
    let n = slice_pack.len();
    let u_cnt = rctx.units.len();

    for (u_i, u) in rctx.units.iter().enumerate() {
        let pre_ln = sc.prefix_ln[u_i];
        if !pre_ln.is_finite() {
            continue;
        }
        let pre_u = sc.prefix_unit[u_i];
        let u_len = u.seq.len();
        let edit_cap = u32::try_from((u_len >> 1).max(4)).unwrap_or(32);

        let lower_pos = pos.saturating_add(u_len.saturating_sub(rctx.band).max(1));
        let upper_pos = pos.saturating_add(u_len + rctx.band).min(n);
        for end_pos in lower_pos..=upper_pos {
            if u_len <= 64 && u32::from(sc.end_costs[u_i * n + end_pos - 1]) > edit_cap {
                continue;
            }
            let d = if end_pos - pos == u_len && slice_pack[pos..end_pos] == u.seq {
                0
            } else if u_len <= 64 {
                myers64_global_dist(&sc.peqs[u_i], u_len, &slice_pack[pos..end_pos])
            } else {
                scalar_global_dist(&u.seq, &slice_pack[pos..end_pos])
            };
            if d > edit_cap {
                continue;
            }
            let cand = pre_ln + span_emission_ln(pos, end_pos, d, sc);
            let slot = end_pos * u_cnt + u_i;
            if cand > sc.rep_scores[slot] {
                sc.rep_scores[slot] = cand;
                sc.rep_bp[slot] = UnitBp {
                    prev_pos: u32::try_from(pos).unwrap_or(0),
                    prev_unit: pre_u,
                    edits: u8::try_from(d.min(255)).unwrap_or(255),
                };
            }
        }
        if rctx.is_partial && pos < n && n - pos < u_len {
            let prefix_sub = &u.seq[..(n - pos)];
            let d = scalar_global_dist(prefix_sub, &slice_pack[pos..n]);
            let cand = pre_ln + span_emission_ln(pos, n, d, sc);
            if cand > sc.bnd_next[n] {
                sc.bnd_next[n] = cand;
                sc.bnd_trace[rctx.seg_idx * (n + 1) + n] = BndStep {
                    prev_pos: u32::try_from(pos).unwrap_or(0),
                    edits: u16::try_from(d.min(65535)).unwrap_or(0),
                    fixed_units: 0,
                    last_unit: FIRST_UNIT_SENTINEL,
                };
            }
        }
    }
}

fn run_repeat_segment_dag(
    seg_idx: usize,
    seg: &CompiledSegment,
    slice_pack: &[u8],
    opts: (usize, bool),
    sc: &mut UnitViterbiScratch,
) {
    let (max_var_band, is_partial) = opts;
    let CompiledSegment::Repeat {
        units,
        trans_floor_ln,
        end_states,
        ..
    } = seg
    else {
        return;
    };
    let n = slice_pack.len();
    let u_cnt = units.len();
    precompute_unit_myers(units, slice_pack, sc);
    sc.rep_scores.clear();
    sc.rep_scores.resize((n + 1) * u_cnt, f64::NEG_INFINITY);
    sc.rep_bp.clear();
    sc.rep_bp.resize(
        (n + 1) * u_cnt,
        UnitBp {
            prev_pos: 0,
            prev_unit: FIRST_UNIT_SENTINEL,
            edits: 0,
        },
    );
    sc.bnd_next.clear();
    sc.bnd_next.resize(n + 1, f64::NEG_INFINITY);

    seed_partial_prefix_units(seg_idx, units, slice_pack, is_partial, sc);
    let max_u_len = units.iter().map(|u| u.seq.len()).max().unwrap_or(16);
    let band = (max_u_len >> 2).clamp(3, 16).max(max_var_band);
    let rctx = RepeatStepCtx {
        seg_idx,
        units,
        end_states,
        floor_ln: *trans_floor_ln,
        band,
        is_partial,
    };

    for pos in 0..=n {
        if sc.bnd_cur[pos].is_finite() {
            let zero_cand = sc.bnd_cur[pos] + LN_ZERO_REPEAT;
            if zero_cand > sc.bnd_next[pos] {
                sc.bnd_next[pos] = zero_cand;
                sc.bnd_trace[seg_idx * (n + 1) + pos] = BndStep {
                    prev_pos: u32::try_from(pos).unwrap_or(0),
                    edits: 0,
                    fixed_units: 0,
                    last_unit: FIRST_UNIT_SENTINEL,
                };
            }
        }
        collect_repeat_exits_at_pos(pos, n, &rctx, sc);
        if pos < n && compute_unit_prefixes(pos, seg, sc) {
            relax_unit_transitions_from_pos(pos, slice_pack, &rctx, sc);
        }
    }
}

fn seed_partial_prefix_units(
    seg_idx: usize,
    units: &[UnitDef],
    slice_pack: &[u8],
    is_partial: bool,
    sc: &mut UnitViterbiScratch,
) {
    if !is_partial || seg_idx != 0 || slice_pack.is_empty() {
        return;
    }
    let n = slice_pack.len();
    for u in units {
        let max_pre = (u.seq.len() - 1).min(n);
        for end_pos in 1..=max_pre {
            let suffix = &u.seq[(u.seq.len() - end_pos)..];
            let d = scalar_global_dist(suffix, &slice_pack[..end_pos]);
            let cand = -0.25 + span_emission_ln(0, end_pos, d, sc);
            if cand > sc.bnd_cur[end_pos] {
                sc.bnd_cur[end_pos] = cand;
            }
        }
    }
}

fn collect_repeat_exits_at_pos(
    pos: usize,
    n: usize,
    rctx: &RepeatStepCtx<'_>,
    sc: &mut UnitViterbiScratch,
) {
    let u_cnt = rctx.units.len();
    for u_i in 0..u_cnt {
        let val = sc.rep_scores[pos * u_cnt + u_i];
        if !val.is_finite() {
            continue;
        }
        let u16_i = u16::try_from(u_i).unwrap_or(0);
        let pen = if (rctx.is_partial && pos == n)
            || rctx.end_states.is_empty()
            || rctx.end_states.contains(&u16_i)
        {
            0.0
        } else {
            rctx.floor_ln
        };
        let cand = val + pen;
        if cand > sc.bnd_next[pos] {
            sc.bnd_next[pos] = cand;
            sc.bnd_trace[rctx.seg_idx * (n + 1) + pos] = BndStep {
                prev_pos: u32::try_from(pos).unwrap_or(0),
                edits: 0,
                fixed_units: 0,
                last_unit: u16_i,
            };
        }
    }
}

fn relax_literal_block(
    seg_idx: usize,
    lit_seq: &[u8],
    meta: (f64, u32),
    slice_pack: &[u8],
    sc: &mut UnitViterbiScratch,
) {
    let (ln_weight, fixed_units) = meta;
    let n = slice_pack.len();
    if lit_seq.is_empty() {
        for pos in 0..=n {
            let cand = sc.bnd_cur[pos] + ln_weight;
            if cand > sc.bnd_next[pos] {
                sc.bnd_next[pos] = cand;
                sc.bnd_trace[seg_idx * (n + 1) + pos] = BndStep {
                    prev_pos: u32::try_from(pos).unwrap_or(0),
                    edits: 0,
                    fixed_units: 0,
                    last_unit: FIRST_UNIT_SENTINEL,
                };
            }
        }
        return;
    }
    let l = lit_seq.len();
    let band = (l >> 2).clamp(2, 12);
    let peq_opt = (l <= 64).then(|| build_peq64(lit_seq).unwrap_or([0_u64; 4]));
    for pos in 0..n {
        if !sc.bnd_cur[pos].is_finite() {
            continue;
        }
        let lower_pos = pos.saturating_add(l.saturating_sub(band).max(1));
        let upper_pos = pos.saturating_add(l + band).min(n);
        for end_pos in lower_pos..=upper_pos {
            let d = if let Some(peq) = &peq_opt {
                myers64_global_dist(peq, l, &slice_pack[pos..end_pos])
            } else {
                scalar_global_dist(lit_seq, &slice_pack[pos..end_pos])
            };
            let cand = sc.bnd_cur[pos] + ln_weight + span_emission_ln(pos, end_pos, d, sc);
            if cand > sc.bnd_next[end_pos] {
                sc.bnd_next[end_pos] = cand;
                sc.bnd_trace[seg_idx * (n + 1) + end_pos] = BndStep {
                    prev_pos: u32::try_from(pos).unwrap_or(0),
                    edits: u16::try_from(d.min(65535)).unwrap_or(65535),
                    fixed_units,
                    last_unit: FIRST_UNIT_SENTINEL,
                };
            }
        }
    }
}

fn step_non_repeat_segment(
    seg_idx: usize,
    seg: &CompiledSegment,
    flip: bool,
    slice_pack: &[u8],
    sc: &mut UnitViterbiScratch,
) {
    let n = slice_pack.len();
    sc.bnd_next.clear();
    sc.bnd_next.resize(n + 1, f64::NEG_INFINITY);
    match seg {
        CompiledSegment::Fixed {
            seq, counted_units, ..
        } => relax_literal_block(seg_idx, seq, (0.0, *counted_units), slice_pack, sc),
        CompiledSegment::ReferenceGap { resolved_seq, .. } => {
            let pseq = if flip {
                revcomp_bytes(resolved_seq)
            } else {
                resolved_seq.clone()
            };
            relax_literal_block(seg_idx, &pseq, (0.0, 0), slice_pack, sc);
        }
        CompiledSegment::Choice { options, .. } => {
            for (seq, ln_w) in options {
                relax_literal_block(seg_idx, seq, (*ln_w, 0), slice_pack, sc);
            }
        }
        CompiledSegment::Array {
            unit_indices,
            units,
            ..
        } => {
            let mut concat = Vec::new();
            for &ui in unit_indices {
                concat.extend_from_slice(&units[usize::from(ui)].seq);
            }
            let cnt = u32::try_from(unit_indices.len()).unwrap_or(0);
            relax_literal_block(seg_idx, &concat, (0.0, cnt), slice_pack, sc);
        }
        CompiledSegment::Repeat { .. } => {}
    }
}

/// Runs unit-boundary DAG Viterbi for branches with VNTR units (`|u| > 12 bp`).
pub(crate) fn run_unit_viterbi(
    branch: &ClassBranch,
    view: PackSliceView<'_>,
    motif_slots: usize,
    params: (bool, bool, usize),
    sc: &mut UnitViterbiScratch,
) -> Option<RawDpPath> {
    let (flip, is_partial, max_var_band) = params;
    let slice_pack = view.seq;
    let n = slice_pack.len();
    let m = branch.segments.len();
    if n == 0 || m == 0 {
        return Some(RawDpPath {
            ln_likelihood: 0.0,
            total_edits: 0,
            segment_counts: vec![0; m],
            motif_counts: vec![0; motif_slots],
            unit_chain: Vec::new(),
            unit_spans: Vec::new(),
        });
    }

    build_qual_prefixes(n, view.quals, sc);
    sc.bnd_cur.clear();
    sc.bnd_cur.resize(n + 1, f64::NEG_INFINITY);
    sc.bnd_cur[0] = 0.0;
    sc.bnd_trace.clear();
    sc.bnd_trace.resize(
        m * (n + 1),
        BndStep {
            prev_pos: 0,
            edits: 0,
            fixed_units: 0,
            last_unit: FIRST_UNIT_SENTINEL,
        },
    );

    let mut saved_rep_bps: Vec<Option<(usize, Vec<UnitBp>)>> = Vec::with_capacity(m);
    for (s_i, seg) in branch.segments.iter().enumerate() {
        if let CompiledSegment::Repeat { units, .. } = seg {
            run_repeat_segment_dag(s_i, seg, slice_pack, (max_var_band, is_partial), sc);
            if m > 1 {
                saved_rep_bps.push(Some((units.len(), sc.rep_bp.clone())));
            } else {
                saved_rep_bps.push(None);
            }
        } else {
            step_non_repeat_segment(s_i, seg, flip, slice_pack, sc);
            saved_rep_bps.push(None);
        }
        std::mem::swap(&mut sc.bnd_cur, &mut sc.bnd_next);
    }

    let best_ln = sc.bnd_cur[n];
    if !best_ln.is_finite() {
        return None;
    }
    Some(reconstruct_viterbi_path(
        branch,
        (n, motif_slots),
        best_ln,
        &saved_rep_bps,
        sc,
    ))
}

fn reconstruct_viterbi_path(
    branch: &ClassBranch,
    dims: (usize, usize),
    best_ln: f64,
    saved_rep_bps: &[Option<(usize, Vec<UnitBp>)>],
    sc: &UnitViterbiScratch,
) -> RawDpPath {
    let (n, motif_slots) = dims;
    let m = branch.segments.len();
    let mut segment_counts = vec![0_u32; m];
    let mut motif_counts = vec![0_u32; motif_slots];
    let mut total_edits = 0_u32;
    let mut seg_chains: Vec<Vec<(u16, u32, u32, u8)>> = vec![Vec::new(); m];
    let mut cur_pos = n;

    for s_i in (0..m).rev() {
        let bstep = sc.bnd_trace[s_i * (n + 1) + cur_pos];
        if let CompiledSegment::Repeat { units, .. } = &branch.segments[s_i] {
            if bstep.last_unit == FIRST_UNIT_SENTINEL {
                total_edits += u32::from(bstep.edits);
                cur_pos = bstep.prev_pos as usize;
            } else {
                let (u_cnt, bp_slice): (usize, &[UnitBp]) =
                    if let Some((uc, vec_bp)) = &saved_rep_bps[s_i] {
                        (*uc, vec_bp.as_slice())
                    } else {
                        (units.len(), sc.rep_bp.as_slice())
                    };
                let mut u_cur = bstep.last_unit;
                let mut p_cur = cur_pos;
                while u_cur != FIRST_UNIT_SENTINEL {
                    let cell = bp_slice[p_cur * u_cnt + usize::from(u_cur)];
                    total_edits += u32::from(cell.edits);
                    seg_chains[s_i].push((
                        u_cur,
                        cell.prev_pos,
                        u32::try_from(p_cur).unwrap_or(0),
                        cell.edits,
                    ));
                    p_cur = cell.prev_pos as usize;
                    u_cur = cell.prev_unit;
                }
                cur_pos = p_cur;
            }
        } else {
            total_edits += u32::from(bstep.edits);
            if cur_pos > bstep.prev_pos as usize {
                segment_counts[s_i] += bstep.fixed_units;
            }
            cur_pos = bstep.prev_pos as usize;
        }
    }

    let (unit_chain, unit_spans) =
        flatten_segment_chains(branch, &seg_chains, &mut segment_counts, &mut motif_counts);
    let mut bias = 0.0_f64;
    for (s_i, seg) in branch.segments.iter().enumerate() {
        if let CompiledSegment::Repeat { length_prior, .. } = seg {
            bias += length_prior.soft_boundary_ln_bias(segment_counts[s_i]);
        }
    }
    RawDpPath {
        ln_likelihood: best_ln + bias,
        total_edits,
        segment_counts,
        motif_counts,
        unit_chain,
        unit_spans,
    }
}

fn flatten_segment_chains(
    branch: &ClassBranch,
    seg_chains: &[Vec<(u16, u32, u32, u8)>],
    segment_counts: &mut [u32],
    motif_counts: &mut [u32],
) -> (Vec<u16>, Vec<UnitSpanRecord>) {
    let mut unit_chain = Vec::new();
    let mut unit_spans = Vec::new();
    for (s_i, rev_units) in seg_chains.iter().enumerate() {
        let CompiledSegment::Repeat { units, .. } = &branch.segments[s_i] else {
            continue;
        };
        let s16 = u16::try_from(s_i).unwrap_or(0);
        for &(u_idx, start_byte, end_byte, edits) in rev_units.iter().rev() {
            segment_counts[s_i] += 1;
            let motif_idx = units[usize::from(u_idx)].motif_idx;
            if let Some(mc) = motif_counts.get_mut(usize::from(motif_idx)) {
                *mc += 1;
            }
            unit_chain.push(motif_idx);
            unit_spans.push(UnitSpanRecord {
                seg_idx: s16,
                local_unit_idx: u_idx,
                unit_ord_1based: segment_counts[s_i],
                start_byte,
                end_byte,
                edits,
            });
        }
    }
    (unit_chain, unit_spans)
}
