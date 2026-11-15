//! `Myers64` single-pass unit-boundary DAG Viterbi (`|u| > 12 bp`, `Opus I8`).

use crate::automaton::base_dp::RawDpPath;
use crate::automaton::unit_viterbi_ext::{reconstruct_viterbi_path, step_non_repeat_segment};
use crate::automaton::{PackSliceView, qual_emission_ln};
use crate::catalog::{ClassBranch, CompiledSegment, UnitDef};
use crate::seq::base_to_2bit;
use crate::simd::{build_peq64, step_myers64};

pub(crate) const FIRST_UNIT_SENTINEL: u16 = u16::MAX;
pub(crate) const LN_ZERO_REPEAT: f64 = -5.5;

/// Compact 8-byte backpointer for a completed unit at `(pos, unit_idx)`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct UnitBp {
    pub(crate) prev_pos: u32,
    pub(crate) prev_unit: u16,
    pub(crate) edits: u8,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct BndStep {
    pub(crate) prev_pos: u32,
    pub(crate) edits: u16,
    pub(crate) fixed_units: u32,
    pub(crate) last_unit: u16,
}

impl BndStep {
    pub(crate) const fn skip(pos: usize) -> Self {
        Self {
            #[expect(clippy::cast_possible_truncation, reason = "read len fits in u32")]
            prev_pos: pos as u32,
            edits: 0,
            fixed_units: 0,
            last_unit: FIRST_UNIT_SENTINEL,
        }
    }
}

/// Reusable scratch buffers for `unit_viterbi`.
#[derive(Debug, Default)]
pub(crate) struct UnitViterbiScratch {
    pub(crate) peqs: Vec<[u64; 5]>,
    pub(crate) slice_2bit: Vec<u8>,
    pub(crate) dp_prev: Vec<u32>,
    pub(crate) dp_cur: Vec<u32>,
    pub(crate) row_max: Vec<f64>,
    pub(crate) qual_prefix_match: Vec<f64>,
    pub(crate) qual_prefix_err: Vec<f64>,
    pub(crate) bnd_cur: Vec<f64>,
    pub(crate) bnd_next: Vec<f64>,
    pub(crate) bnd_trace: Vec<BndStep>,
    pub(crate) rep_scores: Vec<f64>,
    pub(crate) rep_bp: Vec<UnitBp>,
    pub(crate) prefix_ln: Vec<f64>,
    pub(crate) prefix_unit: Vec<u16>,
}

impl UnitViterbiScratch {
    #[inline]
    pub(crate) fn relax_bnd(&mut self, loc: (usize, usize, usize), cand: f64, step: BndStep) {
        let (seg_idx, n, end_pos) = loc;
        if cand > self.bnd_next[end_pos] {
            self.bnd_next[end_pos] = cand;
            self.bnd_trace[seg_idx * (n + 1) + end_pos] = step;
        }
    }
}

/// Anchored global `Myers64` edit distance between `pattern` (`len <= 64`) and `text`.
#[must_use]
pub fn myers64_global_dist(peq: &[u64; 4], pat_len: usize, text: &[u8]) -> u32 {
    if pat_len == 0 {
        return u32::try_from(text.len()).unwrap_or(u32::MAX);
    }
    let mut pv = u64::MAX;
    let mut mv = 0_u64;
    let mut score = u32::try_from(pat_len).unwrap_or(64);
    let shift = u32::try_from(pat_len - 1).unwrap_or(0);

    for &b in text {
        let eq = base_to_2bit(b).map_or(0, |c| peq[usize::from(c)]);
        score = score.wrapping_add_signed(step_myers64(eq, &mut pv, &mut mv, shift, 1));
    }
    score
}

pub(crate) fn scalar_global_dist_buf(
    pat: &[u8],
    text: &[u8],
    prev: &mut Vec<u32>,
    cur: &mut Vec<u32>,
) -> u32 {
    let m = pat.len();
    prev.clear();
    prev.extend(0..=u32::try_from(m).unwrap_or(0));
    cur.clear();
    cur.resize(m + 1, 0);
    for (j, &tb) in text.iter().enumerate() {
        cur[0] = u32::try_from(j + 1).unwrap_or(u32::MAX);
        for (i, &pb) in pat.iter().enumerate() {
            let sub = prev[i] + u32::from(pb != tb);
            let ins = prev[i + 1] + 1;
            let del = cur[i] + 1;
            cur[i + 1] = sub.min(ins).min(del);
        }
        std::mem::swap(prev, cur);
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
pub(crate) fn span_emission_ln(
    start_pos: usize,
    end_pos: usize,
    edits: u32,
    sc: &UnitViterbiScratch,
) -> f64 {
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

fn precompute_unit_myers(units: &[UnitDef], sc: &mut UnitViterbiScratch) {
    sc.peqs.clear();
    sc.peqs.extend(units.iter().map(|u| {
        if u.seq.len() <= 64
            && let Ok(p) = build_peq64(&u.seq)
        {
            [p[0], p[1], p[2], p[3], 0]
        } else {
            [0_u64; 5]
        }
    }));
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

#[inline]
fn record_unit_hit(
    meta: (usize, usize, usize, u16),
    end_pos: usize,
    d: u32,
    pre_ln: f64,
    sc: &mut UnitViterbiScratch,
) {
    let (pos, u_i, u_cnt, pre_u) = meta;
    let slot = end_pos * u_cnt + u_i;
    let open_pen = if d > 0 { -1.5 } else { 0.0 };
    // Exact upper bound: eps <= 0.25 => ln_m <= 0 and (ln_mm - ln_m) <= -ln(9) = -2.1972245773362196.
    let ub = if d == 0 {
        pre_ln
    } else {
        f64::from(d).mul_add(-2.197_224_577_336_219_6, pre_ln + open_pen)
    };
    if ub <= sc.rep_scores[slot] {
        return;
    }
    let cand = pre_ln + span_emission_ln(pos, end_pos, d, sc) + open_pen;
    if cand > sc.rep_scores[slot] {
        sc.rep_scores[slot] = cand;
        sc.row_max[end_pos] = sc.row_max[end_pos].max(cand);
        sc.rep_bp[slot] = UnitBp {
            prev_pos: u32::try_from(pos).unwrap_or(0),
            prev_unit: pre_u,
            edits: u8::try_from(d.min(255)).unwrap_or(255),
        };
    }
}

fn sweep_unit_myers64(
    meta: (usize, usize, usize, u16),
    bounds: (usize, usize, usize, u32),
    pre_ln: f64,
    sc: &mut UnitViterbiScratch,
) {
    let (pos, u_i, _, _) = meta;
    let (u_len, lower_pos, upper_pos, edit_cap) = bounds;
    let peq = sc.peqs[u_i];
    let mut pv = u64::MAX;
    let mut mv = 0_u64;
    let mut score = u32::try_from(u_len).unwrap_or(64);
    let shift = u32::try_from(u_len - 1).unwrap_or(0);
    for end_pos in (pos + 1)..=upper_pos {
        let eq = peq[usize::from(sc.slice_2bit[end_pos - 1])];
        score = score.wrapping_add_signed(step_myers64(eq, &mut pv, &mut mv, shift, 1));
        if end_pos >= lower_pos && score <= edit_cap {
            record_unit_hit(meta, end_pos, score, pre_ln, sc);
        }
    }
}

fn sweep_unit_scalar(
    meta: (usize, usize, usize, u16),
    bounds: (usize, usize, u32),
    u_seq: &[u8],
    slice_pack: &[u8],
    sc: &mut UnitViterbiScratch,
) {
    let (pos, u_i, _, _) = meta;
    let (lower_pos, upper_pos, edit_cap) = bounds;
    let pre_ln = sc.prefix_ln[u_i];
    let m = u_seq.len();
    sc.dp_prev.clear();
    sc.dp_prev.extend(0..=u32::try_from(m).unwrap_or(0));
    sc.dp_cur.clear();
    sc.dp_cur.resize(m + 1, 0);
    for end_pos in (pos + 1)..=upper_pos {
        let tb = slice_pack[end_pos - 1];
        sc.dp_cur[0] = u32::try_from(end_pos - pos).unwrap_or(u32::MAX);
        for (i, &pb) in u_seq.iter().enumerate() {
            let sub = sc.dp_prev[i] + u32::from(pb != tb);
            let ins = sc.dp_prev[i + 1] + 1;
            let del = sc.dp_cur[i] + 1;
            sc.dp_cur[i + 1] = sub.min(ins).min(del);
        }
        std::mem::swap(&mut sc.dp_prev, &mut sc.dp_cur);
        let d = sc.dp_prev[m];
        if end_pos >= lower_pos && d <= edit_cap {
            record_unit_hit(meta, end_pos, d, pre_ln, sc);
        }
    }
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
        let edit_cap = u32::try_from((u_len >> 1).max(rctx.band + 6).max(4)).unwrap_or(36);
        let lower_pos = pos.saturating_add(u_len.saturating_sub(rctx.band).max(1));
        let upper_pos = pos.saturating_add(u_len + rctx.band).min(n);
        let meta = (pos, u_i, u_cnt, pre_u);

        if lower_pos <= upper_pos {
            if u_len <= 64 {
                sweep_unit_myers64(meta, (u_len, lower_pos, upper_pos, edit_cap), pre_ln, sc);
            } else {
                sweep_unit_scalar(
                    meta,
                    (lower_pos, upper_pos, edit_cap),
                    &u.seq,
                    slice_pack,
                    sc,
                );
            }
        }
        if rctx.is_partial && pos < n && n - pos < u_len {
            let d = scalar_global_dist_buf(
                &u.seq[..(n - pos)],
                &slice_pack[pos..n],
                &mut sc.dp_prev,
                &mut sc.dp_cur,
            );
            let cand = pre_ln + span_emission_ln(pos, n, d, sc);
            sc.relax_bnd(
                (rctx.seg_idx, n, n),
                cand,
                BndStep {
                    prev_pos: u32::try_from(pos).unwrap_or(0),
                    edits: u16::try_from(d.min(65535)).unwrap_or(0),
                    fixed_units: 0,
                    last_unit: pre_u,
                },
            );
        }
    }
}

fn init_repeat_dag_buffers(
    seg_idx: usize,
    units: &[UnitDef],
    is_partial: bool,
    slice_pack: &[u8],
    sc: &mut UnitViterbiScratch,
) {
    let n = slice_pack.len();
    let u_cnt = units.len();
    precompute_unit_myers(units, sc);
    sc.slice_2bit.clear();
    sc.slice_2bit
        .extend(slice_pack.iter().map(|&b| base_to_2bit(b).unwrap_or(4)));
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
    sc.row_max.clear();
    sc.row_max.extend_from_slice(&sc.bnd_cur);
}

fn run_repeat_segment_dag(
    seg_idx: usize,
    seg: &CompiledSegment,
    slice_pack: &[u8],
    opts: (usize, bool, f64),
    sc: &mut UnitViterbiScratch,
) -> bool {
    let (max_var_band, is_partial, min_ln) = opts;
    let CompiledSegment::Repeat {
        units,
        trans_floor_ln,
        end_states,
        ..
    } = seg
    else {
        return true;
    };
    let n = slice_pack.len();
    init_repeat_dag_buffers(seg_idx, units, is_partial, slice_pack, sc);
    let max_u_len = units.iter().map(|u| u.seq.len()).max().unwrap_or(16);
    let rctx = RepeatStepCtx {
        seg_idx,
        units,
        end_states,
        floor_ln: *trans_floor_ln,
        band: (max_u_len >> 2).clamp(3, 16).max(max_var_band),
        is_partial,
    };

    let mut best_bnd_next = f64::NEG_INFINITY;
    for pos in 0..=n {
        if sc.bnd_cur[pos].is_finite() {
            sc.relax_bnd(
                (seg_idx, n, pos),
                sc.bnd_cur[pos] + LN_ZERO_REPEAT,
                BndStep::skip(pos),
            );
        }
        collect_repeat_exits_at_pos(pos, n, &rctx, sc);
        if pos < n && compute_unit_prefixes(pos, seg, sc) {
            relax_unit_transitions_from_pos(pos, slice_pack, &rctx, sc);
        }
        best_bnd_next = best_bnd_next.max(sc.bnd_next[pos]).max(sc.bnd_next[n]);
        if min_ln.is_finite() {
            let rem_max = sc.row_max[(pos + 1)..]
                .iter()
                .copied()
                .fold(best_bnd_next, f64::max);
            if rem_max < min_ln {
                return false;
            }
        }
    }
    true
}

fn seed_partial_prefix_units(
    seg_idx: usize,
    units: &[UnitDef],
    slice_pack: &[u8],
    is_partial: bool,
    sc: &mut UnitViterbiScratch,
) {
    if !is_partial || slice_pack.is_empty() || !sc.bnd_cur[0].is_finite() {
        return;
    }
    let base_bnd = sc.bnd_cur[0];
    let n = slice_pack.len();
    // A seeded boundary at `end_pos` really leaves the previous segment at pos 0: reuse that
    // step (without re-counting its fixed units) so traceback doesn't follow a stale literal.
    let prev_trace = seg_idx.checked_sub(1).map(|p| {
        let base = p * (n + 1);
        (
            base,
            BndStep {
                fixed_units: 0,
                ..sc.bnd_trace[base]
            },
        )
    });
    for u in units {
        let max_pre = (u.seq.len() - 1).min(n);
        for end_pos in 1..=max_pre {
            let suffix = &u.seq[(u.seq.len() - end_pos)..];
            let d = scalar_global_dist_buf(
                suffix,
                &slice_pack[..end_pos],
                &mut sc.dp_prev,
                &mut sc.dp_cur,
            );
            let cand = base_bnd - 0.25 + span_emission_ln(0, end_pos, d, sc);
            if cand > sc.bnd_cur[end_pos] {
                sc.bnd_cur[end_pos] = cand;
                if let Some((base, step)) = prev_trace {
                    sc.bnd_trace[base + end_pos] = step;
                }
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
        sc.relax_bnd(
            (rctx.seg_idx, n, pos),
            val + pen,
            BndStep {
                prev_pos: u32::try_from(pos).unwrap_or(0),
                edits: 0,
                fixed_units: 0,
                last_unit: u16_i,
            },
        );
    }
}

fn init_viterbi_boundaries(n: usize, m: usize, quals: Option<&[u8]>, sc: &mut UnitViterbiScratch) {
    build_qual_prefixes(n, quals, sc);
    sc.bnd_cur.clear();
    sc.bnd_cur.resize(n + 1, f64::NEG_INFINITY);
    sc.bnd_cur[0] = 0.0;
    sc.bnd_trace.clear();
    sc.bnd_trace.resize(m * (n + 1), BndStep::skip(0));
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
        return (0.0 >= view.min_ln_likelihood).then(|| RawDpPath {
            ln_likelihood: 0.0,
            total_edits: 0,
            segment_counts: vec![0; m],
            motif_counts: vec![0; motif_slots],
            unit_chain: Vec::new(),
            unit_spans: Vec::new(),
        });
    }

    init_viterbi_boundaries(n, m, view.quals, sc);
    let mut saved_rep_bps: Vec<Option<(usize, Vec<UnitBp>)>> = Vec::with_capacity(m);
    for (s_i, seg) in branch.segments.iter().enumerate() {
        if let CompiledSegment::Repeat { units, .. } = seg {
            if !run_repeat_segment_dag(
                s_i,
                seg,
                slice_pack,
                (max_var_band, is_partial, view.min_ln_likelihood),
                sc,
            ) {
                return None;
            }
            saved_rep_bps.push((m > 1).then(|| (units.len(), std::mem::take(&mut sc.rep_bp))));
        } else {
            step_non_repeat_segment(s_i, seg, (flip, is_partial), slice_pack, sc);
            saved_rep_bps.push(None);
        }
        std::mem::swap(&mut sc.bnd_cur, &mut sc.bnd_next);
        if view.min_ln_likelihood.is_finite()
            && sc.bnd_cur.iter().copied().fold(f64::NEG_INFINITY, f64::max) < view.min_ln_likelihood
        {
            return None;
        }
    }

    let best_ln = sc.bnd_cur[n];
    best_ln
        .is_finite()
        .then(|| reconstruct_viterbi_path(branch, (n, motif_slots), best_ln, &saved_rep_bps, sc))
}
