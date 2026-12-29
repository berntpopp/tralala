//! `Myers64` single-pass unit-boundary DAG Viterbi (`|u| > 12 bp`, `Opus I8`).

use crate::automaton::base_dp::RawDpPath;
use crate::automaton::unit_viterbi_ext::{
    reconstruct_viterbi_path, relax_partial_tail, seed_partial_prefix_units,
    step_non_repeat_segment,
};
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
    pub(crate) peq_exact: Vec<bool>,
    pub(crate) slice_2bit: Vec<u8>,
    pub(crate) dp_prev: Vec<u32>,
    pub(crate) dp_cur: Vec<u32>,
    pub(crate) qual_prefix_match: Vec<f64>,
    pub(crate) qual_prefix_err: Vec<f64>,
    pub(crate) bnd_cur: Vec<f64>,
    pub(crate) bnd_next: Vec<f64>,
    pub(crate) bnd_trace: Vec<BndStep>,
    pub(crate) rep_scores: Vec<f64>,
    pub(crate) rep_bp: Vec<UnitBp>,
    /// Per-segment pooled repeat backpointer buffers reused across reads (`m >= 1`).
    pub(crate) saved_rep_bps: Vec<Option<Vec<UnitBp>>>,
    pub(crate) prefix_ln: Vec<f64>,
    pub(crate) prefix_unit: Vec<u16>,
    /// `(match ln, mean error ln per edit)` of the spans from the current start position, by
    /// span length: every unit scored from that start shares them.
    pub(crate) span_ln: Vec<(f64, f64)>,
    /// `(segment, end_pos, edits)` of the leading partial units seeded, the last per end wins.
    pub(crate) seed_edits: Vec<(usize, usize, u32)>,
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
    sc.peq_exact.clear();
    for u in units {
        if u.seq.len() <= 64
            && let Ok(p) = build_peq64(&u.seq)
        {
            sc.peq_exact.push(
                u.seq
                    .iter()
                    .all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T')),
            );
            sc.peqs.push([p[0], p[1], p[2], p[3], 0]);
        } else {
            sc.peq_exact.push(false);
            sc.peqs.push([0_u64; 5]);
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
    /// Shortest and longest unit.
    unit_bp: (usize, usize),
    is_partial: bool,
}

/// Per-unit edit open penalty shared between `record_unit_hit` and `effective_edit_cap`.
const EDIT_OPEN_PEN: f64 = -1.5;
/// Exact lower bound on per-edit log-likelihood cost (`eps <= 0.25 => ln_m - ln_mm >= ln(9)`).
pub(crate) const MIN_EDIT_SLOPE: f64 = 2.197_224_577_336_219_6;
/// Slack of the pruning bounds over the scored value (fused vs plain rounding, ~1e-12).
const BOUND_SLACK: f64 = 1e-6;

/// Fills `span_ln` for the spans `pos..end`, `end` in `lens.0..=lens.1` bases past `pos`, and
/// returns `(best match ln, smallest cost per edit)` over them.
fn load_span_ln(pos: usize, lens: (usize, usize), sc: &mut UnitViterbiScratch) -> (f64, f64) {
    sc.span_ln.clear();
    sc.span_ln
        .resize(lens.1 + 1, (f64::NEG_INFINITY, f64::NEG_INFINITY));
    let (m0, e0) = (sc.qual_prefix_match[pos], sc.qual_prefix_err[pos]);
    let mut best = (f64::NEG_INFINITY, f64::INFINITY);
    for len in lens.0..=lens.1 {
        let all_match = sc.qual_prefix_match[pos + len] - m0;
        let avg_err =
            (sc.qual_prefix_err[pos + len] - e0) / f64::from(u32::try_from(len).unwrap_or(1));
        sc.span_ln[len] = (all_match, avg_err);
        best = (best.0.max(all_match), best.1.min(-avg_err));
    }
    best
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
    let (all_match, avg_err) = sc.span_ln[end_pos - pos];
    let (open_pen, edits_ln) = if d > 0 {
        (EDIT_OPEN_PEN, f64::from(d) * avg_err)
    } else {
        (0.0, 0.0)
    };
    // The score to within `BOUND_SLACK`: most hits lose to the slot by far more.
    if pre_ln + all_match + edits_ln + open_pen + BOUND_SLACK <= sc.rep_scores[slot] {
        return;
    }
    let cand = pre_ln + span_emission_ln(pos, end_pos, d, sc) + open_pen;
    if cand > sc.rep_scores[slot] {
        sc.rep_scores[slot] = cand;
        sc.rep_bp[slot] = UnitBp {
            prev_pos: u32::try_from(pos).unwrap_or(0),
            prev_unit: pre_u,
            edits: u8::try_from(d.min(255)).unwrap_or(255),
        };
    }
}

/// Edits above which no span from this start beats `min_target`; `slope`: the cheapest edit.
fn effective_edit_cap(max_ln: f64, slope: f64, min_target: f64, edit_cap: u32) -> u32 {
    if !min_target.is_finite() {
        return edit_cap;
    }
    let budget = max_ln + EDIT_OPEN_PEN - min_target;
    if budget <= 0.0 {
        return 0;
    }
    let max_d = (budget / slope.max(MIN_EDIT_SLOPE)).ceil();
    if max_d.is_finite() && max_d < f64::from(edit_cap) {
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "non-negative and strictly below u32 edit_cap"
        )]
        let cap_d = max_d as u32;
        edit_cap.min(cap_d)
    } else {
        edit_cap
    }
}

fn sweep_unit_myers64(
    meta: (usize, usize, usize, u16),
    bounds: (usize, usize, usize, u32),
    (pre_ln, best_match, slope): (f64, f64, f64),
    u_seq: &[u8],
    sc: &mut UnitViterbiScratch,
) {
    let (pos, u_i, u_cnt, _) = meta;
    let (u_len, lower_pos, upper_pos, edit_cap) = bounds;
    let min_score = if sc.rep_scores[upper_pos * u_cnt + u_i].is_finite() {
        let mut m = f64::INFINITY;
        for end_pos in lower_pos..=upper_pos {
            m = m.min(sc.rep_scores[end_pos * u_cnt + u_i]);
        }
        m
    } else {
        f64::NEG_INFINITY
    };
    let max_ln = pre_ln + best_match + BOUND_SLACK;
    if max_ln <= min_score {
        return;
    }
    let eff_cap = effective_edit_cap(max_ln, slope, min_score, edit_cap);
    if eff_cap == 0 && sc.peq_exact[u_i] {
        let exact_end = pos + u_len;
        if (lower_pos..=upper_pos).contains(&exact_end)
            && sc.slice_2bit[pos..exact_end]
                .iter()
                .zip(u_seq)
                .all(|(&c, &b)| base_to_2bit(b) == Some(c))
        {
            record_unit_hit(meta, exact_end, 0, pre_ln, sc);
        }
        return;
    }
    let peq = sc.peqs[u_i];
    let mut pv = u64::MAX;
    let mut mv = 0_u64;
    let mut score = u32::try_from(u_len).unwrap_or(64);
    let shift = u32::try_from(u_len - 1).unwrap_or(0);
    // Phase 1: branchless warmup before `lower_pos` (cannot record a hit or fail `rem`).
    for &c in &sc.slice_2bit[pos..lower_pos - 1] {
        score = score.wrapping_add_signed(step_myers64(
            peq[usize::from(c)],
            &mut pv,
            &mut mv,
            shift,
            1,
        ));
    }
    // Phase 2: record hits in `lower_pos..=upper_pos` with early exit.
    for end_pos in lower_pos..=upper_pos {
        let eq = peq[usize::from(sc.slice_2bit[end_pos - 1])];
        score = score.wrapping_add_signed(step_myers64(eq, &mut pv, &mut mv, shift, 1));
        if score <= eff_cap {
            record_unit_hit(meta, end_pos, score, pre_ln, sc);
        }
        let rem = u32::try_from(upper_pos - end_pos).unwrap_or(u32::MAX);
        if score > eff_cap.saturating_add(rem) {
            break;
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
    let lens = (
        rctx.unit_bp.0.saturating_sub(rctx.band).max(1),
        (rctx.unit_bp.1 + rctx.band).min(n - pos),
    );
    let (best_match, slope) = load_span_ln(pos, lens, sc);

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
                sweep_unit_myers64(
                    meta,
                    (u_len, lower_pos, upper_pos, edit_cap),
                    (pre_ln, best_match, slope),
                    &u.seq,
                    sc,
                );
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
            relax_partial_tail(
                (rctx.seg_idx, pos, u_i, pre_u),
                pre_ln,
                (rctx.units, slice_pack),
                sc,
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
}

fn run_repeat_segment_dag(
    seg_idx: usize,
    seg: &CompiledSegment,
    slice_pack: &[u8],
    (max_var_band, is_partial): (usize, bool),
    sc: &mut UnitViterbiScratch,
) {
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
    init_repeat_dag_buffers(seg_idx, units, is_partial, slice_pack, sc);
    let max_u_len = units.iter().map(|u| u.seq.len()).max().unwrap_or(16);
    let min_u_len = units.iter().map(|u| u.seq.len()).min().unwrap_or(0);
    let rctx = RepeatStepCtx {
        seg_idx,
        units,
        end_states,
        floor_ln: *trans_floor_ln,
        band: (max_u_len >> 2).clamp(3, 16).max(max_var_band),
        unit_bp: (min_u_len, max_u_len),
        is_partial,
    };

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
    }
}

fn collect_repeat_exits_at_pos(
    pos: usize,
    n: usize,
    rctx: &RepeatStepCtx<'_>,
    sc: &mut UnitViterbiScratch,
) {
    let u_cnt = rctx.units.len();
    let row_base = pos * u_cnt;
    for u_i in 0..u_cnt {
        let val = sc.rep_scores[row_base + u_i];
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
    sc.seed_edits.clear();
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
    if m == 0 {
        return Some(RawDpPath {
            ln_likelihood: 0.0,
            total_edits: 0,
            segment_counts: Vec::new(),
            motif_counts: vec![0; motif_slots],
            unit_chain: Vec::new(),
            unit_spans: Vec::new(),
        });
    }

    init_viterbi_boundaries(n, m, view.quals, sc);
    let mut saved_rep_bps = std::mem::take(&mut sc.saved_rep_bps);
    if saved_rep_bps.len() < m {
        saved_rep_bps.resize_with(m, || None);
    }
    for (s_i, seg) in branch.segments.iter().enumerate() {
        if matches!(seg, CompiledSegment::Repeat { .. }) {
            if let Some(slot) = &mut saved_rep_bps[s_i] {
                std::mem::swap(slot, &mut sc.rep_bp);
            }
            run_repeat_segment_dag(s_i, seg, slice_pack, (max_var_band, is_partial), sc);
            let slot = saved_rep_bps[s_i].get_or_insert_with(Vec::new);
            std::mem::swap(slot, &mut sc.rep_bp);
        } else {
            step_non_repeat_segment(s_i, seg, (flip, is_partial), slice_pack, sc);
            if let Some(buf) = &mut saved_rep_bps[s_i] {
                buf.clear();
            }
        }
        std::mem::swap(&mut sc.bnd_cur, &mut sc.bnd_next);
    }

    let best_ln = sc.bnd_cur[n];
    let out = best_ln.is_finite().then(|| {
        reconstruct_viterbi_path(
            branch,
            (slice_pack, motif_slots),
            best_ln,
            &saved_rep_bps[..m],
            sc,
        )
    });
    sc.saved_rep_bps = saved_rep_bps;
    out
}

#[cfg(test)]
#[path = "unit_viterbi_tests.rs"]
mod tests;
