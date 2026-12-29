//! Base-level cyclic wraparound Viterbi DP (`|u| <= 12 bp`) with zero-churn scratch buffers.

use crate::automaton::base_dp_graph::{RepeatWrapMeta, StateGraphBuffers, compile_branch_graph};
use crate::automaton::variant_scan::UnitSpanRecord;
use crate::automaton::{PackSliceView, qual_emission_ln};
use crate::catalog::{ClassBranch, CompiledSegment};

const BND_SENTINEL: u16 = u16::MAX;
/// Hard cell cap for `bp_grid` (`4 Mi * 4 B = 16 MiB` per thread, issue #14).
pub(crate) const MAX_BP_CELLS: usize = 4 << 20;
pub(crate) const LN_INS: f64 = -5.5;
pub(crate) const LN_DEL: f64 = -5.5;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum BpOp {
    StepMatch,
    StepMismatch,
    ReadIns,
    TmplDel,
}

#[derive(Debug, Clone, Copy)]
struct BpCell {
    prev_st: u16,
    op: BpOp,
}

/// Raw base-DP output before variant rescue and `DecompositionResult` packaging.
pub(crate) struct RawDpPath {
    pub(crate) ln_likelihood: f64,
    pub(crate) total_edits: u32,
    pub(crate) segment_counts: Vec<u32>,
    pub(crate) motif_counts: Vec<u32>,
    pub(crate) unit_chain: Vec<u16>,
    pub(crate) unit_spans: Vec<UnitSpanRecord>,
}

/// Reusable heap buffers for `base_dp`.
#[derive(Debug, Default)]
pub(crate) struct BaseDpScratch {
    /// Long-read slices: deleting a homopolymer-plus-one unit's odd base costs at least this
    /// column's mismatch (#81).
    pub(crate) del_at_mismatch: bool,
    graph: StateGraphBuffers,
    bnd_scores: Vec<f64>,
    bnd_origins: Vec<u16>,
    dp_prev: Vec<f64>,
    dp_cur: Vec<f64>,
    in_scores: Vec<f64>,
    in_origins: Vec<u16>,
    bp_grid: Vec<BpCell>,
    trace_events: Vec<(u16, u32, u32, u8)>,
}

trait VecFillExt<T: Copy> {
    fn assign_or_init(&mut self, len: usize, val: T);
}

impl<T: Copy> VecFillExt<T> for Vec<T> {
    fn assign_or_init(&mut self, len: usize, val: T) {
        self.clear();
        self.resize(len, val);
    }
}

fn compute_boundaries_and_entries(
    branch: &ClassBranch,
    scores: &[f64],
    lead_bnd0: f64,
    sc: &mut BaseDpScratch,
) {
    let m = sc.graph.seg_meta.len();
    sc.bnd_scores.assign_or_init(m + 1, f64::NEG_INFINITY);
    sc.bnd_origins.assign_or_init(m + 1, BND_SENTINEL);
    sc.bnd_scores[0] = lead_bnd0;

    for s in 0..m {
        let cur_val = sc.bnd_scores[s];
        let cur_origin = sc.bnd_origins[s];
        if let Some(byp) = sc.graph.seg_meta[s].bypass_ln {
            let cand = cur_val + byp;
            if cand > sc.bnd_scores[s + 1] {
                sc.bnd_scores[s + 1] = cand;
                sc.bnd_origins[s + 1] = cur_origin;
            }
        }
        for &(l_st, ext_ln) in &sc.graph.exit_edges[sc.graph.seg_meta[s].exits.clone()] {
            let cand = scores[usize::from(l_st)] + ext_ln;
            if cand > sc.bnd_scores[s + 1] {
                sc.bnd_scores[s + 1] = cand;
                sc.bnd_origins[s + 1] = l_st;
            }
        }
    }

    let n_st = sc.graph.states.len();
    sc.in_scores.assign_or_init(n_st, f64::NEG_INFINITY);
    sc.in_origins.assign_or_init(n_st, BND_SENTINEL);
    for (st_i, st) in sc.graph.states.iter().enumerate() {
        if !st.is_first {
            sc.in_scores[st_i] = scores[st_i - 1];
            sc.in_origins[st_i] = u16::try_from(st_i - 1).unwrap_or(0);
        }
    }
    for s in 0..m {
        let bnd_val = sc.bnd_scores[s];
        let bnd_origin = sc.bnd_origins[s];
        for &(f_st, ent_ln) in &sc.graph.entry_edges[sc.graph.seg_meta[s].entries.clone()] {
            let idx = usize::from(f_st);
            let cand = bnd_val + ent_ln;
            if cand > sc.in_scores[idx] {
                sc.in_scores[idx] = cand;
                sc.in_origins[idx] = bnd_origin;
            }
        }
        if let Some(rw) = &sc.graph.seg_meta[s].repeat_wrap {
            let first = &sc.graph.repeat_first_states[rw.units.clone()];
            let last = &sc.graph.repeat_last_states[rw.units.clone()];
            apply_repeat_wraparound(
                branch,
                (rw, first, last),
                scores,
                &mut sc.in_scores,
                &mut sc.in_origins,
            );
        }
    }
}

fn apply_repeat_wraparound(
    branch: &ClassBranch,
    (rw, first_states, last_states): (&RepeatWrapMeta, &[u16], &[u16]),
    scores: &[f64],
    in_scores: &mut [f64],
    in_origins: &mut [u16],
) {
    let CompiledSegment::Repeat {
        trans_ln_sparse, ..
    } = &branch.segments[rw.seg_idx]
    else {
        return;
    };
    let mut top_score = f64::NEG_INFINITY;
    let mut top_state = BND_SENTINEL;
    for &l_st in last_states {
        let val = scores[usize::from(l_st)];
        if val > top_score {
            top_score = val;
            top_state = l_st;
        }
    }
    if !top_score.is_finite() {
        return;
    }
    let floor_cand = top_score + rw.floor_ln;
    for &f_st in first_states {
        let dst = usize::from(f_st);
        if floor_cand > in_scores[dst] {
            in_scores[dst] = floor_cand;
            in_origins[dst] = top_state;
        }
    }
    for (u_prev, row) in trans_ln_sparse.iter().enumerate() {
        let from_state = last_states[u_prev];
        let from_score = scores[usize::from(from_state)];
        if !from_score.is_finite() {
            continue;
        }
        for &(u_next, ln_p) in row {
            let dst = usize::from(first_states[usize::from(u_next)]);
            let cand = from_score + ln_p;
            if cand > in_scores[dst] {
                in_scores[dst] = cand;
                in_origins[dst] = from_state;
            }
        }
    }
}

/// `ln_del` prices deleting a homopolymer-plus-one unit's odd base; on long reads it is never
/// cheaper than the column's mismatch, else a run of one-substitution units (a pure `TTTTT`
/// decoy in a `TTTTA` run) decodes as more units that each drop their `A` (#81). Every other
/// deletion keeps the flat price: pricing them all so shifted 1000-1500-unit pure tracts
/// (`CAG`, `ATTCT`, `AAGGG`) 1-2 units down.
///
/// A deletion run may cross a unit or segment boundary, so passes repeat until none can (#34).
/// `lead_bnd0`: the score of entering the first segment at this column.
fn relax_template_deletions(
    branch: &ClassBranch,
    (col_offset, ln_del, lead_bnd0): (usize, f64, f64),
    sc: &mut BaseDpScratch,
) {
    loop {
        let scores = std::mem::take(&mut sc.dp_cur);
        compute_boundaries_and_entries(branch, &scores, lead_bnd0, sc);
        sc.dp_cur = scores;
        if !deletion_pass((col_offset, ln_del), sc) {
            return;
        }
    }
}

/// One in-order pass of template deletions over the column; returns whether a segment or unit end
/// it raised could still raise a first state. Every entry weight is a log-probability, so an end
/// raised to `v` offers a first state at most `v + LN_DEL`.
fn deletion_pass((col_offset, ln_del): (usize, f64), sc: &mut BaseDpScratch) -> bool {
    let (mut raised_end, mut lowest_first) = (f64::NEG_INFINITY, f64::INFINITY);
    for (st_i, st) in sc.graph.states.iter().enumerate() {
        let (prev_val, prev_id) = if st.is_first {
            (sc.in_scores[st_i], sc.in_origins[st_i])
        } else {
            (sc.dp_cur[st_i - 1], u16::try_from(st_i - 1).unwrap_or(0))
        };
        let cand = prev_val + if st.odd_base { ln_del } else { LN_DEL };
        if cand > sc.dp_cur[st_i] {
            sc.dp_cur[st_i] = cand;
            sc.bp_grid[col_offset + st_i] = BpCell {
                prev_st: prev_id,
                op: BpOp::TmplDel,
            };
            // The last state of a unit or block: a segment exit or a repeat wrap leaves it.
            if (sc.graph.states.get(st_i + 1)).is_none_or(|next| next.is_first) {
                raised_end = raised_end.max(cand);
            }
        }
        if st.is_first {
            lowest_first = lowest_first.min(sc.dp_cur[st_i]);
        }
    }
    raised_end + LN_DEL > lowest_first
}

fn step_dp_column(branch: &ClassBranch, col: usize, base: u8, qual: u8, sc: &mut BaseDpScratch) {
    let n_st = sc.graph.states.len();
    let col_offset = (col + 1) * n_st;
    let (ln_m, ln_mm) = qual_emission_ln(qual);

    for st_i in 0..n_st {
        let is_match = base == sc.graph.states[st_i].expected_base;
        let step_val = sc.in_scores[st_i] + if is_match { ln_m } else { ln_mm };
        let ins_val = sc.dp_prev[st_i] + LN_INS;
        if step_val >= ins_val {
            sc.dp_cur[st_i] = step_val;
            sc.bp_grid[col_offset + st_i] = BpCell {
                prev_st: sc.in_origins[st_i],
                op: if is_match {
                    BpOp::StepMatch
                } else {
                    BpOp::StepMismatch
                },
            };
        } else {
            sc.dp_cur[st_i] = ins_val;
            sc.bp_grid[col_offset + st_i] = BpCell {
                prev_st: u16::try_from(st_i).unwrap_or(0),
                op: BpOp::ReadIns,
            };
        }
    }
    let ln_del = if sc.del_at_mismatch {
        LN_DEL.min(ln_mm)
    } else {
        LN_DEL
    };
    relax_template_deletions(branch, (col_offset, ln_del, f64::NEG_INFINITY), sc);
}

fn advance_dp_columns(
    branch: &ClassBranch,
    view: PackSliceView<'_>,
    is_partial: bool,
    sc: &mut BaseDpScratch,
) {
    for (col, &b) in view.seq.iter().enumerate() {
        let lead_bnd0 = if col == 0 {
            0.0
        } else {
            LN_INS * f64::from(u32::try_from(col).unwrap_or(0))
        };
        let scores = std::mem::take(&mut sc.dp_prev);
        compute_boundaries_and_entries(branch, &scores, lead_bnd0, sc);
        sc.dp_prev = scores;
        if col == 0 && is_partial {
            // Reset origin to `BND_SENTINEL` so mid-locus partial reads never trace phantom col-0 deletions.
            for (ent, orig) in sc.in_scores.iter_mut().zip(&mut sc.in_origins) {
                if -0.25 > *ent {
                    *ent = -0.25;
                    *orig = BND_SENTINEL;
                }
            }
        }
        let q = view.quals.and_then(|qs| qs.get(col).copied()).unwrap_or(30);
        step_dp_column(branch, col, b, q, sc);
        std::mem::swap(&mut sc.dp_prev, &mut sc.dp_cur);
    }
}

/// Runs cyclic wraparound base-level Viterbi DP on `view` (`|u| <= 12`).
pub(crate) fn run_base_dp(
    branch: &ClassBranch,
    view: PackSliceView<'_>,
    motif_slots: usize,
    flags: (bool, bool),
    sc: &mut BaseDpScratch,
) -> Option<RawDpPath> {
    let (_flip, is_partial) = flags;
    let slice_pack = view.seq;
    compile_branch_graph(branch, flags, &mut sc.graph);
    let n_st = sc.graph.states.len();
    if n_st >= usize::from(BND_SENTINEL) {
        return None;
    }
    if n_st == 0 {
        let ln_likelihood = if slice_pack.is_empty() {
            0.0
        } else {
            LN_INS * f64::from(u32::try_from(slice_pack.len()).unwrap_or(u32::MAX))
        };
        return Some(RawDpPath {
            ln_likelihood,
            total_edits: u32::try_from(slice_pack.len()).unwrap_or(u32::MAX),
            segment_counts: vec![0; branch.segments.len()],
            motif_counts: vec![0; motif_slots],
            unit_chain: Vec::new(),
            unit_spans: Vec::new(),
        });
    }

    let grid_len = (slice_pack.len() + 1)
        .checked_mul(n_st)
        .filter(|&cells| cells <= MAX_BP_CELLS)?;
    sc.bp_grid.assign_or_init(
        grid_len,
        BpCell {
            prev_st: BND_SENTINEL,
            op: BpOp::StepMatch,
        },
    );
    sc.dp_prev.assign_or_init(n_st, f64::NEG_INFINITY);
    sc.dp_cur.assign_or_init(n_st, f64::NEG_INFINITY);
    relax_template_deletions(branch, (0, LN_DEL, 0.0), sc);
    std::mem::swap(&mut sc.dp_prev, &mut sc.dp_cur);
    advance_dp_columns(branch, view, is_partial, sc);
    extract_best_path(branch, slice_pack.len(), motif_slots, is_partial, sc)
}

fn extract_best_path(
    branch: &ClassBranch,
    slice_len: usize,
    motif_slots: usize,
    is_partial: bool,
    sc: &mut BaseDpScratch,
) -> Option<RawDpPath> {
    let lead_all_ins = LN_INS * f64::from(u32::try_from(slice_len).unwrap_or(0));
    let scores = std::mem::take(&mut sc.dp_prev);
    compute_boundaries_and_entries(branch, &scores, lead_all_ins, sc);
    sc.dp_prev = scores;
    let m = sc.graph.seg_meta.len();
    let mut best_ln = sc.bnd_scores[m];
    let mut end_st = sc.bnd_origins[m];

    if is_partial {
        for (st_i, &score) in sc.dp_prev.iter().enumerate() {
            if score > best_ln {
                best_ln = score;
                end_st = u16::try_from(st_i).unwrap_or(0);
            }
        }
    }
    if !best_ln.is_finite() {
        return None;
    }
    Some(traceback_base_dp(
        branch,
        motif_slots,
        (slice_len, best_ln, end_st),
        sc,
    ))
}

fn traceback_base_dp(
    branch: &ClassBranch,
    motif_slots: usize,
    end_info: (usize, f64, u16),
    sc: &mut BaseDpScratch,
) -> RawDpPath {
    let (slice_len, best_ln, end_st) = end_info;
    let n_st = sc.graph.states.len();
    let mut col = slice_len;
    let mut cur = end_st;
    let mut total_edits = 0_u32;
    sc.trace_events.clear();

    let mut cur_unit_edits = 0_u8;
    let mut tracking_unit = false;
    while cur != BND_SENTINEL {
        let cell = sc.bp_grid[col * n_st + usize::from(cur)];
        let step_edit = u8::from(!matches!(cell.op, BpOp::StepMatch));
        total_edits += u32::from(step_edit);
        if tracking_unit {
            cur_unit_edits = cur_unit_edits.saturating_add(step_edit);
        }

        if !matches!(cell.op, BpOp::ReadIns) {
            if sc.graph.states[usize::from(cur)].completed.is_some() {
                let end_b = u32::try_from(col).unwrap_or(0);
                sc.trace_events.push((cur, 0, end_b, 0));
                cur_unit_edits = step_edit;
                tracking_unit = true;
            }
            if sc.graph.states[usize::from(cur)].unit_start && tracking_unit {
                let start_b = if matches!(cell.op, BpOp::TmplDel) {
                    u32::try_from(col).unwrap_or(0)
                } else {
                    u32::try_from(col.saturating_sub(1)).unwrap_or(0)
                };
                if let Some(last_ev) = sc.trace_events.last_mut() {
                    last_ev.1 = start_b;
                    last_ev.3 = cur_unit_edits;
                }
                cur_unit_edits = 0;
                tracking_unit = false;
            }
        }
        match cell.op {
            BpOp::StepMatch | BpOp::StepMismatch => {
                col = col.saturating_sub(1);
                cur = cell.prev_st;
            }
            BpOp::ReadIns => {
                col = col.saturating_sub(1);
            }
            BpOp::TmplDel => {
                cur = cell.prev_st;
            }
        }
    }
    if tracking_unit {
        sc.trace_events.pop();
    }
    total_edits += u32::try_from(col).unwrap_or(0);
    finalize_trace_events(branch, motif_slots, best_ln, total_edits, sc)
}

fn finalize_trace_events(
    branch: &ClassBranch,
    motif_slots: usize,
    best_ln: f64,
    total_edits: u32,
    sc: &mut BaseDpScratch,
) -> RawDpPath {
    let mut segment_counts = vec![0_u32; branch.segments.len()];
    let mut motif_counts = vec![0_u32; motif_slots];
    let mut unit_chain = Vec::new();
    let mut unit_spans = Vec::new();

    for &(st_u16, start_byte, end_byte, edits) in sc.trace_events.iter().rev() {
        let st = sc.graph.states[usize::from(st_u16)];
        let Some(tag) = st.completed else {
            continue;
        };
        let s_idx = usize::from(st.seg_idx);
        // A block or unit deleted from end to end is not in the read (#34).
        if end_byte <= start_byte {
            continue;
        }
        if tag.is_unit {
            segment_counts[s_idx] += 1;
            if let Some(mc) = motif_counts.get_mut(usize::from(tag.motif_idx)) {
                *mc += 1;
            }
            unit_chain.push(tag.motif_idx);
            unit_spans.push(UnitSpanRecord {
                seg_idx: st.seg_idx,
                local_unit_idx: tag.local_unit_idx,
                unit_ord_1based: segment_counts[s_idx],
                start_byte,
                end_byte,
                edits,
            });
        } else {
            segment_counts[s_idx] += tag.fixed_counted_units;
        }
    }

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

#[cfg(test)]
#[path = "base_dp_tests.rs"]
mod tests;
