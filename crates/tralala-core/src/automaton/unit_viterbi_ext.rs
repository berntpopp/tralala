//! Non-repeat segment transitions and path traceback for `unit_viterbi`.

use crate::automaton::base_dp::RawDpPath;
use crate::automaton::unit_viterbi::{
    BndStep, FIRST_UNIT_SENTINEL, LN_ZERO_REPEAT, UnitBp, UnitViterbiScratch, myers64_global_dist,
    scalar_global_dist_buf, span_emission_ln,
};
use crate::automaton::variant_scan::UnitSpanRecord;
use crate::catalog::{ClassBranch, CompiledSegment};
use crate::seq::revcomp_bytes;
use crate::simd::build_peq64;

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
            sc.relax_bnd(
                (seg_idx, n, pos),
                sc.bnd_cur[pos] + ln_weight,
                BndStep::skip(pos),
            );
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
                scalar_global_dist_buf(
                    lit_seq,
                    &slice_pack[pos..end_pos],
                    &mut sc.dp_prev,
                    &mut sc.dp_cur,
                )
            };
            let cand = sc.bnd_cur[pos] + ln_weight + span_emission_ln(pos, end_pos, d, sc);
            sc.relax_bnd(
                (seg_idx, n, end_pos),
                cand,
                BndStep {
                    prev_pos: u32::try_from(pos).unwrap_or(0),
                    edits: u16::try_from(d.min(65535)).unwrap_or(65535),
                    fixed_units,
                    last_unit: FIRST_UNIT_SENTINEL,
                },
            );
        }
    }
}

pub(crate) fn step_non_repeat_segment(
    seg_idx: usize,
    seg: &CompiledSegment,
    flags: (bool, bool),
    slice_pack: &[u8],
    sc: &mut UnitViterbiScratch,
) {
    let (flip, is_partial) = flags;
    let n = slice_pack.len();
    sc.bnd_next.clear();
    sc.bnd_next.resize(n + 1, f64::NEG_INFINITY);
    if is_partial {
        for pos in [0_usize, n] {
            if sc.bnd_cur[pos].is_finite() {
                sc.relax_bnd(
                    (seg_idx, n, pos),
                    sc.bnd_cur[pos] + LN_ZERO_REPEAT,
                    BndStep::skip(pos),
                );
            }
        }
    }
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

pub(crate) fn reconstruct_viterbi_path(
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
            total_edits += u32::from(bstep.edits);
            let mut p_cur = bstep.prev_pos as usize;
            let mut u_cur = bstep.last_unit;
            if u_cur != FIRST_UNIT_SENTINEL {
                let (u_cnt, bp_slice): (usize, &[UnitBp]) =
                    if let Some((uc, vec_bp)) = &saved_rep_bps[s_i] {
                        (*uc, vec_bp.as_slice())
                    } else {
                        (units.len(), sc.rep_bp.as_slice())
                    };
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
            }
            cur_pos = p_cur;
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
