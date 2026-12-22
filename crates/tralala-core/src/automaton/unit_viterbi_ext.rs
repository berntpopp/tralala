//! Non-repeat segment transitions and path traceback for `unit_viterbi`.

use crate::automaton::base_dp::RawDpPath;
use crate::automaton::unit_viterbi::{
    BndStep, FIRST_UNIT_SENTINEL, LN_ZERO_REPEAT, MIN_EDIT_SLOPE, UnitBp, UnitViterbiScratch,
    scalar_global_dist_buf, span_emission_ln,
};
use crate::automaton::variant_scan::UnitSpanRecord;
use crate::catalog::{ClassBranch, CompiledSegment, UnitDef};
use crate::seq::{base_to_2bit, revcomp_bytes};
use crate::simd::{build_peq64, step_myers64};

/// Global edit distance of `lit` (non-empty) to every prefix of `text`, in `out[e - 1]`, from
/// one `Myers64` (`peq`) or scalar DP pass (#9). Each value is the running state of the
/// from-scratch `myers64_global_dist` / `scalar_global_dist_buf` fold, so it is bit-identical.
fn literal_prefix_dists(
    lit: &[u8],
    peq: Option<&[u64; 4]>,
    text: &[u8],
    sc: &mut UnitViterbiScratch,
    out: &mut Vec<u32>,
) {
    out.clear();
    let m = lit.len();
    if let Some(peq) = peq {
        let (mut pv, mut mv) = (u64::MAX, 0_u64);
        let mut score = u32::try_from(m).unwrap_or(64);
        let shift = u32::try_from(m - 1).unwrap_or(0);
        for &b in text {
            let eq = base_to_2bit(b).map_or(0, |c| peq[usize::from(c)]);
            score = score.wrapping_add_signed(step_myers64(eq, &mut pv, &mut mv, shift, 1));
            out.push(score);
        }
        return;
    }
    sc.dp_prev.clear();
    sc.dp_prev.extend(0..=u32::try_from(m).unwrap_or(0));
    sc.dp_cur.clear();
    sc.dp_cur.resize(m + 1, 0);
    for (j, &tb) in text.iter().enumerate() {
        sc.dp_cur[0] = u32::try_from(j + 1).unwrap_or(u32::MAX);
        for (i, &pb) in lit.iter().enumerate() {
            let sub = sc.dp_prev[i] + u32::from(pb != tb);
            let ins = sc.dp_prev[i + 1] + 1;
            let del = sc.dp_cur[i] + 1;
            sc.dp_cur[i + 1] = sub.min(ins).min(del);
        }
        std::mem::swap(&mut sc.dp_prev, &mut sc.dp_cur);
        out.push(sc.dp_prev[m]);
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
    let mut dists = Vec::new();
    for pos in 0..n {
        if !sc.bnd_cur[pos].is_finite() {
            continue;
        }
        let lower_pos = pos.saturating_add(l.saturating_sub(band).max(1));
        let upper_pos = pos.saturating_add(l + band).min(n);
        if lower_pos > upper_pos {
            continue;
        }
        let text = &slice_pack[pos..upper_pos];
        literal_prefix_dists(lit_seq, peq_opt.as_ref(), text, sc, &mut dists);
        for end_pos in lower_pos..=upper_pos {
            let d = dists[end_pos - pos - 1];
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

/// Global `Myers64` edit distance with exact early exit once `score > cap + rem` (`cap + 1`).
#[inline]
pub(crate) fn myers64_2bit_dist_bounded(
    peq: &[u64; 5],
    pat_len: usize,
    text_2bit: &[u8],
    cap: u32,
) -> u32 {
    if pat_len == 0 {
        return u32::try_from(text_2bit.len()).unwrap_or(u32::MAX);
    }
    let mut pv = u64::MAX;
    let mut mv = 0_u64;
    let mut score = u32::try_from(pat_len).unwrap_or(64);
    let shift = u32::try_from(pat_len - 1).unwrap_or(0);
    let len = text_2bit.len();
    for (i, &c) in text_2bit.iter().enumerate() {
        let eq = peq[usize::from(c)];
        score = score.wrapping_add_signed(step_myers64(eq, &mut pv, &mut mv, shift, 1));
        let rem = u32::try_from(len - 1 - i).unwrap_or(u32::MAX);
        if score > cap.saturating_add(rem) {
            return cap.saturating_add(1);
        }
    }
    score
}

/// Exact edit-distance cap above which `base_match - d * MIN_EDIT_SLOPE <= cur_best`.
#[inline]
fn partial_edit_cap(max_match: f64, cur_best: f64, span_len: usize) -> u32 {
    let max_span = u32::try_from(span_len).unwrap_or(u32::MAX);
    if !cur_best.is_finite() {
        return max_span;
    }
    let cap_f = ((max_match - cur_best) / MIN_EDIT_SLOPE).ceil();
    if cap_f.is_finite() && cap_f >= 0.0 && cap_f < f64::from(max_span) {
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "non-negative and strictly below u32 max_span"
        )]
        return cap_f as u32;
    }
    max_span
}

fn bounded_partial_dist(
    pat: &[u8],
    peq: &[u64; 5],
    (slice_pack, start, end): (&[u8], usize, usize),
    (fast, max_match, cur): (bool, f64, f64),
    sc: &mut UnitViterbiScratch,
) -> Option<u32> {
    let text = &slice_pack[start..end];
    if fast && pat == text {
        return Some(0);
    }
    if fast {
        let cap = partial_edit_cap(max_match, cur, pat.len());
        let d = myers64_2bit_dist_bounded(peq, pat.len(), &sc.slice_2bit[start..end], cap);
        (d <= cap).then_some(d)
    } else {
        Some(scalar_global_dist_buf(
            pat,
            text,
            &mut sc.dp_prev,
            &mut sc.dp_cur,
        ))
    }
}

pub(crate) fn relax_partial_tail(
    (seg_idx, pos, u_i, pre_u): (usize, usize, usize, u16),
    pre_ln: f64,
    (units, slice_pack): (&[UnitDef], &[u8]),
    sc: &mut UnitViterbiScratch,
) {
    let n = slice_pack.len();
    let tail_len = n - pos;
    let max_match = pre_ln + (sc.qual_prefix_match[n] - sc.qual_prefix_match[pos]);
    let cur = sc.bnd_next[n];
    if cur >= max_match {
        return;
    }
    let u = &units[u_i];
    let prefix = &u.seq[..tail_len];
    let fast = sc.peq_exact[u_i];
    let dup = units[..u_i].iter().enumerate().any(|(j, p)| {
        sc.peq_exact[j] == fast
            && sc.prefix_ln[j] >= pre_ln
            && p.seq.len() > tail_len
            && &p.seq[..tail_len] == prefix
    });
    if dup {
        return;
    }
    let peq = sc.peqs[u_i];
    let Some(d) = bounded_partial_dist(
        prefix,
        &peq,
        (slice_pack, pos, n),
        (fast, max_match, cur),
        sc,
    ) else {
        return;
    };
    let cand = pre_ln + span_emission_ln(pos, n, d, sc);
    sc.relax_bnd(
        (seg_idx, n, n),
        cand,
        BndStep {
            prev_pos: u32::try_from(pos).unwrap_or(0),
            edits: u16::try_from(d.min(65535)).unwrap_or(0),
            fixed_units: 0,
            last_unit: pre_u,
        },
    );
}

pub(crate) fn seed_partial_prefix_units(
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
    for (u_i, u) in units.iter().enumerate() {
        let max_pre = (u.seq.len() - 1).min(n);
        let fast = sc.peq_exact[u_i];
        for end_pos in 1..=max_pre {
            let max_match = base_bnd - 0.25 + sc.qual_prefix_match[end_pos];
            let cur = sc.bnd_cur[end_pos];
            if cur >= max_match {
                continue;
            }
            let suffix = &u.seq[(u.seq.len() - end_pos)..];
            let dup = units[..u_i].iter().enumerate().any(|(j, p)| {
                sc.peq_exact[j] == fast
                    && p.seq.len() > end_pos
                    && &p.seq[(p.seq.len() - end_pos)..] == suffix
            });
            if dup {
                continue;
            }
            // Units over 64 bp have no bit masks (`fast` is false): nothing to shift.
            let shift = if fast { u.seq.len() - end_pos } else { 0 };
            let peq = sc.peqs[u_i].map(|w| w >> shift);
            let Some(d) = bounded_partial_dist(
                suffix,
                &peq,
                (slice_pack, 0, end_pos),
                (fast, max_match, cur),
                sc,
            ) else {
                continue;
            };
            let cand = base_bnd - 0.25 + span_emission_ln(0, end_pos, d, sc);
            if cand > sc.bnd_cur[end_pos] {
                sc.bnd_cur[end_pos] = cand;
                sc.seed_edits.push((seg_idx, end_pos, d));
                if let Some((base, step)) = prev_trace {
                    sc.bnd_trace[base + end_pos] = step;
                }
            }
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
    saved_rep_bps: &[Option<Vec<UnitBp>>],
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
            let u_cnt = units.len();
            total_edits += u32::from(bstep.edits);
            let mut p_cur = bstep.prev_pos as usize;
            let mut u_cur = bstep.last_unit;
            if u_cur != FIRST_UNIT_SENTINEL {
                let bp_slice: &[UnitBp] = if let Some(vec_bp) = &saved_rep_bps[s_i] {
                    vec_bp.as_slice()
                } else {
                    sc.rep_bp.as_slice()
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
            // The path starts inside a unit here: that partial unit's edits.
            let seed = (sc.seed_edits.iter().rev()).find(|s| (s.0, s.1) == (s_i, cur_pos));
            total_edits += seed.map_or(0, |s| s.2);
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

#[cfg(test)]
mod tests {
    use super::relax_literal_block;
    use crate::automaton::unit_viterbi::{
        BndStep, FIRST_UNIT_SENTINEL, UnitViterbiScratch, myers64_global_dist,
        scalar_global_dist_buf, span_emission_ln,
    };
    use crate::simd::build_peq64;

    /// The pre-#9 per-`end_pos` from-scratch distance loop, kept as the parity reference.
    fn relax_literal_reference(
        lit: &[u8],
        ln_weight: f64,
        slice: &[u8],
        sc: &mut UnitViterbiScratch,
    ) {
        let (n, l) = (slice.len(), lit.len());
        let band = (l >> 2).clamp(2, 12);
        let peq_opt = (l <= 64).then(|| build_peq64(lit).unwrap_or([0_u64; 4]));
        for pos in 0..n {
            if !sc.bnd_cur[pos].is_finite() {
                continue;
            }
            let lower_pos = pos.saturating_add(l.saturating_sub(band).max(1));
            let upper_pos = pos.saturating_add(l + band).min(n);
            for end_pos in lower_pos..=upper_pos {
                let d = if let Some(peq) = &peq_opt {
                    myers64_global_dist(peq, l, &slice[pos..end_pos])
                } else {
                    scalar_global_dist_buf(
                        lit,
                        &slice[pos..end_pos],
                        &mut sc.dp_prev,
                        &mut sc.dp_cur,
                    )
                };
                let cand = sc.bnd_cur[pos] + ln_weight + span_emission_ln(pos, end_pos, d, sc);
                sc.relax_bnd(
                    (0, n, end_pos),
                    cand,
                    BndStep {
                        prev_pos: u32::try_from(pos).unwrap_or(0),
                        edits: u16::try_from(d.min(65535)).unwrap_or(65535),
                        fixed_units: 3,
                        last_unit: FIRST_UNIT_SENTINEL,
                    },
                );
            }
        }
    }

    fn scratch(n: usize, next: &mut impl FnMut(u32) -> u32) -> UnitViterbiScratch {
        let mut sc = UnitViterbiScratch::default();
        let (mut m, mut e) = (0.0, 0.0);
        sc.qual_prefix_match.push(m);
        sc.qual_prefix_err.push(e);
        for _ in 0..n {
            m -= f64::from(next(100)) / 997.0;
            e += f64::from(next(100)) / 113.0;
            sc.qual_prefix_match.push(m);
            sc.qual_prefix_err.push(e);
        }
        sc.bnd_cur = (0..=n)
            .map(|_| {
                if next(3) == 0 {
                    f64::NEG_INFINITY
                } else {
                    -f64::from(next(50))
                }
            })
            .collect();
        sc.bnd_next = vec![f64::NEG_INFINITY; n + 1];
        sc.bnd_trace = vec![BndStep::skip(0); n + 1];
        sc
    }

    /// #9: one incremental Myers / scalar pass per start relaxes exactly the boundaries, scores
    /// and backpointers of the from-scratch loop, for literals of 1-150 bp (both kernels), on
    /// mutated copies of the literal with `N`s.
    #[test]
    fn incremental_literal_sweep_matches_from_scratch_loop() {
        let mut state = 0x5eed_1234_u32;
        let mut next = |m: u32| {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (state >> 8) % m
        };
        for case in 0..60 {
            let l = 1 + usize::try_from(next(150)).unwrap_or(0);
            let lit: Vec<u8> = (0..l)
                .map(|_| b"ACGT"[usize::try_from(next(4)).unwrap_or(0)])
                .collect();
            let mut slice: Vec<u8> = [lit.as_slice(), &lit, &lit[..l >> 1]].concat();
            for _ in 0..next(8) {
                let at =
                    usize::try_from(next(u32::try_from(slice.len()).unwrap_or(1))).unwrap_or(0);
                slice[at] = b"ACGTN"[usize::try_from(next(5)).unwrap_or(0)];
            }
            let n = slice.len();
            let mut a = scratch(n, &mut next);
            let mut b = UnitViterbiScratch {
                qual_prefix_match: a.qual_prefix_match.clone(),
                qual_prefix_err: a.qual_prefix_err.clone(),
                bnd_cur: a.bnd_cur.clone(),
                bnd_next: a.bnd_next.clone(),
                bnd_trace: a.bnd_trace.clone(),
                ..UnitViterbiScratch::default()
            };
            relax_literal_block(0, &lit, (-0.25, 3), &slice, &mut a);
            relax_literal_reference(&lit, -0.25, &slice, &mut b);
            let bits = |sc: &UnitViterbiScratch| -> Vec<(u64, u32, u16, u32)> {
                sc.bnd_next
                    .iter()
                    .zip(&sc.bnd_trace)
                    .map(|(v, t)| (v.to_bits(), t.prev_pos, t.edits, t.fixed_units))
                    .collect()
            };
            assert_eq!(bits(&a), bits(&b), "case {case}, literal {l} bp");
        }
    }
}
