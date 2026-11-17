//! Flank-anchored partial tails placed at their anchored end of the grammar.
//!
//! The partial decomposition leaves both tail ends free, so a pure `CAG` tail read from the 3'
//! flank of `SCA17 (CAG)n CAACAGCAA (CAG)n` ties between the two `CAG` segments and lands in the
//! first (`[23, 0, 0]`). A tail joins its flank, so no non-empty literal can sit between the
//! anchored grammar end and the tail: the run belongs to the same-unit segment on that side.
//! Misplaced, it votes the last segment empty and bounds the wrong one.

use std::ops::Range;

use crate::catalog::types::CompiledSegment;
use crate::genotype::fragment::FlankingPartialFrag;
use crate::genotype::params::ShortModelParams;
use crate::genotype::segment_states::closed_segments;

fn unit_seqs(seg: &CompiledSegment) -> Option<Vec<&[u8]>> {
    match seg {
        CompiledSegment::Repeat { units, .. } => {
            Some(units.iter().map(|u| u.seq.as_slice()).collect())
        }
        _ => None,
    }
}

fn blocks(seg: &CompiledSegment) -> bool {
    match seg {
        CompiledSegment::Fixed { seq, .. } => !seq.is_empty(),
        CompiledSegment::Repeat { .. } => false,
        _ => true,
    }
}

/// Moves a tail's single-segment run to the same-unit repeat segment at its anchored end
/// (`from_seg0`: segment 0) when a non-empty literal separates it from that end.
pub(crate) fn anchor_tail_counts(segs: &[CompiledSegment], counts: &mut [u32], from_seg0: bool) {
    if segs.len() != counts.len() {
        return;
    }
    let order: Vec<usize> = if from_seg0 {
        (0..segs.len()).collect()
    } else {
        (0..segs.len()).rev().collect()
    };
    let Some(pos) = order.iter().position(|&i| counts[i] > 0) else {
        return;
    };
    let k = order[pos];
    let lone = counts.iter().enumerate().all(|(i, &c)| i == k || c == 0);
    if !lone || !order[..pos].iter().any(|&i| blocks(&segs[i])) {
        return;
    }
    let want = unit_seqs(&segs[k]);
    let edge = order[..pos]
        .iter()
        .copied()
        .find(|&i| want.is_some() && unit_seqs(&segs[i]) == want);
    if let Some(e) = edge {
        counts[e] = counts[k];
        counts[k] = 0;
    }
}

fn seg_bp(seg: &CompiledSegment, count: u32) -> usize {
    match seg {
        CompiledSegment::Repeat { units, .. } => {
            units.first().map_or(0, |u| u.seq.len()) * count as usize
        }
        CompiledSegment::Fixed { seq, .. } => seq.len(),
        _ => 0,
    }
}

/// Whether a tail closes a literal between two same-unit repeats (`SCA17 CAACAGCAA`) that its
/// bases do not show exactly where the counts put it: the 5' `CAACAACAA` read as the literal
/// votes a first tract of 3. Such a tail cannot tell the tracts apart and must not vote.
pub(crate) fn literal_ambiguous(
    segs: &[CompiledSegment],
    (counts, tail): (&[u32], &[u8]),
    (from_seg0, min_run): (bool, u32),
) -> bool {
    if segs.len() != counts.len() {
        return false;
    }
    let (done, _) = closed_segments(counts, from_seg0, min_run);
    let bp = |r: Range<usize>| -> usize { r.map(|i| seg_bp(&segs[i], counts[i])).sum() };
    (1..segs.len().saturating_sub(1)).any(|i| {
        let CompiledSegment::Fixed { seq, .. } = &segs[i] else {
            return false;
        };
        let same =
            unit_seqs(&segs[i - 1]).is_some() && unit_seqs(&segs[i - 1]) == unit_seqs(&segs[i + 1]);
        if seq.is_empty() || !same || !done.contains(&i) {
            return false;
        }
        let at = if from_seg0 {
            Some(bp(0..i))
        } else {
            tail.len().checked_sub(bp(i + 1..segs.len()) + seq.len())
        };
        at.and_then(|a| tail.get(a..a + seq.len())) != Some(seq.as_slice())
    })
}

/// Partial-read factor: stutter on each completed segment (tempered by `segment_cross_weight`
/// through a literal) and the open one's lower bound, scored like the 1-D bound: a 3' `SCA17`
/// tail of 25 units bounds the last tract, not the total. That bound replaces the 1-D one
/// (`total_bound`, divided out), as an enclosing read's segment stutter does. 1 on another branch.
pub(crate) fn partial_state_factor(
    f: &FlankingPartialFrag,
    (branch_id, state, total_bound): (&str, &[u32], f64),
    stutter: &dyn Fn(u32, u32) -> f64,
    p: &ShortModelParams,
) -> f64 {
    if f.branch_id != branch_id || f.segments.len() != state.len() {
        return 1.0;
    }
    let w = [1.0, p.segment_cross_weight][usize::from(f.crosses_literal)];
    let (done, open) = closed_segments(&f.segments, f.from_seg0, p.segment_min_run);
    let bound = open.map_or(1.0, |j| match state[j].saturating_add(1) {
        h if h > f.segments[j] => 1.0,
        h if h == f.segments[j] => p.partial_step_factor,
        _ => p.short_floor_eps,
    } / total_bound.max(f64::MIN_POSITIVE));
    bound
        * done
            .map(|i| stutter(f.segments[i], state[i]))
            .map(|x| x.powf(w))
            .product::<f64>()
}

#[cfg(test)]
mod tests {
    use super::{anchor_tail_counts, literal_ambiguous};
    use crate::catalog::types::{CompiledSegment, SegmentLengthPrior, UnitDef};

    fn rep(seq: &[u8]) -> CompiledSegment {
        CompiledSegment::Repeat {
            id: "r".to_owned(),
            units: vec![UnitDef {
                symbol: "u".to_owned(),
                seq: seq.to_vec(),
                motif_idx: 0,
            }],
            start_ln: vec![0.0],
            trans_ln_sparse: vec![Vec::new()],
            trans_floor_ln: 0.0,
            end_states: vec![0],
            length_prior: SegmentLengthPrior::Uniform { min: 0, max: 1000 },
        }
    }

    fn lit(seq: &[u8]) -> CompiledSegment {
        CompiledSegment::Fixed {
            id: "l".to_owned(),
            seq: seq.to_vec(),
            counted_units: 0,
        }
    }

    /// `SCA17`: a pure `CAG` tail from the 3' flank belongs to the last segment.
    #[test]
    fn three_prime_tail_moves_past_the_literal() {
        let segs = [rep(b"CAG"), lit(b"CAACAGCAA"), rep(b"CAG")];
        let mut c = [23, 0, 0];
        anchor_tail_counts(&segs, &mut c, false);
        assert_eq!(c, [0, 0, 23]);
        let mut c = [0, 0, 23];
        anchor_tail_counts(&segs, &mut c, true);
        assert_eq!(c, [23, 0, 0]);
    }

    /// Tails through the literal, from their own end, of another motif, or with no literal stay.
    #[test]
    fn placed_or_unmatched_tails_stay() {
        let segs = [rep(b"CAG"), lit(b"CAACAGCAA"), rep(b"CAG")];
        for (c0, from_seg0) in [
            ([12, 0, 27], false),
            ([0, 0, 20], false),
            ([23, 0, 0], true),
        ] {
            let mut c = c0;
            anchor_tail_counts(&segs, &mut c, from_seg0);
            assert_eq!(c, c0);
        }
        let mut c = [23, 0, 0];
        anchor_tail_counts(&[rep(b"CAG"), lit(b"GAG"), rep(b"GCG")], &mut c, false);
        assert_eq!(c, [23, 0, 0]);
        let mut c = [23, 0];
        anchor_tail_counts(&[rep(b"GAA"), rep(b"GAAGGA")], &mut c, false);
        assert_eq!(c, [23, 0]);
    }

    /// `SCA17` 5' tail `(CAG)3 CAACAACAA (CAG)4`: decomposed `[3, 0, 4]`, the literal it shows
    /// is not `CAACAGCAA`; the true literal, or one on a two-family locus, is not ambiguous.
    #[test]
    fn an_inexact_literal_between_same_unit_tracts_is_ambiguous() {
        let segs = [rep(b"CAG"), lit(b"CAACAGCAA"), rep(b"CAG")];
        let wrong = b"CAGCAGCAGCAACAACAACAGCAGCAGCAG";
        assert!(literal_ambiguous(&segs, (&[3, 0, 4], wrong), (true, 2)));
        let right = b"CAGCAGCAGCAGCAACAGCAACAGCAG";
        assert!(!literal_ambiguous(&segs, (&[4, 0, 2], right), (true, 2)));
        assert!(!literal_ambiguous(&segs, (&[4, 0, 2], right), (false, 2)));
        assert!(literal_ambiguous(&segs, (&[3, 0, 3], right), (false, 2)));
        // Open at the literal side: nothing closed, nothing to vote.
        assert!(!literal_ambiguous(&segs, (&[0, 0, 9], wrong), (false, 2)));
        let runx = [rep(b"CAG"), lit(b"GAG"), rep(b"GCG")];
        assert!(!literal_ambiguous(&runx, (&[3, 0, 4], wrong), (true, 2)));
    }
}
