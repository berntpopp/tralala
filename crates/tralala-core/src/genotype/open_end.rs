//! What an open tail of a fixed-end read has not seen: the fixed units past its open repeat.
//!
//! `SCA3_ATXN3` is 8 variable `CTG` and 6 fixed units behind an interruption. A tail of 14 pure
//! `CTG` is not an allele of 14: the interruption and its units are still to come, so the allele
//! holds at least 20. The unit bound (`min_units`) leaves them out. Here the literal takes the
//! place of the far flank: the tail's last `b` bases are weighed as its first `b`
//! ([`far_end_llrs`]), so a tail that does end inside the literal is not owed it twice.

use super::fragment::ClassifyEnv;
use super::weak_anchor::far_end_llrs;
use crate::catalog::types::{ClassBranch, CompiledSegment, SegmentLengthPrior};
use crate::genotype::edge_chance::shift_far_llrs;
use crate::genotype::segment_states::closed_segments;
use crate::seq::revcomp_bytes;

/// The open end of a tail before fixed counted units.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct OpenEnd {
    /// Length past the open repeat: the literals, and the shortest later variable repeat.
    pub(crate) rest_bp: u32,
    /// `[b]`: log-likelihood ratio of the tail's far `b` bases as the first `b` past the open
    /// repeat, against the repeat going on.
    pub(crate) llrs: Vec<f64>,
}

/// Bases of `seg` when its length is fixed, else of its fewest units; whether it is fixed; and
/// the clinical units a counted one holds.
fn known_part(seg: &CompiledSegment) -> Option<(Vec<u8>, bool, u32)> {
    match seg {
        CompiledSegment::Fixed {
            seq, counted_units, ..
        } => Some((seq.clone(), true, *counted_units)),
        CompiledSegment::Repeat {
            units,
            length_prior,
            ..
        } => {
            let (n, fixed) = match length_prior {
                SegmentLengthPrior::Fixed(n) => (*n, true),
                SegmentLengthPrior::Uniform { min, .. }
                | SegmentLengthPrior::TruncatedNormal { min, .. } => (*min, false),
                SegmentLengthPrior::Empirical { .. } | SegmentLengthPrior::Unbounded => (0, false),
            };
            let [unit] = units.as_slice() else {
                return None;
            };
            Some((unit.seq.repeat(n as usize), fixed, n))
        }
        _ => None,
    }
}

/// The segments past open repeat `j` (toward the end unless `from_seg0` is false): their length,
/// the literal next to `j` in pack orientation, whether it reaches the end of the grammar, and
/// their counted units.
fn past_open(cb: &ClassBranch, j: usize, from_seg0: bool) -> Option<(usize, Vec<u8>, bool, u32)> {
    let past: Vec<usize> = if from_seg0 {
        (j + 1..cb.segments.len()).collect()
    } else {
        (0..j).rev().collect()
    };
    let (mut bp, mut units, mut literal, mut solid) = (0, 0, Vec::new(), true);
    for i in past {
        let (seq, fixed, n) = known_part(&cb.segments[i])?;
        bp += seq.len();
        units += if cb.counted_mask.get(i) == Some(&true) {
            n
        } else {
            0
        };
        solid &= fixed;
        if solid && from_seg0 {
            literal.extend(seq);
        } else if solid {
            literal.splice(0..0, seq);
        }
    }
    Some((bp, literal, solid, units))
}

/// The [`OpenEnd`] of a tail of `counts` on class `cb`: `None` when its open segment is no
/// one-unit variable repeat, or no counted unit follows it. `full`: the tail and its qualities
/// with the `k` far bases cut from it (as for `far_llrs`).
pub(super) fn open_end(
    (cb, counts): (&ClassBranch, &[u32]),
    (tail, qual, k): (&[u8], &[u8], usize),
    (left, purity): (bool, f64),
    env: &ClassifyEnv<'_>,
) -> Option<OpenEnd> {
    let (flip, p) = (env.locus.orientation_flip, &env.p);
    let from_seg0 = left != flip;
    let (_, open) = closed_segments(counts, from_seg0, p.segment_min_run);
    let j = open.filter(|_| counts.len() == cb.segments.len() && qual.len() == tail.len())?;
    let CompiledSegment::Repeat {
        units,
        length_prior,
        ..
    } = &cb.segments[j]
    else {
        return None;
    };
    let ([unit], false) = (
        units.as_slice(),
        matches!(length_prior, SegmentLengthPrior::Fixed(_)),
    ) else {
        return None;
    };
    let (rest, literal, solid, counted) = past_open(cb, j, from_seg0)?;
    if counted == 0 || !cb.counted_mask.get(j).copied().unwrap_or(false) {
        return None;
    }
    let mut next = if flip {
        revcomp_bytes(&literal)
    } else {
        literal
    };
    let (lf, rf) = env.ref_ctx.flanks(env.locus);
    if solid && left {
        next.extend_from_slice(rf);
    } else if solid {
        next.splice(0..0, lf.iter().copied());
    }
    let k_max = p.partial_far_flank_max_bp.min(tail.len()).min(next.len());
    let end = (next.as_slice(), !left, k_max);
    let llrs = far_end_llrs((tail, qual), end, (unit.seq.len(), purity), p);
    Some(OpenEnd {
        rest_bp: u32::try_from(rest).unwrap_or(u32::MAX),
        llrs: shift_far_llrs(llrs, k),
    })
}
