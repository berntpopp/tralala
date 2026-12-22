//! Spanning-pair repeat bound: whole repeat units in the repeat-side read.

use crate::automaton::DecompScratch;
use crate::genotype::fragment::{
    ClassifyEnv, FlankingPartialFrag, SpanningPairFrag, left_side_anchor, right_side_anchor,
    try_flanking_partial,
};
use crate::genotype::fragment_anchor::ReadAnchorHit;
use crate::genotype::types::RawReadRecord;

/// Lower bound on the allele from a spanning pair's repeat-side read: whole repeat units in its
/// overhang, capped by the overhang. Flank-like bases at either end and read errors would pass
/// a raw-overhang bound (FMR1 `CG|CGG..` 2 bp, OPDM1 6 bp); units do not. Mixed unit lengths
/// (DM2 CAGG/CA) keep the raw overhang less a slack (6 bp default). An overhang in which no
/// partial decomposes bounds nothing: it is no repeat (`HG002` `chr14` `CCTT` 20,20: a junk read
/// end after a look-alike flank piece kept 120 bp and called 20,132).
/// Sets `sp.min_repeat_bp` to it, and `sp.far_tail` to the bounding tail with the peak of its
/// far-flank ratios past its end (index 0 is the tail itself); at mixed unit lengths only in a
/// fixed-end library, without a peak.
pub(super) fn spanning_repeat_bound(
    sp: &mut SpanningPairFrag,
    (r1, r2): (&RawReadRecord, &RawReadRecord),
    (h1, h2): (&ReadAnchorHit, &ReadAnchorHit),
    env: &ClassifyEnv<'_>,
    scratch: &mut DecompScratch,
) {
    let raw_bp = sp.min_repeat_bp;
    let motifs = &env.locus.motifs_ref_oriented;
    let unit = env.locus.primary_motif_len;
    let loose = raw_bp.saturating_sub(env.p.spanning_mixed_unit_slack_bp);
    if motifs.iter().any(|m| m.len() != unit as usize) {
        sp.min_repeat_bp = loose;
        // One end of a fixed-end library is every template's: a few flank bases past the slack
        // passed for the short allele in all of them. Weighed like a single read's tail; without a
        // peak the general model, which this locus may fall back to, keeps the unit bound.
        if env.fixed_ends {
            sp.far_tail = [(r1, h1), (r2, h2)]
                .into_iter()
                .filter_map(|(r, h)| try_flanking_partial(r, h, 0, env, scratch))
                .max_by_key(|p| p.overhang_bp)
                .map(|p| (p, f64::NEG_INFINITY));
        }
        return;
    }
    let bound = [(r1, h1), (r2, h2)]
        .into_iter()
        .filter_map(|(r, h)| try_flanking_partial(r, h, 0, env, scratch))
        .map(|p| {
            let bp = partial_bound_bp(&p, unit, env.p.spanning_far_trim_min_llr);
            let peak = p
                .far_llrs
                .iter()
                .skip(1)
                .copied()
                .fold(f64::NEG_INFINITY, f64::max);
            (bp, (p, peak))
        })
        .max_by_key(|b| b.0);
    (sp.min_repeat_bp, sp.far_tail) =
        bound.map_or((0, None), |(b, tail)| (raw_bp.min(b), Some(tail)));
}

/// Far bases of partial `p` that its far flank explains best, by more than `min_llr`.
pub(super) fn far_flank_bp(p: &FlankingPartialFrag, min_llr: f64) -> u32 {
    let better =
        |best: (usize, f64), (b, &x): (usize, &f64)| if x > best.1 { (b, x) } else { best };
    let (bp, _) = p.far_llrs.iter().enumerate().fold((0, min_llr), better);
    u32::try_from(bp).unwrap_or(u32::MAX)
}

/// A partial's whole units in bp, less the far bases its far flank explains best, by more than
/// `min_llr`: a near-motif flank piece in a clip (TCF4 `GGA` beside `(GCA)n`) decomposes as
/// mismatched units, while a sub-mismatch score is noise and keeps the bound on whole units.
pub(super) fn partial_bound_bp(p: &FlankingPartialFrag, unit: u32, min_llr: f64) -> u32 {
    p.min_units
        .saturating_mul(unit)
        .min(p.overhang_bp.saturating_sub(far_flank_bp(p, min_llr)))
}

#[cfg(test)]
#[path = "fragment_span_tests.rs"]
mod tests;

/// Outer reference span `u_R - u_L` of an FR pair on one contig (`<= 5000` bp), else `None`.
pub(super) fn outer_pair_ref_span(r1: &RawReadRecord, r2: &RawReadRecord) -> Option<i64> {
    if r1.is_unmapped() || r2.is_unmapped() || r1.ref_id != r2.ref_id {
        return None;
    }
    if r1.is_reverse() == r2.is_reverse() || r1.pos0 < 0 || r2.pos0 < 0 {
        return None;
    }
    let u_l = r1.pos0.min(r2.pos0);
    let u_r = r1.end0.max(r2.end0);
    (u_r > u_l && u_r - u_l <= 5_000).then_some(u_r - u_l)
}

/// A pair anchored in both flanks, neither mate enclosing the repeat.
pub(super) fn try_pair_spanning(
    pair: (&RawReadRecord, &RawReadRecord),
    anchors: (&ReadAnchorHit, &ReadAnchorHit),
    mapq: u8,
    env: &ClassifyEnv<'_>,
) -> Option<SpanningPairFrag> {
    let (r1, r2) = pair;
    let (h1, h2) = anchors;
    let span_12 = left_side_anchor(r1, h1, env).zip(right_side_anchor(r2, h2, env));
    let span_21 = left_side_anchor(r2, h2, env).zip(right_side_anchor(r1, h1, env));
    let ((u_l, ov_l), (u_r, ov_r)) = span_12.or(span_21)?;
    (u_r > u_l).then_some(SpanningPairFrag {
        obs_ref_span: u_r - u_l,
        min_repeat_bp: ov_l.max(ov_r),
        mapq,
        far_tail: None,
    })
}
