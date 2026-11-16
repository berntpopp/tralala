//! Spanning-pair repeat bound: whole repeat units in the repeat-side read.

use crate::automaton::DecompScratch;
use crate::genotype::fragment::{ClassifyEnv, FlankingPartialFrag, try_flanking_partial};
use crate::genotype::fragment_anchor::ReadAnchorHit;
use crate::genotype::types::RawReadRecord;

/// Lower bound on the allele from a spanning pair's repeat-side read: whole repeat units in its
/// overhang, capped by the overhang. Flank-like bases at either end and read errors would pass
/// a raw-overhang bound (FMR1 `CG|CGG..` 2 bp, OPDM1 6 bp); units do not. Mixed unit lengths
/// (DM2 CAGG/CA) and undecomposable tails keep the raw overhang less a slack (6 bp default).
pub(super) fn spanning_repeat_bound(
    raw_bp: u32,
    (r1, r2): (&RawReadRecord, &RawReadRecord),
    (h1, h2): (&ReadAnchorHit, &ReadAnchorHit),
    env: &ClassifyEnv<'_>,
    scratch: &mut DecompScratch,
) -> u32 {
    let motifs = &env.locus.motifs_ref_oriented;
    let unit = env.locus.primary_motif_len;
    let loose = raw_bp.saturating_sub(env.p.spanning_mixed_unit_slack_bp);
    if motifs.iter().any(|m| m.len() != unit as usize) {
        return loose;
    }
    let bound = [(r1, h1), (r2, h2)]
        .into_iter()
        .filter_map(|(r, h)| try_flanking_partial(r, h, 0, env, scratch))
        .map(|p| partial_repeat_bp(&p, unit, env.p.spanning_far_trim_min_llr))
        .max();
    bound.map_or(loose, |b| raw_bp.min(b))
}

/// A partial's whole units in bp, less the far bases its far flank explains best, by more than
/// `min_llr`: a near-motif flank piece in a clip (TCF4 `GGA` beside `(GCA)n`) decomposes as
/// mismatched units, while a sub-mismatch score is noise and keeps the bound on whole units.
fn partial_repeat_bp(p: &FlankingPartialFrag, unit: u32, min_llr: f64) -> u32 {
    let (far_bp, _) =
        p.far_llrs.iter().enumerate().fold(
            (0, min_llr),
            |best, (b, &x)| {
                if x > best.1 { (b, x) } else { best }
            },
        );
    let far_bp = u32::try_from(far_bp).unwrap_or(u32::MAX);
    p.min_units
        .saturating_mul(unit)
        .min(p.overhang_bp.saturating_sub(far_bp))
}

#[cfg(test)]
#[path = "fragment_span_tests.rs"]
mod tests;
