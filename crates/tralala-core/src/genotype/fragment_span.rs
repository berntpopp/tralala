//! Spanning-pair repeat bound: whole repeat units in the repeat-side read.

use crate::automaton::DecompScratch;
use crate::genotype::fragment::{ClassifyEnv, try_flanking_partial};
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
    let units = [(r1, h1), (r2, h2)]
        .into_iter()
        .filter_map(|(r, h)| try_flanking_partial(r, h, 0, env, scratch))
        .map(|p| p.min_units)
        .max();
    units.map_or(loose, |u| raw_bp.min(u.saturating_mul(unit)))
}
