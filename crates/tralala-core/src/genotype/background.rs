//! Background read pairs far from a short-read locus, skipped before flank anchoring.

use crate::catalog::LocusSpec;
use crate::genotype::fragment_anchor::best_irr_motif_purity_with_kmers;
use crate::genotype::types::RawReadRecord;
use crate::genotype::unit_kmers::UnitKmers;

/// Margin in bp beyond a read's padded span (flank probes are <= 64 bp plus rescue windows).
const BACKGROUND_MARGIN_BP: i64 = 200;

/// Contig id of the first mapped read overlapping the locus, if any.
pub(crate) fn locus_contig(reads: &[RawReadRecord], locus: &LocusSpec) -> Option<i32> {
    let (start, end) = (
        i64::try_from(locus.start0).ok()?,
        i64::try_from(locus.end).ok()?,
    );
    reads
        .iter()
        .find(|r| !r.is_unmapped() && r.pos0 < end && r.end0 > start)
        .map(|r| r.ref_id)
}

/// Both mates mapped on the locus contig and, padded by their full length (any soft clip), at
/// least [`BACKGROUND_MARGIN_BP`] from the repeat on the same side: they hold no flank-adjacent
/// sequence, so only a pure-IRR pair could count, and the pair is skipped unless both reads are
/// repeat-pure. Anchoring such pairs was ~70 % of classification time on +-2 kb windows.
pub(crate) fn is_distant_background(
    (r1, r2): (&RawReadRecord, &RawReadRecord),
    locus: &LocusSpec,
    contig: Option<i32>,
    unit_kmers: Option<&UnitKmers>,
) -> bool {
    let (Some(contig), Ok(start), Ok(end)) = (
        contig,
        i64::try_from(locus.start0),
        i64::try_from(locus.end),
    ) else {
        return false;
    };
    // `Some(true)`: right of the locus, `Some(false)`: left, `None`: near, unmapped or elsewhere.
    let side = |r: &RawReadRecord| {
        let pad = i64::try_from(r.seq.len()).unwrap_or(i64::MAX >> 2) + BACKGROUND_MARGIN_BP;
        if r.is_unmapped() || r.ref_id != contig {
            None
        } else if r.end0 + pad < start {
            Some(false)
        } else if r.pos0 - pad > end {
            Some(true)
        } else {
            None
        }
    };
    let (Some(side1), Some(side2)) = (side(r1), side(r2)) else {
        return false;
    };
    if side1 != side2 {
        return false;
    }
    let min_pur = if unit_kmers.is_some() { 0.78 } else { 0.85 };
    let pure = |r: &RawReadRecord| {
        best_irr_motif_purity_with_kmers(&r.seq, locus, unit_kmers)
            .is_some_and(|(_, p)| p >= min_pur)
    };
    !(pure(r1) && pure(r2))
}
