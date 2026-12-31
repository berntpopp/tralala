//! Read-calibrated bp geometry for catalog branches whose counted units differ in length.

use crate::catalog::LocusSpec;
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::params::ShortModelParams;
use crate::genotype::short_grid::ActiveBranch;
use crate::num::{f64_to_u32_clamped, u32_to_f64};

/// Minimum clean enclosing reads before the branch geometry is re-fit from reads.
const MIN_CALIB_READS: usize = 2;

/// Sets branch `b_idx`'s `bp_offset`: read-calibrated on mixed unit lengths, else the
/// reference's part unit on the reference branch (`b_idx == 0`, primary motif length) when it
/// has no fixed or uncounted bp and units within the knobs' range; other branches keep `0`.
pub(crate) fn calibrate_branch_offset(
    branch: &mut ActiveBranch,
    (b_idx, mixed): (usize, bool),
    (locus, frags, p): (&LocusSpec, &ClassifiedFragments, &ShortModelParams),
) {
    if mixed {
        // Too few reads to fit: the primary motif's bp, not the alphabet's mean (FAME1: 4 of 5).
        branch.unit_bp = locus.primary_motif_len.max(1);
        calibrate_mixed_unit_branch(branch, b_idx, frags);
    } else if b_idx == 0
        && branch.unit_bp == locus.primary_motif_len
        && (p.ref_offset_min_unit_bp..=p.ref_offset_max_unit_bp).contains(&branch.unit_bp)
        && branch.uncounted_bp == 0
        && branch.counted_fixed_bp == 0
    {
        branch.bp_offset = ref_part_unit_bp(locus.ref_len_bp(), branch.unit_bp);
    }
}

/// The reference's part unit in bp, folded to `(-unit/2, unit/2]`: a TRGT span of PRNP's
/// 27 bp R1 + 4 x 24 bp is 123 bp, which a pure `24 c` grid never reaches (+3).
fn ref_part_unit_bp(ref_len: u64, unit_bp: u32) -> i32 {
    let unit = i64::from(unit_bp.max(1));
    let rem = i64::try_from(ref_len).unwrap_or(0).rem_euclid(unit);
    let folded = if 2 * rem > unit { rem - unit } else { rem };
    i32::try_from(folded).unwrap_or(0)
}

/// Clean `(count, bp)` enclosing reads on branch `b_idx` that fit its mixed-unit geometry.
fn calib_reads<'a>(
    branch: &'a ActiveBranch,
    b_idx: usize,
    frags: &'a ClassifiedFragments,
) -> impl Iterator<Item = (u32, u32)> + 'a {
    frags
        .enclosing
        .iter()
        .map(|e| &e.best_decomp)
        .filter(move |d| d.branch_idx == b_idx && d.purity >= 0.80)
        .filter(|d| d.repcn > branch.min_counted_units)
        .map(|d| (d.repcn, d.allele_bp))
}

/// The mixed-unit branch's `len_bp` was fit to its reads (else it is the unit alphabet's mean,
/// FAME1 4 bp for 5 bp `TAAAA` units, and no read's bp can be held to it).
pub(crate) fn mixed_unit_calibrated(branch: &ActiveBranch, frags: &ClassifiedFragments) -> bool {
    branch.branch_idx.is_some_and(|b| {
        calib_reads(branch, b, frags)
            .nth(MIN_CALIB_READS - 1)
            .is_some()
    })
}

/// Re-fits `unit_bp` and `bp_offset` from clean enclosing reads on branch `b_idx`.
///
/// The mean of a mixed unit alphabet (`TGAAA`, `TAAAA`, `TAA` → 4) is not the bp a unit
/// occupies in the sample, and every spanning pair's implied insert inherits the error. The
/// reads' own (repcn, bp) pairs give the slope (median bp per variable unit) and the intercept
/// (median residual), so `len_bp` matches the observed alleles. No-op on uniform-length
/// branches and below `MIN_CALIB_READS` reads.
fn calibrate_mixed_unit_branch(
    branch: &mut ActiveBranch,
    b_idx: usize,
    frags: &ClassifiedFragments,
) {
    let obs: Vec<(u32, u32)> = calib_reads(branch, b_idx, frags).collect();
    if obs.len() < MIN_CALIB_READS {
        return;
    }
    let base = u32_to_f64(branch.uncounted_bp.saturating_add(branch.counted_fixed_bp));
    let mut per_unit: Vec<f64> = obs
        .iter()
        .map(|&(c, bp)| (u32_to_f64(bp) - base) / u32_to_f64(c - branch.min_counted_units))
        .collect();
    branch.unit_bp = f64_to_u32_clamped(median(&mut per_unit).round()).max(1);
    let mut resid: Vec<f64> = obs
        .iter()
        .map(|&(c, bp)| u32_to_f64(bp) - u32_to_f64(branch.len_bp(c).unwrap_or(bp)))
        .collect();
    #[expect(
        clippy::cast_possible_truncation,
        reason = "median residual of two read lengths fits i32"
    )]
    let offset = median(&mut resid).round() as i32;
    branch.bp_offset = offset;
}

/// `bp` lies within half a unit of the median span of the enclosing reads decomposed to
/// `repcn` units on `b_idx` (false without such reads: nothing then backs the forced count): a consensus forced to a count its
/// reads do not share is shorter or longer than them (RAI1: 92 bp reads rebuilt to 86 bp).
pub(crate) fn near_read_spans(
    frags: &ClassifiedFragments,
    (b_idx, repcn): (usize, u32),
    (bp, unit_bp): (u32, u32),
) -> bool {
    let mut spans: Vec<usize> = frags
        .enclosing
        .iter()
        .filter(|e| {
            e.branch_decomps
                .get(b_idx)
                .and_then(|x| *x)
                .is_some_and(|(c, _)| c == repcn)
        })
        .map(|e| e.repeat_seq.len())
        .collect();
    spans.sort_unstable();
    spans
        .get(spans.len() >> 1)
        .and_then(|&n| u32::try_from(n).ok())
        .is_some_and(|w| 2 * w.abs_diff(bp) <= unit_bp)
}

fn median(vals: &mut [f64]) -> f64 {
    vals.sort_by(f64::total_cmp);
    let mid = vals.len() >> 1;
    if vals.len() & 1 == 1 {
        vals[mid]
    } else {
        f64::midpoint(vals[mid - 1], vals[mid])
    }
}

#[cfg(test)]
#[path = "branch_calib_tests.rs"]
mod tests;
