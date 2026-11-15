//! Read-calibrated bp geometry for catalog branches whose counted units differ in length.

use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::short_grid::ActiveBranch;
use crate::num::{f64_to_u32_clamped, u32_to_f64};

/// Minimum clean enclosing reads before the branch geometry is re-fit from reads.
const MIN_CALIB_READS: usize = 2;

/// Re-fits `unit_bp` and `bp_offset` from clean enclosing reads on branch `b_idx`.
///
/// The mean of a mixed unit alphabet (`TGAAA`, `TAAAA`, `TAA` → 4) is not the bp a unit
/// occupies in the sample, and every spanning pair's implied insert inherits the error. The
/// reads' own (repcn, bp) pairs give the slope (median bp per variable unit) and the intercept
/// (median residual), so `len_bp` matches the observed alleles. No-op on uniform-length
/// branches and below `MIN_CALIB_READS` reads.
pub(crate) fn calibrate_mixed_unit_branch(
    branch: &mut ActiveBranch,
    b_idx: usize,
    frags: &ClassifiedFragments,
) {
    let obs: Vec<(u32, u32)> = frags
        .enclosing
        .iter()
        .map(|e| &e.best_decomp)
        .filter(|d| d.branch_idx == b_idx && d.purity >= 0.80)
        .filter(|d| d.repcn > branch.min_counted_units)
        .map(|d| (d.repcn, d.allele_bp))
        .collect();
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

fn median(vals: &mut [f64]) -> f64 {
    vals.sort_by(f64::total_cmp);
    let mid = vals.len() >> 1;
    if vals.len() & 1 == 1 {
        vals[mid]
    } else {
        f64::midpoint(vals[mid - 1], vals[mid])
    }
}
