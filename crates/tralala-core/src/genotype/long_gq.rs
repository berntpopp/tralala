//! Honest long-read `GQ` caps (`"long_gq"` JSON section, WS-LR-8): a call the reads cannot
//! pin to the unit stays under the `PASS` floor, whatever the size `CI` says.

use serde::{Deserialize, Serialize};

use crate::catalog::LocusSpec;
use crate::genotype::long_phase::SpanningLongObs;
use crate::genotype::types::CalledAllele;
use crate::num::{f64_to_u32_clamped, u32_to_f64, usize_to_f64};

/// `STR_FLAGS` value of a hom call capped for one-sided +-1-unit reads.
pub(crate) const HOM_LEAN_FLAG: &str = "LongGqHomLean";
/// `STR_FLAGS` value of a call capped for an imprecise somatic median.
pub(crate) const SOMATIC_SE_FLAG: &str = "LongGqSomaticSe";
/// `STR_FLAGS` value of a call capped for an impure mixed-motif allele.
pub(crate) const MIXED_MOTIF_FLAG: &str = "LongGqMixedMotif";

/// The `"long_gq"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct LongGqParams {
    /// `GQ` of an ambiguous call (`9`, under the long-read `PASS` floor of 10).
    pub ambiguous_gq: u32,
    /// A homozygous call whose spanning reads one unit off it are this much more on one side
    /// than the other, as a share of the reads (`0.2`), is a 1-unit het as much as a hom:
    /// symmetric noise cancels, real HG002 stutter is ~2 % +1, the missed hets 33-37 %.
    pub hom_one_sided_share: f64,
    /// A somatic allele (`SOM_SD`) whose median has a standard error of at least this many
    /// units (`0.3`, where the chance of the exact unit falls under 0.9) is ambiguous.
    pub somatic_max_median_se: f64,
    /// An allele mixing motif lengths with at least this many units the grammar does not
    /// explain (`(1 - AP) * REPCN`, `1.0`) is ambiguous by half a unit: the decomposition can
    /// trade a long unit for a short one (DM2 `CAGC` without a `CAGC` motif, +2 bp).
    /// `0` (default) turns the cap off: on the sim's long sets it capped 21 exact DM2 calls for
    /// 3 wrong ones, because `AP` counts the locus' own `CA`/`CAGA` units as unexplained.
    pub mixed_period_impure_units: f64,
    /// `GQ` of an allele counts its size within `max(1, floor(frac * REPCN))` units of the
    /// call (`0.05`, #83): the 95% CI width enters [`size_gq`] in units of that tolerance. At
    /// 1000 units no read pins the exact unit, the size to 5 % is what `GQ` can say; under 40
    /// units the tolerance is 1, the exact-unit `GQ` (like `gq_size_tolerance_frac`, short).
    pub size_tolerance_frac: f64,
    /// `GQ` is at most the phred chance that the reads' other het/hom reading is the right one,
    /// from the decision's margin times this scale (`1.0`, #44): a call at its threshold gets 3,
    /// 2 nats from it 9, 3.5 nats from it 15 (the most [`size_gq`] gives, so a clear call keeps
    /// its `GQ`). Lower is stricter; `0` turns the cap off (`GQ` then says nothing of zygosity).
    pub margin_phred_scale: f64,
}

impl LongGqParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        ambiguous_gq: 9,
        hom_one_sided_share: 0.2,
        somatic_max_median_se: 0.3,
        mixed_period_impure_units: 0.0,
        size_tolerance_frac: 0.05,
        margin_phred_scale: 1.0,
    };

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(&self) -> [(&'static str, bool); 5] {
        [
            (
                "long_gq.hom_one_sided_share in [0, 1]",
                (0.0..=1.0).contains(&self.hom_one_sided_share),
            ),
            (
                "long_gq.somatic_max_median_se > 0",
                self.somatic_max_median_se > 0.0,
            ),
            (
                "long_gq.mixed_period_impure_units >= 0",
                self.mixed_period_impure_units >= 0.0,
            ),
            (
                "long_gq.size_tolerance_frac in [0, 1]",
                (0.0..=1.0).contains(&self.size_tolerance_frac),
            ),
            (
                "long_gq.margin_phred_scale >= 0",
                self.margin_phred_scale >= 0.0,
            ),
        ]
    }

    /// The `STR_FLAGS` of the caps `alleles` (sorted) trip, given the spanning reads' unit
    /// counts and the locus motif lengths (aligned to `motif_counts`); empty when none does.
    #[must_use]
    pub(crate) fn flags(
        &self,
        alleles: &[CalledAllele],
        span_units: &[u32],
        motif_lens: &[usize],
    ) -> Vec<&'static str> {
        let somatic = alleles.iter().any(|a| self.somatic_imprecise(a));
        let mixed = alleles
            .iter()
            .any(|a| self.mixed_period_impure(a, motif_lens));
        [
            (self.one_sided_hom(alleles, span_units), HOM_LEAN_FLAG),
            (somatic, SOMATIC_SE_FLAG),
            (mixed, MIXED_MOTIF_FLAG),
        ]
        .into_iter()
        .filter_map(|(fired, flag)| fired.then_some(flag))
        .collect()
    }

    /// The `GQ` cap and [`Self::flags`] of a call on these spanning reads at `locus`.
    #[must_use]
    pub(crate) fn call_cap(
        &self,
        locus: &LocusSpec,
        spanning: &[SpanningLongObs],
        alleles: &[CalledAllele],
    ) -> (u32, Vec<&'static str>) {
        let span_units: Vec<u32> = spanning.iter().map(|o| o.decomp.repcn).collect();
        let motif_lens: Vec<usize> = locus.motifs_ref_oriented.iter().map(Vec::len).collect();
        let flags = self.flags(alleles, &span_units, &motif_lens);
        let cap = if flags.is_empty() {
            u32::MAX
        } else {
            self.ambiguous_gq
        };
        (cap, flags)
    }

    /// [`size_gq`] of `alleles`, each 95% CI width counted in its size tolerance
    /// ([`Self::size_tolerance_frac`]). Only a spanned, non-somatic allele has a size to be
    /// within a tolerance of: a censored-read size is a bound, a somatic one a spread's median
    /// (sim it4P149m: such calls at `GQ` 9 were 48 % within tolerance); they keep one unit.
    #[must_use]
    pub(crate) fn tolerant_size_gq(&self, alleles: &[CalledAllele]) -> u32 {
        size_gq(alleles.iter().map(|a| {
            let sized = super::single::spanned(a) && !a.somatic_sd.is_some_and(|sd| sd > 0.0);
            let frac = if sized { self.size_tolerance_frac } else { 0.0 };
            let tol = f64_to_u32_clamped((frac * u32_to_f64(a.repcn)).floor());
            a.ci_hi.saturating_sub(a.ci_lo).div_euclid(tol.max(1))
        }))
    }

    fn one_sided_hom(&self, alleles: &[CalledAllele], span_units: &[u32]) -> bool {
        let Some(c) = alleles.first().map(|a| a.repcn) else {
            return false;
        };
        if alleles.len() < 2 || alleles.iter().any(|a| a.repcn != c) || span_units.is_empty() {
            return false;
        }
        let count = |u: Option<u32>| span_units.iter().filter(|&&x| Some(x) == u).count();
        let (lo, hi) = (count(c.checked_sub(1)), count(c.checked_add(1)));
        usize_to_f64(lo.abs_diff(hi)) >= self.hom_one_sided_share * usize_to_f64(span_units.len())
    }

    fn somatic_imprecise(&self, a: &CalledAllele) -> bool {
        let (Some(sd), Some(s)) = (a.somatic_sd, a.spread) else {
            return false;
        };
        // Standard error of a median: sqrt(pi / 2) * sd / sqrt(n).
        let se = 1.2533 * sd / u32_to_f64(s.support.max(1)).sqrt();
        se >= self.somatic_max_median_se
    }

    fn mixed_period_impure(&self, a: &CalledAllele, motif_lens: &[usize]) -> bool {
        let mut lens = a
            .motif_counts
            .iter()
            .zip(motif_lens)
            .filter(|&(&n, _)| n > 0)
            .map(|(_, &l)| l);
        let mixed = lens.next().is_some_and(|l0| lens.any(|l| l != l0));
        let impure = a.purity.map_or(0.0, |p| (1.0 - p) * u32_to_f64(a.repcn));
        self.mixed_period_impure_units > 0.0 && mixed && impure >= self.mixed_period_impure_units
    }
}

impl Default for LongGqParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// Genotype quality from size uncertainty: phred of the wrong-genotype share for the widest
/// allele 95% CI, fit on iter-003 ONT wgs (n=500; sim HiFi is biased, ONT matches real):
/// width 0 → .03, 1–5 → ~.07, 6 → .53, ≥7 → ~.85 (arm L6). Caps the BIC phasing margin.
fn size_gq(ci_widths: impl IntoIterator<Item = u32>) -> u32 {
    match ci_widths.into_iter().max().unwrap_or(0) {
        0 => 15,
        1..=5 => 11,
        6 => 3,
        _ => 1,
    }
}

#[cfg(test)]
#[path = "long_gq_tests.rs"]
mod tests;
