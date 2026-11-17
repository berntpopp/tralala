//! Honest long-read `GQ` caps (`"long_gq"` JSON section, WS-LR-8): a call the reads cannot
//! pin to the unit stays under the `PASS` floor, whatever the size `CI` says.

use serde::{Deserialize, Serialize};

use crate::catalog::LocusSpec;
use crate::genotype::long_phase::SpanningLongObs;
use crate::genotype::types::CalledAllele;
use crate::num::{u32_to_f64, usize_to_f64};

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
    pub mixed_period_impure_units: f64,
}

impl LongGqParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        ambiguous_gq: 9,
        hom_one_sided_share: 0.2,
        somatic_max_median_se: 0.3,
        mixed_period_impure_units: 1.0,
    };

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(&self) -> [(&'static str, bool); 3] {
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
                "long_gq.mixed_period_impure_units > 0",
                self.mixed_period_impure_units > 0.0,
            ),
        ]
    }

    /// The `GQ` cap of `alleles` (sorted), given the spanning reads' unit counts and the
    /// locus motif lengths (aligned to `motif_counts`); `u32::MAX` when nothing is ambiguous.
    #[must_use]
    pub(crate) fn cap(
        &self,
        alleles: &[CalledAllele],
        span_units: &[u32],
        motif_lens: &[usize],
    ) -> u32 {
        let ambiguous = self.one_sided_hom(alleles, span_units)
            || alleles
                .iter()
                .any(|a| self.somatic_imprecise(a) || self.mixed_period_impure(a, motif_lens));
        if ambiguous {
            self.ambiguous_gq
        } else {
            u32::MAX
        }
    }

    /// [`Self::cap`] of a call on these spanning reads at `locus`.
    #[must_use]
    pub(crate) fn call_cap(
        &self,
        locus: &LocusSpec,
        spanning: &[SpanningLongObs],
        alleles: &[CalledAllele],
    ) -> u32 {
        let span_units: Vec<u32> = spanning.iter().map(|o| o.decomp.repcn).collect();
        let motif_lens: Vec<usize> = locus.motifs_ref_oriented.iter().map(Vec::len).collect();
        self.cap(alleles, &span_units, &motif_lens)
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
        mixed && impure >= self.mixed_period_impure_units
    }
}

impl Default for LongGqParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

#[cfg(test)]
#[path = "long_gq_tests.rs"]
mod tests;
