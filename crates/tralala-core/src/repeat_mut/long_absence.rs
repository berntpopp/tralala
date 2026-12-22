//! When spanning long reads without a call show that no allele carries a mutation.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::num::{exact_binomial_tail_ln, usize_to_f64};
use crate::repeat_mut::VntrMutFilter;
use crate::repeat_mut::edit_norm::SpanMutMatch;
use crate::repeat_mut::hap_split::HapSplit;
use crate::repeat_mut::hp_slip::{SlipNull, bucket_is_hp_slip};
use crate::repeat_mut::long_call::LongMutEvalEnv;
use crate::repeat_mut::long_window::WindowSupport;

/// Share of a carrier haplotype's cleanly read units that show its mutation, once the reads are
/// split by haplotype: the rest of `1.0` allows for reads on the wrong side.
pub(super) const HAP_CARRIER_SHARE: f64 = 0.88;

/// The `"mut_long"` JSON section: haplotypes and negatives of the long-read `<VNTRMUT>` call.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct LongMutParams {
    /// Largest chance that a het carrier shows as few mutant reads as were seen, for a
    /// `not_detected`; above it the call is Inconclusive `LowDepth`, or `HpNoise` when reads do
    /// show a catalogued homopolymer edit (`0.01`: error-free reads need 8 at ploidy 2).
    pub max_carrier_miss: f64,
    /// Fewest spanning reads per haplotype to test the haplotypes of equal-length alleles apart
    /// (`2`).
    pub hap_min_reads: usize,
    /// Share of the spanning reads that must carry an `HP` tag before the tags split the reads
    /// or show a dropout (`0.5`).
    pub hap_min_tagged_frac: f64,
    /// Fewest tagged spanning reads that can show a haplotype missing (`8`, #108).
    pub dropout_min_tagged: usize,
    /// Below this share of the tagged spanning reads a haplotype counts as missing: Inconclusive
    /// `AlleleDropout` (`0.10`: under 1.2 % of balanced samples of 8 or more tagged reads; #108).
    pub dropout_max_minor_frac: f64,
}

impl LongMutParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        max_carrier_miss: 0.01,
        hap_min_reads: 2,
        hap_min_tagged_frac: 0.5,
        dropout_min_tagged: 8,
        dropout_max_minor_frac: 0.10,
    };

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(self) -> [(&'static str, bool); 5] {
        [
            (
                "mut_long.max_carrier_miss in (0, 0.5]",
                self.max_carrier_miss > 0.0 && self.max_carrier_miss <= 0.5,
            ),
            ("mut_long.hap_min_reads >= 2", self.hap_min_reads >= 2),
            (
                "mut_long.hap_min_tagged_frac in [0, 1]",
                (0.0..=1.0).contains(&self.hap_min_tagged_frac),
            ),
            (
                "mut_long.dropout_min_tagged >= 1",
                self.dropout_min_tagged >= 1,
            ),
            (
                "mut_long.dropout_max_minor_frac in [0, 0.5]",
                (0.0..=0.5).contains(&self.dropout_max_minor_frac),
            ),
        ]
    }
}

impl Default for LongMutParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// The evidence behind a sample without a call.
pub(super) struct Absence<'a> {
    pub(super) env: &'a LongMutEvalEnv<'a>,
    pub(super) split: &'a HapSplit,
    pub(super) nulls: &'a BTreeMap<&'a str, SlipNull>,
    /// Share of the unit spans read cleanly enough to match a mutated unit, unclamped.
    pub(super) clean_share: f64,
}

impl Absence<'_> {
    /// Why the reads do not rule out a het carrier, or `None` when they do: for a mutation no
    /// read shows, and for each catalogued one that some reads show.
    pub(super) fn not_ruled_out<'w>(
        &self,
        seen: impl Iterator<Item = (&'w SpanMutMatch, &'w WindowSupport)>,
    ) -> Option<VntrMutFilter> {
        if !self.rejects_carrier((0, 0, 0), 0.0) {
            return Some(VntrMutFilter::LowDepth);
        }
        let mut why = None;
        for (m, w) in seen.filter(|(m, _)| m.is_pathogenic && m.catalog_id.is_some()) {
            // Only a slip rate measured in this sample is sure to add to a carrier's reads.
            let id = m.catalog_id.as_deref().unwrap_or_default();
            let noise = self.nulls.get(id).map_or(0.0, |s| s.lower);
            if self.rejects_carrier((w.k_tot, w.k_h0, w.k_h1), noise) {
                continue;
            }
            if bucket_is_hp_slip(self.env, self.nulls, m) {
                return Some(VntrMutFilter::HpNoise);
            }
            why = Some(VntrMutFilter::LowDepth);
        }
        why
    }

    /// Whether `(all, haplotype 0, haplotype 1)` mutant reads are too few for a het carrier, on
    /// either haplotype where the reads are split.
    fn rejects_carrier(&self, (k, k0, k1): (u32, u32, u32), noise: f64) -> bool {
        let max_ln = self.env.mut_long.max_carrier_miss.ln();
        let rejects = |k: u32, n: usize, carrier: f64| {
            let p = carrier + noise * (1.0 - carrier);
            let n = n as u64;
            // At most `k` mutant reads are at least `n - k` others.
            exact_binomial_tail_ln(n.saturating_sub(u64::from(k)), n, 1.0 - p)
                .is_some_and(|ln| ln <= max_ln)
        };
        if self.split.is_split() {
            let carrier = HAP_CARRIER_SHARE * self.clean_share;
            return rejects(k0, self.split.n_h0, carrier) && rejects(k1, self.split.n_h1, carrier);
        }
        let carrier = self.clean_share / usize_to_f64(self.env.ploidy.max(1));
        rejects(k, self.env.spanning.len(), carrier)
    }
}

#[cfg(test)]
#[path = "long_absence_tests.rs"]
mod tests;
