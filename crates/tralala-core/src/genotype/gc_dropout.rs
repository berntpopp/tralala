//! GC dropout of in-repeat reads (WS-3T, the `"gc_dropout"` JSON section).
//!
//! `gc_ratio` compares flank windows whose `GC` matches the motif's with flank windows of the
//! flank's own `GC`. A pure `CGG`/`GGGGCC` repeat has no such flank window, so the ratio is
//! the bin prior (~1) and the model expects every in-repeat (`IRR`) pair a long allele would
//! give, although `PCR`/capture can keep only a few percent of them. Then the absence of `IRR`s
//! shrinks a long allele to the flanking-read limit with a tight CI.
//!
//! When the motif `GC` lies outside the deciles the flank windows fitted, the in-repeat efficiency `g` becomes a nuisance: each
//! genotype tuple scales its anchored-`IRR` and paired-`IRR` rates by the profile estimate
//! `s = clamp(n_irr / E_irr, s_min, 1)` (Poisson `MLE` of the scale, one-sided: dropout only
//! loses reads). The count of `IRR`s then no longer sizes the allele; their shape (anchored
//! placements, pure pairs per anchored pair) still does.

use serde::{Deserialize, Serialize};

use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::ClassifiedFragments;
use crate::num::{u64_to_f64, usize_to_f64};

/// The `"gc_dropout"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct GcDropoutParams {
    /// Profile the in-repeat efficiency when the motif `GC` bin is not fitted (`true`).
    pub enabled: bool,
    /// Flank windows (100 bp) the motif's `GC` decile needs to count as fitted itself (`2`).
    pub min_bin_windows: usize,
    /// `GC` deciles the motif may lie past the flank windows' deciles and still count as
    /// fitted (`1`: interpolation, or one decile out, is trusted; `CGG` in `GC`-0.7 flanks is not).
    pub max_extrapolation_bins: usize,
    /// Lowest in-repeat efficiency relative to the flank the profile may fit (`0.01`;
    /// `PCR` dropout of pure `CGG` reaches a few percent).
    pub min_efficiency: f64,
    /// Fewest allocated pure in-repeat pairs that show the sample keeps pure-repeat templates
    /// (`5`); with fewer, a supra-read allele at an unfitted motif `GC` is a lower bound.
    pub min_pure_pairs: u64,
    /// Least ratio of pure pairs to those the anchored `IRR`s predict at the called alleles
    /// (`0.5`): below it pure-repeat templates dropped out more than anchored ones, so the
    /// called size is a lower bound.
    pub min_pure_ratio: f64,
    /// `GQ` cap on a call with a lower-bound allele (`5`).
    pub lower_bound_max_gq: u32,
}

impl Default for GcDropoutParams {
    fn default() -> Self {
        Self {
            enabled: true,
            min_bin_windows: 2,
            max_extrapolation_bins: 1,
            min_efficiency: 0.01,
            min_pure_pairs: 5,
            min_pure_ratio: 0.5,
            lower_bound_max_gq: 5,
        }
    }
}

impl GcDropoutParams {
    /// Validation rules: an efficiency floor in `(0, 1]`, a non-negative ratio.
    pub(super) fn rules(&self) -> [(&'static str, bool); 2] {
        [
            (
                "gc_dropout.min_efficiency in (0, 1]",
                self.min_efficiency > 0.0 && self.min_efficiency <= 1.0,
            ),
            ("gc_dropout.min_pure_ratio >= 0", self.min_pure_ratio >= 0.0),
        ]
    }
}

/// Per-locus in-repeat efficiency nuisance for the tuple score.
#[derive(Debug, Clone, Copy)]
pub(super) struct IrrDropout {
    /// Lowest scale `min_efficiency / gc_ratio` (`<= 1`).
    pub(super) s_min: f64,
    /// Index of the first anchored-`IRR` fragment in the local fragment order.
    pub(super) first_airr: usize,
    /// Observed anchored `IRR`s.
    pub(super) n_airr: f64,
    /// Allocated pure in-repeat pairs.
    pub(super) k_pure: u64,
    /// The tuple score profiles the efficiency ([`SampleProfile::gc_profile_irr`]).
    pub(super) active: bool,
}

impl IrrDropout {
    /// Profile scale of the in-repeat rates for a tuple expecting `expected` `IRR`s at the
    /// tables' `gc_ratio`: `1` when the tuple expects none.
    pub(super) fn scale(&self, expected: f64) -> f64 {
        if expected <= 1e-9 {
            return 1.0;
        }
        ((self.n_airr + u64_to_f64(self.k_pure)) / expected).clamp(self.s_min, 1.0)
    }

    /// Whether the called alleles' in-repeat evidence fails to show the sample keeps pure-repeat
    /// templates: too few pure pairs, or fewer than the anchored `IRR`s' scale predicts.
    /// `map`: `(anchored-IRR rate, pure-pair rate)` of each called allele at the tables' `gc_ratio`.
    pub(super) fn pure_pairs_missing(&self, map: &[(f64, f64)], p: &GcDropoutParams) -> bool {
        if self.k_pure < p.min_pure_pairs {
            return true;
        }
        let airr: f64 = map.iter().map(|m| m.0).sum();
        let pure: f64 = map.iter().map(|m| m.1).sum();
        let s_a = if airr > 1e-9 {
            (self.n_airr / airr).clamp(self.s_min, 1.0)
        } else {
            1.0
        };
        u64_to_f64(self.k_pure) < p.min_pure_ratio * s_a * pure
    }
}

/// The nuisance of a locus whose motif `GC` bin was not fitted, else `None` (paired-end only:
/// single-end reads have no anchored-`IRR` term).
pub(super) fn irr_dropout(
    frags: &ClassifiedFragments,
    pirr_counts: &[u64],
    profile: &SampleProfile,
) -> Option<IrrDropout> {
    let p = &profile.short_model.gc_dropout;
    if !(p.enabled && profile.gc_extrapolated && profile.is_paired_end) {
        return None;
    }
    let n_airr = frags.anchored_irrs.len();
    Some(IrrDropout {
        s_min: (p.min_efficiency / profile.gc_ratio.max(1e-6)).min(1.0),
        first_airr: frags.local_count() - n_airr,
        n_airr: usize_to_f64(n_airr),
        k_pure: pirr_counts.iter().sum(),
        active: profile.gc_profile_irr,
    })
}

#[cfg(test)]
mod tests {
    use super::{GcDropoutParams, IrrDropout};

    const fn dropout(n_airr: f64, k_pure: u64) -> IrrDropout {
        IrrDropout {
            s_min: 0.05,
            first_airr: 0,
            n_airr,
            k_pure,
            active: true,
        }
    }

    #[test]
    fn scale_is_one_sided_and_floored() {
        let d = dropout(8.0, 2);
        assert!((d.scale(0.0) - 1.0).abs() < 1e-12, "no IRR expected");
        assert!(
            (d.scale(5.0) - 1.0).abs() < 1e-12,
            "more IRRs than expected never raise it"
        );
        assert!((d.scale(100.0) - 0.1).abs() < 1e-12, "dropout fits n / E");
        assert!((d.scale(1e6) - 0.05).abs() < 1e-12, "floored at s_min");
    }

    #[test]
    fn pure_pairs_show_or_miss_kept_pure_repeat_templates() {
        let p = GcDropoutParams::default();
        // Deep, no dropout: 66 pure pairs where 134 anchored ones predict ~72.
        assert!(!dropout(134.0, 66).pure_pairs_missing(&[(0.0, 0.0), (140.0, 75.0)], &p));
        // Capture GC dropout: 7 pure pairs where 90 anchored ones predict ~31.
        assert!(dropout(90.0, 7).pure_pairs_missing(&[(0.0, 0.0), (209.0, 100.0)], &p));
        // Too few pure pairs to show anything, even when few are expected.
        assert!(dropout(108.0, 2).pure_pairs_missing(&[(0.0, 0.0), (66.0, 1.8)], &p));
    }
}
