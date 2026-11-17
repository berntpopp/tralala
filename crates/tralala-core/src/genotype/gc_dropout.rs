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
    /// Fewest expected pure in-repeat pairs that can show whether the sample keeps pure-repeat
    /// templates (`5`); with fewer, spanning pairs must bound a supra-read allele instead.
    pub min_pure_pairs: u64,
    /// Least ratio of pure pairs to those the anchored `IRR`s predict at the called alleles
    /// (`0.5`): below it pure-repeat templates dropped out more than anchored ones, so the
    /// called size is a lower bound.
    pub min_pure_ratio: f64,
    /// Least ratio of a supra-read allele's spanning pairs per expected one to a called
    /// read-length allele's (`0.2`): below it templates holding the long repeat dropped out
    /// (`GC` dropout capture C9/FMR1 0.08-0.11; 1000x WGS 0.37; 30x WGS >= 1.4).
    pub min_span_ratio: f64,
    /// `GQ` cap on a call with a lower-bound allele (`5`).
    pub lower_bound_max_gq: u32,
    /// Step sd of the random-walk log fragment-`GC` bias per `GC` decile past the fitted range
    /// ([`crate::genotype::gc_bias`]; `0`, the default, turns the `WS-3Z` model off).
    /// ponytail: off by default: at `max_short_templates` 20000 the free bias absorbs model
    /// misfit unrelated to GC and pulls normal C9 alleles long (13/24 -> 0/184); `0.4` was tried.
    pub bias_sigma_per_decile: f64,
    /// Fragment `GC` below which no sample is fitted, whatever the flank windows (`0.2`).
    pub bias_fitted_gc_min: f64,
    /// Fragment `GC` above which no sample is fitted (`0.8`: genome-wide, fragments past it are
    /// too few to fit, real `HG002` ~4e3 of 1.4e8).
    pub bias_fitted_gc_max: f64,
    /// Flank bases on each side of the repeat whose `GC` a fragment over it carries (`300`).
    pub bias_flank_bp: usize,
    /// Newton steps to the bias curve's mode per genotype tuple (`8`).
    pub bias_newton_iters: usize,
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
            min_span_ratio: 0.2,
            lower_bound_max_gq: 5,
            bias_sigma_per_decile: 0.0,
            bias_fitted_gc_min: 0.2,
            bias_fitted_gc_max: 0.8,
            bias_flank_bp: 300,
            bias_newton_iters: 8,
        }
    }
}

impl GcDropoutParams {
    /// Validation rules: an efficiency floor in `(0, 1]`, non-negative ratios and bias sds, an
    /// ordered fitted range.
    pub(super) fn rules(&self) -> [(&'static str, bool); 5] {
        [
            (
                "gc_dropout.min_efficiency in (0, 1]",
                self.min_efficiency > 0.0 && self.min_efficiency <= 1.0,
            ),
            ("gc_dropout.min_pure_ratio >= 0", self.min_pure_ratio >= 0.0),
            ("gc_dropout.min_span_ratio >= 0", self.min_span_ratio >= 0.0),
            (
                "gc_dropout.bias_sigma_per_decile >= 0",
                self.bias_sigma_per_decile >= 0.0,
            ),
            (
                "gc_dropout.bias_fitted_gc_min < bias_fitted_gc_max",
                self.bias_fitted_gc_min < self.bias_fitted_gc_max,
            ),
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

    /// Whether the called alleles' pure in-repeat pairs show the sample keeps pure-repeat
    /// templates. `map`: `(anchored-IRR rate, pure-pair rate)` of each called allele at the
    /// tables' `gc_ratio`. The anchored `IRR`s' scale `s_a` predicts `s_a · pure` pure pairs;
    /// below `min_pure_pairs` of them the count cannot show either way.
    pub(super) fn pure_pair_test(&self, map: &[(f64, f64)], p: &GcDropoutParams) -> PureTest {
        let airr: f64 = map.iter().map(|m| m.0).sum();
        let pure: f64 = map.iter().map(|m| m.1).sum();
        let s_a = if airr > 1e-9 {
            (self.n_airr / airr).clamp(self.s_min, 1.0)
        } else {
            1.0
        };
        let expected = s_a * pure;
        if expected < u64_to_f64(p.min_pure_pairs) {
            PureTest::Underpowered
        } else if u64_to_f64(self.k_pure) < p.min_pure_ratio * expected {
            PureTest::Missing
        } else {
            PureTest::Shown
        }
    }
}

/// Outcome of [`IrrDropout::pure_pair_test`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum PureTest {
    /// As many pure pairs as the anchored `IRR`s predict: pure-repeat templates are kept.
    Shown,
    /// Fewer than `min_pure_ratio` of them: pure-repeat templates dropped out.
    Missing,
    /// Fewer than `min_pure_pairs` expected: the count shows nothing.
    Underpowered,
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
    use super::{GcDropoutParams, IrrDropout, PureTest};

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
    fn pure_pair_test_needs_power() {
        let p = GcDropoutParams::default();
        // Deep, no dropout: 66 pure pairs where 134 anchored ones predict ~72.
        let deep = dropout(134.0, 66).pure_pair_test(&[(0.0, 0.0), (140.0, 75.0)], &p);
        assert_eq!(deep, PureTest::Shown);
        // Capture GC dropout: 7 pure pairs where 90 anchored ones predict ~31.
        let cap = dropout(90.0, 7).pure_pair_test(&[(0.0, 0.0), (209.0, 100.0)], &p);
        assert_eq!(cap, PureTest::Missing);
        // Allele between read and insert length: ~2 pure pairs expected, 2 seen. No power.
        let mid = dropout(108.0, 2).pure_pair_test(&[(0.0, 0.0), (66.0, 1.8)], &p);
        assert_eq!(mid, PureTest::Underpowered);
        assert_eq!(
            dropout(5.0, 0).pure_pair_test(&[(0.0, 0.0)], &p),
            PureTest::Underpowered
        );
    }
}
