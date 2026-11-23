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
    /// A spanning pair supports every called allele it fits within this likelihood factor of
    /// the best one (`1`: the best only). Off by default: 1.25 keeps DM2 150/168 bp at 30x
    /// (19 pairs split 16/3, read as depleted) but even 1.05 drops a true `LowerBound` (FXS 55
    /// called 54, deepedge).
    pub span_tie_ratio: f64,
    /// `GQ` cap on a call with a lower-bound allele (`5`).
    pub lower_bound_max_gq: u32,
    /// Scale pure in-repeat pairs by `tract_efficiency` (`true`, user decision ws-12b: helps GCN
    /// sizing under the real HG002/CHM fragment-GC curves, sim v5.3); `false` is the R120 model.
    pub tract_efficiency_enabled: bool,
    /// SIM-CALIBRATED. Kept share of a long allele's pure in-repeat pairs by the reference
    /// tract's `GC` (ramped in past the mean insert, `SampleProfile::pure_pair_positions`), on
    /// top of `gc_ratio`: piecewise-linear `[gc, efficiency]` knots, flat past either end
    /// (`[0.80, 1.0], [0.90, 0.72], [1.0, 0.70]`). A fragment inside a long `GC`-rich tract is
    /// all high-`GC`, unlike any 100 bp flank window `gc_ratio` fits. Fit to sim v5.2 in-tract
    /// fragment starts over flank at 750-1500 bp tracts: ~1.1 at `CAG` (`GC` 0.67), 0.6-0.8 at
    /// polyalanine `GCN` (0.88-0.97) and 0.6-0.9 at `GC` 1.0 (`C9` `GGGGCC`, `CSTB`, `FRAXE`,
    /// `FMR1`): flat above 0.90, as the sim is. Above `GC` 0.9 these values are ReSeq2's
    /// extrapolation, not real data: refit when real expanded `GC`-rich samples exist.
    pub tract_efficiency: [[f64; 2]; 3],
    /// Thin anchored in-repeat fragments by the measured sample curve at their own `GC`, the
    /// near flank's plus the repeat share of a mean anchored fragment (`true`, fmr1ld:
    /// `short_rates::anchored_irr_efficiency`). `WGS` loci with a sample estimate only; `false`
    /// rates them at `gc_ratio` alone, as before.
    pub anchored_tract_efficiency: bool,
    /// The sample's own estimate of the top `tract_efficiency` knot (ws-36).
    pub sample_tract: super::tract_survival::SampleTractParams,
    /// The sample's measured survival (set by `call`, not config): `WGS` loci use the knots
    /// rescaled to it ([`Self::for_assay`]); capture/amplicon loci keep the constant.
    #[serde(skip)]
    pub sample_survival: Option<f64>,
    /// The sample's fitted `(knee, ramp end)` below `sample_tract.high_gc` (set by `call`):
    /// [`Self::for_locus`] takes the top relative to the locus flank's survival on it.
    #[serde(skip)]
    pub sample_curve: Option<(f64, f64)>,
    /// `(from GC, ratio at GC 1.0)` of the sample top's slope at a `WGS` locus (set by
    /// [`Self::for_assay`] from `sample_tract.top_slope_gc` / `top_slope_ratio`).
    #[serde(skip)]
    pub top_slope: Option<(f64, f64)>,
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
            span_tie_ratio: 1.0,
            lower_bound_max_gq: 5,
            tract_efficiency_enabled: true,
            tract_efficiency: [[0.80, 1.0], [0.90, 0.72], [1.0, 0.70]],
            anchored_tract_efficiency: true,
            sample_tract: super::tract_survival::SampleTractParams::default(),
            sample_survival: None,
            sample_curve: None,
            top_slope: None,
        }
    }
}

impl GcDropoutParams {
    /// In-repeat efficiency of a tract of `gc` ([`Self::tract_efficiency`]).
    pub(super) fn tract_efficiency_at(&self, gc: f64) -> f64 {
        let tilt = self
            .top_slope
            .filter(|&(from, _)| gc > from && from < 1.0)
            .map_or(1.0, |(from, r)| {
                (((gc - from) / (1.0 - from)).min(1.0)).mul_add(r - 1.0, 1.0)
            });
        tilt * self.knot_efficiency_at(gc)
    }

    /// The knots' piecewise-linear efficiency at `gc`, flat past either end.
    fn knot_efficiency_at(&self, gc: f64) -> f64 {
        let k = &self.tract_efficiency;
        let i = k.iter().position(|x| gc < x[0]).unwrap_or(k.len());
        match (i.checked_sub(1).and_then(|j| k.get(j)), k.get(i)) {
            (Some(a), Some(b)) => a[1] + (b[1] - a[1]) * (gc - a[0]) / (b[0] - a[0]),
            (Some(a), None) => a[1],
            (None, Some(b)) => b[1],
            (None, None) => 1.0,
        }
    }

    /// Validation rules: an efficiency floor in `(0, 1]`, non-negative ratios, tract knots
    /// in strictly ascending `GC` with efficiencies in `(0, 4]`.
    pub(super) fn rules(&self) -> [(&'static str, bool); 5] {
        let k = &self.tract_efficiency;
        [
            (
                "gc_dropout.tract_efficiency: ascending gc, efficiency in (0, 4]",
                k.windows(2).all(|w| w[0][0] < w[1][0])
                    && k.iter().all(|x| x[1] > 0.0 && x[1] <= 4.0),
            ),
            (
                "gc_dropout.min_efficiency in (0, 1]",
                self.min_efficiency > 0.0 && self.min_efficiency <= 1.0,
            ),
            ("gc_dropout.min_pure_ratio >= 0", self.min_pure_ratio >= 0.0),
            ("gc_dropout.min_span_ratio >= 0", self.min_span_ratio >= 0.0),
            ("gc_dropout.span_tie_ratio >= 1", self.span_tie_ratio >= 1.0),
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

    /// Knots interpolate linearly and hold flat past either end; `CAG` (0.67) keeps 1.
    #[test]
    fn tract_efficiency_interpolates_its_knots() {
        let p = GcDropoutParams::default();
        for (gc, want) in [
            (0.33, 1.0),
            (0.67, 1.0),
            (0.8, 1.0),
            (0.85, 0.86),
            (0.93, 0.714),
            (1.0, 0.7),
        ] {
            let got = p.tract_efficiency_at(gc);
            assert!((got - want).abs() < 1e-9, "gc {gc}: {got} vs {want}");
        }
        assert!(p.rules().iter().all(|r| r.1));
        let bad = GcDropoutParams {
            tract_efficiency: [[0.9, 1.0], [0.8, 0.7], [1.0, 0.6]],
            ..p
        };
        assert!(!bad.rules()[0].1, "knots must ascend in GC");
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
