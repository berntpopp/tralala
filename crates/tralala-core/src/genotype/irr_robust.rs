//! Robust anchored-`IRR` placement (`"irr_robust"` JSON section, WS-6F): no single in-repeat
//! mate decides between adjacent alleles.

use crate::genotype::short_rates::{STUTTER_HALF_WIDTH, STUTTER_WINDOW};
use serde::{Deserialize, Serialize};

/// The `"irr_robust"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct IrrRobustParams {
    /// Outlier share of an in-repeat mate's template one unit off its allele, half each way
    /// (`0.05`): an end error reading a flank base as repeat (C9orf72 25 units + `G` at Q11)
    /// then moves adjacent alleles at most ~`2 / share`x.
    pub unit_outlier_share: f64,
    /// Purity width over which unit-phased placement blends into phase-blind, centred on
    /// `irr_phase_min_purity` (`0.10`).
    pub phase_purity_width: f64,
    /// Weigh both ends of a mate on a one-tract branch (all counted repeat of one unit length),
    /// whatever segment its catalog puts at a junction (`true`, WS-7F): a pure `GAA` mate reads
    /// FRDA's `(GAA)n(GAAGGA)n` up to the right flank when the `GAAGGA` segment is empty.
    pub one_tract_ends: bool,
    /// An in-repeat mate aligned in the locus window clear of the tract whose alignment there
    /// costs fewer edits than this share of its repeat impurity (`1.0`; `0` disables) is that
    /// flank stretch's read, not an `IRR` of the locus: `HG002` `chr19` `ATCC` 44,48 called 44,188
    /// on 15 mates of a `CATC` satellite 0.5-0.9 kb away. A pure mate rescued beside its anchor
    /// fits the repeat better and stays.
    pub flank_mate_err_ratio: f64,
    /// A branch its label does not match places a unit-k-mer in-repeat mate only when its unit
    /// 12-mers cover the mate within this of the mate's best coverage over the active branches
    /// (`0.03`): `RCPS_EIF4A3` `C` mates are ~0.9 covered by the `B`/`A` reference branch.
    pub kmer_cover_tolerance: f64,
}

impl IrrRobustParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        unit_outlier_share: 0.05,
        phase_purity_width: 0.10,
        one_tract_ends: true,
        flank_mate_err_ratio: 1.0,
        kmer_cover_tolerance: 0.03,
    };

    /// Weight of the phased placement at `purity`, around `center` (`irr_phase_min_purity`).
    #[must_use]
    pub(crate) fn phased_weight(&self, purity: f64, center: f64) -> f64 {
        let w = self.phase_purity_width;
        if w <= 0.0 {
            return if purity < center { 0.0 } else { 1.0 };
        }
        ((purity - center) / w + 0.5).clamp(0.0, 1.0)
    }

    /// `stutter` (the [`STUTTER_WINDOW`] weights) mixed with the unit outlier share: an
    /// `IRR`-only minimum slip rate on the same channel as +-1 stutter. A side the stutter model
    /// zeroes (below `min_counted_units`) gets none; the total is kept.
    #[must_use]
    pub(crate) fn mix(&self, stutter: [f64; STUTTER_WINDOW]) -> [f64; STUTTER_WINDOW] {
        let e = self.unit_outlier_share.clamp(0.0, 1.0);
        let mut out = stutter.map(|v| v * (1.0 - e));
        for i in [STUTTER_HALF_WIDTH - 1, STUTTER_HALF_WIDTH + 1] {
            if stutter[i] > 0.0 {
                out[i] += 0.5 * e;
            }
        }
        let (total, sum) = (stutter.iter().sum::<f64>(), out.iter().sum::<f64>());
        if sum > 0.0 {
            out = out.map(|v| v * total / sum);
        }
        out
    }

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(&self) -> [(&'static str, bool); 4] {
        let frac = |x: f64| (0.0..=1.0).contains(&x);
        [
            (
                "irr_robust.unit_outlier_share in [0, 1]",
                frac(self.unit_outlier_share),
            ),
            (
                "irr_robust.phase_purity_width in [0, 1]",
                frac(self.phase_purity_width),
            ),
            (
                "irr_robust.flank_mate_err_ratio >= 0",
                self.flank_mate_err_ratio >= 0.0,
            ),
            (
                "irr_robust.kmer_cover_tolerance in [0, 1]",
                frac(self.kmer_cover_tolerance),
            ),
        ]
    }
}

impl Default for IrrRobustParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

#[cfg(test)]
mod tests {
    use super::IrrRobustParams;

    #[test]
    fn mix_skips_a_zeroed_contraction_and_keeps_the_total() {
        let p = IrrRobustParams::DEFAULT;
        let out = p.mix([0.0, 0.0, 0.0, 0.9, 0.1, 0.0, 0.0]);
        assert!(out[2].abs() < 1e-15, "{out:?}");
        assert!((out.iter().sum::<f64>() - 1.0).abs() < 1e-12, "{out:?}");
        assert!(out[4] > 0.1, "{out:?}");
        let both = p.mix([0.0, 0.0, 0.1, 0.8, 0.1, 0.0, 0.0]);
        assert!((both[2] - (0.1 * 0.95 + 0.025)).abs() < 1e-12, "{both:?}");
        assert!((both.iter().sum::<f64>() - 1.0).abs() < 1e-12, "{both:?}");
    }

    #[test]
    fn phased_weight_ramps_across_the_width() {
        let (p, c) = (IrrRobustParams::DEFAULT, 0.8);
        let w = p.phase_purity_width;
        for (purity, want) in [(c - w / 2.0, 0.0), (c, 0.5), (c + w / 2.0, 1.0)] {
            let got = p.phased_weight(purity, c);
            assert!((got - want).abs() < 1e-12, "{purity}: {got}");
        }
    }
}
