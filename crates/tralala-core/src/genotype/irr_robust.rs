//! Robust anchored-`IRR` placement (`"irr_robust"` JSON section, WS-6F): no single in-repeat
//! mate decides between adjacent alleles.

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
}

impl IrrRobustParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        unit_outlier_share: 0.05,
        phase_purity_width: 0.10,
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

    /// `stutter` (7 weights, `-3..=3` units) mixed with the unit outlier share.
    #[must_use]
    pub(crate) fn mix(&self, mut stutter: [f64; 7]) -> [f64; 7] {
        let e = self.unit_outlier_share.clamp(0.0, 1.0);
        for v in &mut stutter {
            *v *= 1.0 - e;
        }
        stutter[2] += 0.5 * e;
        stutter[4] += 0.5 * e;
        stutter
    }

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(&self) -> [(&'static str, bool); 2] {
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
        ]
    }
}

impl Default for IrrRobustParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}
