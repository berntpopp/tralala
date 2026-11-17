//! Robust enclosing-read length (`"enclosing_robust"` JSON section, WS-7C): a per-read outlier
//! mixture, so one enclosing read cannot make or move an allele with enclosing-level certainty.

use serde::{Deserialize, Serialize};

/// The `"enclosing_robust"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct EnclosingRobustParams {
    /// Share of enclosing reads whose run length is off their allele beyond stutter (`0.01`):
    /// the broken-run rate of real HG002 short reads (0.9 %; CHM 3.5 %). The v4 tune sims fit
    /// `0.04`, which also drops ~3 right `PASS` per wrong one at one-read alleles.
    pub outlier_share: f64,
    /// Power `a` of the outlier offset law `|d|^-a / (2 zeta(a))`, `d != 0` units (`3.0`, the
    /// maximum-likelihood fit on 3138 v4 tune enclosing reads): most outliers are one unit off.
    pub outlier_power: f64,
}

impl EnclosingRobustParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        outlier_share: 0.01,
        outlier_power: 3.0,
    };

    /// `stutter` (the model's weight of reading `delta` units off the allele, times any
    /// per-read factor) mixed with the outlier law: `(1 - e) stutter + e |d|^-a / (2 zeta(a))`.
    #[must_use]
    pub(crate) fn mix(&self, stutter: f64, delta: i64) -> f64 {
        let e = self.outlier_share.clamp(0.0, 1.0);
        if e <= 0.0 || delta == 0 {
            return (1.0 - e) * stutter;
        }
        let a = self.outlier_power;
        let d = f64::from(u32::try_from(delta.unsigned_abs()).unwrap_or(u32::MAX));
        e.mul_add(d.powf(-a) / (2.0 * zeta(a)), (1.0 - e) * stutter)
    }

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(&self) -> [(&'static str, bool); 2] {
        [
            (
                "enclosing_robust.outlier_share in [0, 1)",
                (0.0..1.0).contains(&self.outlier_share),
            ),
            (
                "enclosing_robust.outlier_power in (1, 16]",
                self.outlier_power > 1.0 && self.outlier_power <= 16.0,
            ),
        ]
    }
}

/// Riemann `zeta(a)`, `a > 1`: 16 terms plus the Euler-Maclaurin tail (error below `1e-7`).
fn zeta(a: f64) -> f64 {
    let head: f64 = (1..16_u32).map(|k| f64::from(k).powf(-a)).sum();
    let n = 16.0_f64;
    head + n.powf(1.0 - a) / (a - 1.0) + 0.5 * n.powf(-a) + a / 12.0 * n.powf(-a - 1.0)
}

impl Default for EnclosingRobustParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

#[cfg(test)]
mod tests {
    use super::{EnclosingRobustParams, zeta};

    #[test]
    fn zeta_matches_known_values() {
        assert!((zeta(2.0) - std::f64::consts::PI.powi(2) / 6.0).abs() < 1e-7);
        assert!((zeta(3.0) - 1.202_056_903_159_594).abs() < 1e-7);
    }

    #[test]
    fn outlier_law_sums_to_the_share_and_bounds_a_far_read() {
        let p = EnclosingRobustParams::DEFAULT;
        let off: f64 = (-2000_i64..=2000)
            .filter(|&d| d != 0)
            .map(|d| p.mix(0.0, d))
            .sum();
        assert!((off - p.outlier_share).abs() < 1e-6, "{off}");
        // A read 8 units off keeps a floor far above the stutter tail.
        assert!(p.mix(1e-9, 8) > 1e-6, "{}", p.mix(1e-9, 8));
        assert!((p.mix(0.9, 0) - 0.9 * (1.0 - p.outlier_share)).abs() < 1e-15);
        let off_cfg = EnclosingRobustParams {
            outlier_share: 0.0,
            ..p
        };
        assert!((off_cfg.mix(1e-9, 8) - 1e-9).abs() < 1e-24);
    }
}
