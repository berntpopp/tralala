//! Depth-saturating temper of a call no read encloses (`"depth_temper"` JSON section, WS-6K).
//!
//! A supra-read allele is sized by spanning pairs, flanking partials, anchored `IRR`s and the
//! read-class shares. Scored as independent reads, that information grows linearly with depth
//! while the model's systematic error (insert `KDE`, flank and in-repeat geometry) does not
//! shrink: R71 unenclosed `PASS` `GQ` 20-29 was 30 % wrong, 60-86 % near the read length at
//! 100x. When a called allele is longer than the reads can enclose, the locus likelihood is
//! raised to the power `min(1, n0 / n)` over its `n` local reads (an effective-sample-size cap;
//! the prior stays). One power for all classes keeps their balance, so the call stays and only
//! `GQ` saturates: per-class caps let the few anchored `IRR`s outvote the spanning pairs and
//! moved 30 calls on the open sims. Enclosed calls are unchanged.

use serde::{Deserialize, Serialize};

/// The `"depth_temper"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct DepthTemperParams {
    /// Effective reads an unenclosed call's locus may count for (`n0`, `80`; `0` or less: off).
    pub n0: f64,
}

impl DepthTemperParams {
    /// The defaults.
    pub const DEFAULT: Self = Self { n0: 80.0 };

    /// The weight `min(1, n0 / n)` of each of `n` reads (`1` when disabled).
    #[must_use]
    pub fn class_weight(&self, n: usize) -> f64 {
        let n = crate::num::usize_to_f64(n);
        if self.n0 > 0.0 && n > self.n0 {
            self.n0 / n
        } else {
            1.0
        }
    }

    /// Whether an allele of `len_bp` is past what `read_len` reads anchored `min_anchor_bp` on
    /// both sides can enclose, with the temper on.
    #[must_use]
    pub fn applies(&self, len_bp: u32, read_len: f64, min_anchor_bp: usize) -> bool {
        let enclosable = super::calibrate::enclosable_bp(read_len, min_anchor_bp);
        self.n0 > 0.0 && f64::from(len_bp) > enclosable
    }
}

impl Default for DepthTemperParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

#[cfg(test)]
mod tests {
    use super::DepthTemperParams;

    #[test]
    fn weight_caps_large_classes_and_zero_disables() {
        let p = DepthTemperParams::DEFAULT;
        assert!((p.class_weight(10) - 1.0).abs() < 1e-12);
        assert!((p.class_weight(160) - 0.5).abs() < 1e-12);
        let off = DepthTemperParams { n0: 0.0 };
        assert!((off.class_weight(80) - 1.0).abs() < 1e-12);
        assert!(!off.applies(200, 150.0, 10));
        assert!(p.applies(131, 150.0, 10) && !p.applies(130, 150.0, 10));
    }
}
