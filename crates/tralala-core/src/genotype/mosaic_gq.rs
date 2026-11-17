//! How sure a kept het is against a mosaic minority (`"mosaic_gq"` JSON section, WS-7G).
//!
//! `mosaic_switch_min_llr` is a decision bar for rewriting `GT`, not a prior: charged against the
//! mosaic in the het's `GQ` too, it let a het that fits 2.9 nats worse than `a/a + b` keep `GQ`
//! 16 (DM1 19/19 with a 12.5 % 34-unit minority called 19/34 `PASS`).

use serde::{Deserialize, Serialize};

/// The `"mosaic_gq"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct MosaicGqParams {
    /// Nats the mosaic `a/a + b` is charged for its free share in a kept het's `GQ` cap, in
    /// place of `mosaic_switch_min_llr` (`6.5`, the switch bar: no change by default; 5.5 cost 5
    /// right PASS for 1 wrong on the 227 enclosed sweeps, as the mosaic prior did in R68).
    pub min_llr: f64,
}

impl MosaicGqParams {
    /// The defaults.
    pub const DEFAULT: Self = Self { min_llr: 6.5 };

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(self) -> [(&'static str, bool); 1] {
        [("mosaic_gq.min_llr >= 0", self.min_llr >= 0.0)]
    }
}

impl Default for MosaicGqParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}
