//! What a `PASS` `GQ` means (`"pass_gq"` JSON section): the per-read-type `LowGQ` floor (WS-4D).

use serde::{Deserialize, Serialize};

/// The `"pass_gq"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct PassGqParams {
    /// `FILTER=LowGQ` below this `GQ` on a short-read run (`15`).
    pub low_gq_below_short: u32,
    /// `FILTER=LowGQ` below this `GQ` on a long-read run (`10`).
    pub low_gq_below_long: u32,
}

impl PassGqParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        low_gq_below_short: 15,
        low_gq_below_long: 10,
    };

    /// The `LowGQ` floor for a call of this read technology (`Auto` counts as short).
    #[must_use]
    pub const fn for_tech(&self, tech: super::TechMode) -> u32 {
        if tech.is_long_read() {
            self.low_gq_below_long
        } else {
            self.low_gq_below_short
        }
    }
}

impl Default for PassGqParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}
