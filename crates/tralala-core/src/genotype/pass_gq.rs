//! What a `PASS` `GQ` means (`"pass_gq"` JSON section): the `LowGQ` floor and the prior odds
//! at which a kept het's `GQ` is capped by its mosaic `a/a + b` alternative (WS-4D).

use serde::{Deserialize, Serialize};

/// The `"pass_gq"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct PassGqParams {
    /// `FILTER=LowGQ` below this `GQ` (`10`).
    pub low_gq_below: u32,
    /// Prior log-odds (nats) of a germline het over the mosaic `a/a + b`: a kept het's `GQ` is
    /// at most the Phred odds of the mosaic's whole-read gain less this (`5.5`). The stricter
    /// switch (`mosaic_switch_*`) still decides `GT`; `1e9` gives the pre-WS-4D cap.
    pub mosaic_prior_nats: f64,
}

impl PassGqParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        low_gq_below: 10,
        mosaic_prior_nats: 5.5,
    };
}

impl Default for PassGqParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}
