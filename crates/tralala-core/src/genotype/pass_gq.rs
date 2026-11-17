//! What a `PASS` `GQ` means (`"pass_gq"` JSON section): the `LowGQ` floor and the prior odds
//! at which a kept het's `GQ` is capped by its mosaic `a/a + b` alternative (WS-4D).

use serde::{Deserialize, Serialize};

/// The `"pass_gq"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct PassGqParams {
    /// `FILTER=LowGQ` below this `GQ` on a short-read run (`15`).
    pub low_gq_below_short: u32,
    /// `FILTER=LowGQ` below this `GQ` on a long-read run (`10`).
    pub low_gq_below_long: u32,
    /// Prior log-odds (nats) of a germline het over the mosaic `a/a + b`: a kept het's `GQ` is
    /// at most the Phred odds of this less the mosaic's whole-read gain (`6.5`; at `5.5` it took 9
    /// correct hets below the short-read floor on the 1920-row gate and no wrong one). The stricter
    /// switch (`mosaic_switch_*`) still decides `GT`; `1e9` gives the pre-WS-4D cap.
    pub mosaic_prior_nats: f64,
    /// The cap applies only while the mosaic's whole-read log-likelihood is within this many
    /// nats of the het's (`mosaic − het > −k`); a het that clearly beats it keeps its `GQ`
    /// (`0`: only when the reads favour the mosaic).
    pub mosaic_competitive_nats: f64,
}

impl PassGqParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        low_gq_below_short: 15,
        low_gq_below_long: 10,
        mosaic_prior_nats: 6.5,
        mosaic_competitive_nats: 0.0,
    };

    /// The `LowGQ` floor for a run of this read type.
    #[must_use]
    pub const fn low_gq_below(&self, long_read: bool) -> u32 {
        if long_read {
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
