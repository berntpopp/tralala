//! Pool-only supra-fragment alleles (WS-5M2): only pure pairs size an allele longer than a
//! fragment, and pooled pairs carry no locus. A long allele places anchored `IRR`s at its own
//! locus (one mate in each flank's reach, the other in the repeat); with far fewer of them the
//! length rests on pooled pairs alone, which a stray anchored `IRR` or two can claim whole
//! (sample-wide satellite pairs). Such a call is flagged and its `GQ` capped; the genotype stays.

use serde::{Deserialize, Serialize};

use crate::genotype::calibrate::SampleProfile;
use crate::genotype::short::AllocatedIrrEvidence;
use crate::genotype::short_rates::expected_anchored_irrs;
use crate::genotype::types::LocusCall;

/// `STR_FLAGS` entry (and `PoolOnly` `FILTER`) of a flagged call.
pub const POOL_ONLY_FLAG: &str = "POOL_ONLY";

/// The `"pool_only"` sub-section of `"sink_gate"`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct PoolOnlyParams {
    /// Flag pool-only calls (`true`).
    pub enabled: bool,
    /// A call with an allele past the insert mean that took pooled pairs is flagged when its
    /// anchored `IRR`s are under this share (`0.1`) of those the likelihood expects that
    /// allele to place (`short_rates::expected_anchored_irrs`, thinned at a thinned locus):
    /// 2 strays at 33x sit near 0.07 of it, a true expansion at 15-30 % in-repeat capture well above.
    pub min_anchored_frac: f64,
    /// `GQ` cap of a flagged call (`10`, the long-read `LowGQ` floor; below the short-read one).
    pub max_gq: u32,
}

impl PoolOnlyParams {
    /// The defaults, `const` for test fixtures.
    pub const DEFAULT: Self = Self {
        enabled: true,
        min_anchored_frac: 0.1,
        max_gq: 10,
    };
}

impl Default for PoolOnlyParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// Flags (and caps the `GQ` of) a call whose supra-fragment allele rests on pooled pairs.
/// `cn_profile` is the profile the likelihood used (thinned at a thinned locus), so the
/// expected anchored count sees the same depth as the counted (thinned) fragments.
pub(crate) fn flag_call(
    call: &mut LocusCall,
    alloc: &AllocatedIrrEvidence,
    cn_profile: &SampleProfile,
) {
    let po = cn_profile.short_model.sink_gate.pool_only;
    let pooled = alloc.extra_counts.values().any(|&c| c > 0);
    let longest = call.alleles.iter().map(|a| a.allele_bp).max().unwrap_or(0);
    let supra = f64::from(longest) > cn_profile.insert_mean;
    let expected = expected_anchored_irrs(longest, cn_profile);
    let anchored = f64::from(call.read_counts.anchored_irr);
    if po.enabled && pooled && supra && anchored < po.min_anchored_frac * expected {
        call.gq = call.gq.min(po.max_gq);
        call.str_flags.push(POOL_ONLY_FLAG.to_owned());
    }
}
