//! Pool-only supra-fragment alleles (WS-5M2): only pure pairs size an allele longer than a
//! fragment, and pooled pairs carry no locus. A long allele places anchored `IRR`s at its own
//! locus (one mate in each flank's reach, the other in the repeat); with far fewer of them the
//! length rests on pooled pairs alone, which a stray anchored `IRR` or two can claim whole
//! (sample-wide satellite pairs). Such a call is flagged and its `GQ` capped; the genotype stays.

use serde::{Deserialize, Serialize};

use crate::genotype::calibrate::SampleProfile;
use crate::genotype::params::ShortModelParams;
use crate::genotype::short::AllocatedIrrEvidence;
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
    /// anchored `IRR`s are under this share (`0.5`) of the
    /// `2 rho (insert_mean - 2 R)` one long allele places.
    pub min_anchored_frac: f64,
    /// `GQ` cap of a flagged call (`10`, the `LowGQ` line).
    pub max_gq: u32,
}

impl PoolOnlyParams {
    /// The defaults, `const` for test fixtures.
    pub const DEFAULT: Self = Self {
        enabled: true,
        min_anchored_frac: 0.5,
        max_gq: 10,
    };
}

impl Default for PoolOnlyParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// Flags (and caps the `GQ` of) a call whose supra-fragment allele rests on pooled pairs.
/// ponytail: the anchored count is not rescaled on thinned (`> max_short_templates`) loci.
pub(crate) fn flag_call(
    call: &mut LocusCall,
    alloc: &AllocatedIrrEvidence,
    profile: &SampleProfile,
    p: &ShortModelParams,
) {
    let po = p.sink_gate.pool_only;
    let pooled = alloc.extra_counts.values().any(|&c| c > 0);
    let supra = call
        .alleles
        .iter()
        .any(|a| f64::from(a.allele_bp) > profile.insert_mean);
    let reach = (profile.insert_mean - 2.0 * profile.mean_read_len).max(0.0);
    let expected = 2.0 * profile.rho * reach;
    let anchored = f64::from(call.read_counts.anchored_irr);
    if po.enabled && pooled && supra && anchored < po.min_anchored_frac * expected {
        call.gq = call.gq.min(po.max_gq);
        call.str_flags.push(POOL_ONLY_FLAG.to_owned());
    }
}
