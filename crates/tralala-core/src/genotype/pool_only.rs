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
    /// Flag pool-only calls (`true`). Also gates the pool split's source cap
    /// (`pool_cap`): `false` turns off both.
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

/// The most pooled pairs a locus can be the source of: the pure pairs (`eta`-captured) of the
/// longest allele its `anchored` `IRR`s are still `min_anchored_frac` of
/// ([`expected_anchored_irrs`]), or `None` when they are for any length. A locus with three
/// anchored `IRR`s cannot take a genome's worth of its motif's pairs (CHM `ATCC`, ws-8a).
pub(crate) fn pool_cap(profile: &SampleProfile, anchored: f64, eta: f64) -> Option<f64> {
    let po = profile.short_model.sink_gate.pool_only;
    let fits = |len: u32| anchored >= po.min_anchored_frac * expected_anchored_irrs(len, profile);
    // Fragments past `max_insert` do not exist, so anchored IRRs saturate below this length.
    let top = u32::try_from(profile.max_insert.saturating_mul(4)).unwrap_or(u32::MAX);
    if !po.enabled || fits(top) {
        return None;
    }
    let (mut lo, mut hi) = (0_u32, top);
    while hi - lo > 1 {
        let mid = lo + ((hi - lo) >> 1);
        if fits(mid) { lo = mid } else { hi = mid }
    }
    let p = profile;
    Some(p.gc_ratio * p.rho * p.dup_scale * eta * p.pure_pair_positions(lo))
}

#[cfg(test)]
mod tests {
    use super::{expected_anchored_irrs, pool_cap};
    use crate::genotype::GenotypeConfig;
    use crate::genotype::calibrate::SampleProfile;
    use crate::genotype::types::LocusRefContext;

    fn profile() -> Option<SampleProfile> {
        let bed = "chr1\t1000\t1040\tID=X;MOTIFS=ATCC;STRUC=(ATCC)n\n";
        let locus = crate::catalog::parse_trgt_catalog(bed).ok()?.remove(0);
        let window: Vec<u8> = (0..5_000_usize)
            .map(|i| b"ACGT"[(i * 7 + (i >> 2)) % 4])
            .collect();
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).ok()?;
        Some(SampleProfile::calibrate(
            &[],
            &locus,
            &ref_ctx,
            2,
            &GenotypeConfig::default(),
        ))
    }

    /// A locus whose anchored IRRs fit any length takes any share; with a handful it can be the
    /// source of the pairs of a short allele only, and with none of nothing (ws-8a).
    #[test]
    fn anchored_irrs_cap_the_pairs_a_locus_can_source() {
        let Some(p) = profile() else {
            unreachable!("profile")
        };
        let sat = expected_anchored_irrs(100_000, &p);
        assert!(sat > 0.0, "{sat}");
        assert_eq!(pool_cap(&p, sat, 1.0), None);
        let few = pool_cap(&p, 0.05 * sat, 1.0).unwrap_or(f64::MAX);
        let more = pool_cap(&p, 0.09 * sat, 1.0).unwrap_or(f64::MAX);
        assert!(few < more && more < f64::MAX, "{few} {more}");
        assert!(pool_cap(&p, 0.0, 1.0).is_some_and(|c| c < 1.0));
    }
}
