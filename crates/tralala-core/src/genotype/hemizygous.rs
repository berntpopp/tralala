//! One-copy autosomal loci on long reads (`"hemizygous"` JSON section, #89).
//!
//! A heterozygous deletion of a locus (GOLGA8A, ~17 % of people) leaves one copy: every long
//! read shows one allele, at about half the sample's depth, and the diploid caller reports it
//! as a hom. When the locus's reads are that few against the median of the sample's other
//! autosomal loci and no second allele is called, the call is one allele: `GT` `1` as on male
//! `chrX` (a standard haploid `GT`, which the truth sets of such deletions use too), flagged
//! [`HEMIZYGOUS_FLAG`] so the depth inference is visible. Panel and capture depth varies, so
//! the rule needs both the depth ratio and a deep enough sample of enough loci.

use serde::{Deserialize, Serialize};

use super::LocusCall;
use crate::num::u32_to_f64;

/// `STR_FLAGS` value of a hom reported as one allele from its depth.
pub const HEMIZYGOUS_FLAG: &str = "HEMIZYGOUS_SUSPECT";

/// `VCF` header line for [`HEMIZYGOUS_FLAG`] (written when a call carries it).
pub const HEMIZYGOUS_META: &str = "##tralala_str_flag=<ID=HEMIZYGOUS_SUSPECT,Description=\"Long reads: an autosomal locus whose reads all show one allele at hemizygous.min_depth_ratio..max_depth_ratio of the median read depth of the sample's autosomal loci (a heterozygous deletion of the locus): reported as one allele (GT 1, as on male chrX), not a hom\">";

/// The `"hemizygous"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct HemizygousParams {
    /// A hom at or under this share of the sample's median locus depth is one copy (`0.65`;
    /// one copy is `0.5`, two `1.0`).
    pub max_depth_ratio: f64,
    /// ... and at or over this share (`0.25`: fewer reads are a mapping or capture dropout).
    pub min_depth_ratio: f64,
    /// Median reads a locus needs for the rule (`20`: at 16 half a sample is within Poisson
    /// noise of all of it).
    pub min_sample_depth: f64,
    /// Autosomal long-read loci with reads the median needs (`5`); `0` turns the rule off.
    pub min_loci: usize,
}

impl HemizygousParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        max_depth_ratio: 0.65,
        min_depth_ratio: 0.25,
        min_sample_depth: 20.0,
        min_loci: 5,
    };

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(self) -> [(&'static str, bool); 2] {
        let (lo, hi) = (self.min_depth_ratio, self.max_depth_ratio);
        [
            (
                "0 <= hemizygous.min_depth_ratio <= max_depth_ratio < 1",
                (0.0..=hi).contains(&lo) && hi < 1.0,
            ),
            (
                "hemizygous.min_sample_depth >= 0",
                self.min_sample_depth >= 0.0,
            ),
        ]
    }
}

impl Default for HemizygousParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// Reads of a long-read call: spanning plus censored.
fn depth(c: &LocusCall) -> u32 {
    c.read_counts
        .enclosing
        .saturating_add(c.read_counts.censored_long)
}

/// A diploid long-read call on an autosome (`autosomal`).
fn diploid_long(c: &LocusCall, autosomal: bool) -> bool {
    autosomal && c.ploidy == 2 && c.read_tech.is_long_read()
}

/// Median [`depth`] of the diploid long-read autosomal calls with reads, if `min_loci` have them.
fn sample_depth(calls: &[LocusCall], autosomal: &[bool], min_loci: usize) -> Option<f64> {
    let mut d: Vec<u32> = (calls.iter().zip(autosomal))
        .filter(|&(c, &a)| diploid_long(c, a))
        .map(|(c, _)| depth(c))
        .filter(|&n| n > 0)
        .collect();
    (min_loci > 0 && d.len() >= min_loci).then(|| crate::catalog::contig::median(&mut d))
}

/// Rewrites each diploid long-read autosomal hom (one allele, no low-support second allele)
/// whose depth is `min_depth_ratio..=max_depth_ratio` of the sample median as one allele.
/// `autosomal[i]` says whether `calls[i]` is on an autosome.
pub fn mark_hemizygous(calls: &mut [LocusCall], autosomal: &[bool], p: &HemizygousParams) {
    let Some(median) = sample_depth(calls, autosomal, p.min_loci) else {
        return;
    };
    if median < p.min_sample_depth {
        return;
    }
    for (c, &auto) in calls.iter_mut().zip(autosomal) {
        let ratio = u32_to_f64(depth(c)) / median;
        let one_allele = match c.alleles.as_slice() {
            [a, b] => a.repcn == b.repcn && a.branch_id == b.branch_id,
            _ => false,
        };
        let low = (p.min_depth_ratio..=p.max_depth_ratio).contains(&ratio);
        if diploid_long(c, auto) && one_allele && !c.low_support && low {
            c.ploidy = 1;
            c.alleles.truncate(1);
            c.str_band.truncate(1);
            c.str_flags.push(HEMIZYGOUS_FLAG.to_owned());
        }
    }
}
