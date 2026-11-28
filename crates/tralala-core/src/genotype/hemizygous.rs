//! One-copy autosomal loci on long reads (`"hemizygous"` JSON section, #89).
//!
//! A heterozygous deletion of a locus (#89 asked for GOLGA8A's, see below) leaves one copy:
//! every long read shows one allele, at about half the sample's depth, and the diploid caller reports it
//! as a hom. When the locus's reads are that few against the median of the sample's other
//! autosomal loci and no second allele is called, the call is one allele: `GT` `1` as on male
//! `chrX` (a standard haploid `GT`, which the truth sets of such deletions use too), flagged
//! [`HEMIZYGOUS_FLAG`] so the depth inference is visible.
//!
//! Only on `--assay wgs` (the caller runs it then): on panels and adaptive sampling per-locus
//! depth follows target efficiency, `GC` and paralogs, not copy number (29 real ONT
//! adaptive-sampling panels: 28 false flags at 0.65 with no test). Its depth must also be
//! improbable for two copies ([`HemizygousParams::max_diploid_p`], Poisson against the median).
//! A locus whose pack declares a paralog never takes part ([`eligible`]): its uniquely placed
//! depth is not its copy number. HG002 ONT `NIID_NOTCH2NLC` (a 4-5-copy family) sits under the
//! sample median as a diploid. GOLGA8A's deletion is therefore not detected on long reads either;
//! no depth normalisation across a paralog family is sound without its copy number. No
//! segmental-duplication track is bundled: the pack `paralogs` field is the only source.

use serde::{Deserialize, Serialize};

use super::LocusCall;
use crate::catalog::{ChromClass, LocusSpec};
use crate::num::{ln_poisson_pmf, logsumexp, u32_to_f64};

/// `STR_FLAGS` value of a hom reported as one allele from its depth.
pub const HEMIZYGOUS_FLAG: &str = "HEMIZYGOUS_SUSPECT";

/// `VCF` header line for [`HEMIZYGOUS_FLAG`] (written when a call carries it).
pub const HEMIZYGOUS_META: &str = "##tralala_str_flag=<ID=HEMIZYGOUS_SUSPECT,Description=\"Long reads: an autosomal locus whose reads all show one allele at hemizygous.min_depth_ratio..max_depth_ratio of the median read depth of the sample's autosomal loci and at most hemizygous.max_diploid_p likely for two copies (Poisson), --assay wgs only, never at a pack-paralog locus (a heterozygous deletion of the locus): reported as one allele (GT 1, as on male chrX), not a hom\">";

/// The `"hemizygous"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct HemizygousParams {
    /// A hom at or under this share of the sample's median locus depth is one copy (`0.6`;
    /// one copy is `0.5`, two `1.0`).
    pub max_depth_ratio: f64,
    /// ... and only when two copies would give that few reads with at most this probability
    /// (`0.001`: Poisson lower tail at the median; at a 20-read median that is <= 7 reads).
    pub max_diploid_p: f64,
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
        max_depth_ratio: 0.6,
        max_diploid_p: 0.001,
        min_depth_ratio: 0.25,
        min_sample_depth: 20.0,
        min_loci: 5,
    };

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(self) -> [(&'static str, bool); 3] {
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
            (
                "0 <= hemizygous.max_diploid_p <= 1",
                (0.0..=1.0).contains(&self.max_diploid_p),
            ),
        ]
    }
}

impl Default for HemizygousParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// Whether `locus` takes part: an autosome whose pack declares no paralog.
#[must_use]
pub fn eligible(locus: &LocusSpec) -> bool {
    locus.chrom_class == ChromClass::Autosome && locus.paralogs.is_empty()
}

/// `P(X <= n)` for `X ~ Poisson(mean)`.
fn poisson_cdf(n: u32, mean: f64) -> f64 {
    let terms: Vec<f64> = (0..=u64::from(n))
        .map(|k| ln_poisson_pmf(k, mean))
        .collect();
    logsumexp(&terms).exp()
}

/// Reads of a long-read call: spanning plus censored.
fn depth(c: &LocusCall) -> u32 {
    c.read_counts
        .enclosing
        .saturating_add(c.read_counts.censored_long)
}

/// A diploid long-read call at an [`eligible`] locus.
fn diploid_long(c: &LocusCall, eligible: bool) -> bool {
    eligible && c.ploidy == 2 && c.read_tech.is_long_read()
}

/// Median [`depth`] of the diploid long-read autosomal calls with reads, if `min_loci` have them.
fn sample_depth(calls: &[LocusCall], eligible: &[bool], min_loci: usize) -> Option<f64> {
    let mut d: Vec<u32> = (calls.iter().zip(eligible))
        .filter(|&(c, &a)| diploid_long(c, a))
        .map(|(c, _)| depth(c))
        .filter(|&n| n > 0)
        .collect();
    (min_loci > 0 && d.len() >= min_loci).then(|| crate::catalog::contig::median(&mut d))
}

/// Rewrites each diploid long-read autosomal hom (one allele, no low-support second allele)
/// whose depth is `min_depth_ratio..=max_depth_ratio` of the sample median, and at most
/// `max_diploid_p` likely for two copies, as one allele. `eligible[i]`: [`eligible`] of
/// `calls[i]`'s locus. The caller runs it on `--assay wgs` only.
pub fn mark_hemizygous(calls: &mut [LocusCall], eligible: &[bool], p: &HemizygousParams) {
    let Some(median) = sample_depth(calls, eligible, p.min_loci) else {
        return;
    };
    if median < p.min_sample_depth {
        return;
    }
    for (c, &ok) in calls.iter_mut().zip(eligible) {
        let ratio = u32_to_f64(depth(c)) / median;
        let one_allele = match c.alleles.as_slice() {
            [a, b] => a.repcn == b.repcn && a.branch_id == b.branch_id,
            _ => false,
        };
        let low = (p.min_depth_ratio..=p.max_depth_ratio).contains(&ratio)
            && poisson_cdf(depth(c), median) <= p.max_diploid_p;
        if diploid_long(c, ok) && one_allele && !c.low_support && low {
            c.ploidy = 1;
            c.alleles.truncate(1);
            c.str_band.truncate(1);
            c.str_flags.push(HEMIZYGOUS_FLAG.to_owned());
        }
    }
}
