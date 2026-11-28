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
//! Only pack loci take part ([`eligible`]): a catalog locus (`--catalog`) carries no paralog
//! record. A locus whose pack declares a paralog never takes part either: its uniquely placed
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
    /// (`0.005`: Poisson lower tail at the median; <= 9 reads at a 20-read median, <= 16 at 30.
    /// Sim htdel one copy 18/18, 0/102 non-paralog diploids flagged; HG002 diploid min 0.022).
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
        max_diploid_p: 0.005,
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

/// Whether `locus` takes part: a pack locus on an autosome whose pack declares no paralog.
/// A catalog locus (`--catalog`, or no matching pack) never does: nothing says whether it has
/// paralogs (HG002 TRGT BED: `NIID_NOTCH2NLC` flagged at ratio 0.45).
#[must_use]
pub fn eligible(locus: &LocusSpec) -> bool {
    locus.pack_gene.is_some()
        && locus.chrom_class == ChromClass::Autosome
        && locus.paralogs.is_empty()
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

/// [`depth`] of every diploid long-read call at an eligible locus with reads, sorted.
fn sample_depths(calls: &[LocusCall], eligible: &[bool]) -> Vec<u32> {
    let mut d: Vec<u32> = (calls.iter().zip(eligible))
        .filter(|&(c, &a)| diploid_long(c, a))
        .map(|(c, _)| depth(c))
        .filter(|&n| n > 0)
        .collect();
    d.sort_unstable();
    d
}

/// Median of the sorted `depths` without one entry of `own` (the locus's own depth), if at
/// least `min_loci` other loci remain.
fn others_median(depths: &[u32], own: u32, min_loci: usize) -> Option<f64> {
    let mut d = depths.to_vec();
    if let Ok(i) = d.binary_search(&own) {
        d.remove(i);
    }
    (min_loci > 0 && d.len() >= min_loci).then(|| crate::catalog::contig::median(&mut d))
}

/// `(observed / median, P(X <= observed | Poisson(median)))` of a diploid long-read hom at an
/// eligible locus (`INFO/HEMI_RATIO`, `HEMI_P`), against the median of the other loci.
fn hom_depth_test(c: &LocusCall, depths: &[u32], p: &HemizygousParams) -> Option<(f64, f64)> {
    let hom = match c.alleles.as_slice() {
        [a, b] => a.repcn == b.repcn && a.branch_id == b.branch_id && !c.low_support,
        _ => false,
    };
    let n = depth(c);
    let median = others_median(depths, n, p.min_loci).filter(|&m| m >= p.min_sample_depth)?;
    hom.then(|| (u32_to_f64(n) / median, poisson_cdf(n, median)))
}

/// Rewrites each diploid long-read hom at an eligible locus (one allele, no low-support second
/// allele) whose depth is `min_depth_ratio..=max_depth_ratio` of the median of the other loci,
/// and at most `max_diploid_p` likely for two copies, as one allele; every tested hom keeps its
/// `(ratio, P)` in `hemi_test`. `eligible[i]`: [`eligible`] of `calls[i]`'s locus. The caller
/// runs it on `--assay wgs` only.
pub fn mark_hemizygous(calls: &mut [LocusCall], eligible: &[bool], p: &HemizygousParams) {
    let depths = sample_depths(calls, eligible);
    for (c, &ok) in calls.iter_mut().zip(eligible) {
        if !diploid_long(c, ok) {
            continue;
        }
        let Some((ratio, pv)) = hom_depth_test(c, &depths, p) else {
            continue;
        };
        c.hemi_test = Some((ratio, pv));
        let ratio_ok = (p.min_depth_ratio..=p.max_depth_ratio).contains(&ratio);
        if ratio_ok && pv <= p.max_diploid_p {
            c.ploidy = 1;
            c.alleles.truncate(1);
            c.str_band.truncate(1);
            c.str_flags.push(HEMIZYGOUS_FLAG.to_owned());
        }
    }
}

/// `VCF` header lines for `INFO/HEMI_RATIO` and `INFO/HEMI_P` (written when a call has them).
pub const HEMI_TEST_META: [&str; 2] = [
    "##INFO=<ID=HEMI_RATIO,Number=1,Type=Float,Description=\"Long-read diploid hom, --assay wgs, autosomal pack locus without a paralog (never --catalog loci): spanning plus censored reads over the median of the sample's other such loci (hemizygous section; one copy 0.5)\">",
    "##INFO=<ID=HEMI_P,Number=1,Type=Float,Description=\"Poisson P(reads <= observed) for two copies at that median (HEMIZYGOUS_SUSPECT at <= hemizygous.max_diploid_p and HEMI_RATIO in min_depth_ratio..max_depth_ratio)\">",
];
