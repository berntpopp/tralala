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
//! record (HG002 `--catalog` BED: `NIID_NOTCH2NLC` at ratio 0.45 on all reads). At a locus whose
//! pack declares a paralog (#91: GOLGA8A, paralog GOLGA8B) reads tied with the paralog (`MAPQ` 0)
//! say nothing about the locus's copies, so only its uniquely placed reads count
//! ([`HemizygousParams::paralog_min_mapq`], [`EvidenceCounts::placed_long`]), against the median
//! of the loci without a paralog: a paralog locus's placed depth also follows its mappability, so
//! it stays out of the median. No segmental-duplication track is bundled: the pack `paralogs`
//! field is the only source.
//!
//! [`EvidenceCounts::placed_long`]: super::EvidenceCounts::placed_long

use serde::{Deserialize, Serialize};

use super::LocusCall;
use crate::catalog::{ChromClass, LocusSpec};
use crate::num::{ln_poisson_pmf, logsumexp, u32_to_f64};

/// `STR_FLAGS` value of a hom reported as one allele from its depth.
pub const HEMIZYGOUS_FLAG: &str = "HEMIZYGOUS_SUSPECT";

/// `VCF` header line for [`HEMIZYGOUS_FLAG`] (written when a call carries it).
pub const HEMIZYGOUS_META: &str = "##tralala_str_flag=<ID=HEMIZYGOUS_SUSPECT,Description=\"Long reads: an autosomal locus whose reads all show one allele at hemizygous.min_depth_ratio..max_depth_ratio of the median read depth of the sample's autosomal loci and at most hemizygous.max_diploid_p likely for two copies (Poisson), --assay wgs only, at a pack-paralog locus on its reads at MAPQ >= hemizygous.paralog_min_mapq only (a heterozygous deletion of the locus): reported as one allele (GT 1, as on male chrX), not a hom\">";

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
    /// At a locus whose pack declares a paralog only reads at or over this `MAPQ` count (`1`: not
    /// tied with the paralog, `paralog_tie.max_tied_mapq` `0`); `0` keeps such loci out (pre-#91).
    pub paralog_min_mapq: u8,
}

impl HemizygousParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        max_depth_ratio: 0.6,
        max_diploid_p: 0.005,
        min_depth_ratio: 0.25,
        min_sample_depth: 20.0,
        min_loci: 5,
        paralog_min_mapq: 1,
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

/// How a locus takes part in the rule ([`eligible`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Eligible {
    /// Not at all: a catalog locus, a sex chromosome, or a paralog locus with the extension off.
    No,
    /// A pack autosomal locus without a paralog: tested on all its reads, in the sample median.
    Pack,
    /// A pack autosomal locus with a paralog: tested on its uniquely placed reads, in no median.
    Paralog,
}

/// How `locus` takes part: only pack loci on autosomes do. A catalog locus (`--catalog`, or no
/// matching pack) never does: nothing says whether it has paralogs.
#[must_use]
pub fn eligible(locus: &LocusSpec, p: &HemizygousParams) -> Eligible {
    if locus.pack_gene.is_none() || locus.chrom_class != ChromClass::Autosome {
        Eligible::No
    } else if locus.paralogs.is_empty() {
        Eligible::Pack
    } else if p.paralog_min_mapq > 0 {
        Eligible::Paralog
    } else {
        Eligible::No
    }
}

/// Of `mapqs` (a long-read call's spanning and censored reads), those at or over
/// [`HemizygousParams::paralog_min_mapq`] (`EvidenceCounts::placed_long`).
pub(crate) fn placed(mapqs: impl Iterator<Item = u8>, p: &HemizygousParams) -> u32 {
    let n = mapqs.filter(|&q| q >= p.paralog_min_mapq).count();
    u32::try_from(n).unwrap_or(u32::MAX)
}

/// `P(X <= n)` for `X ~ Poisson(mean)`.
fn poisson_cdf(n: u32, mean: f64) -> f64 {
    let terms: Vec<f64> = (0..=u64::from(n))
        .map(|k| ln_poisson_pmf(k, mean))
        .collect();
    logsumexp(&terms).exp()
}

/// Reads of a long-read call: spanning plus censored; at a paralog locus the placed ones.
fn depth(c: &LocusCall, e: Eligible) -> u32 {
    let rc = &c.read_counts;
    match e {
        Eligible::Paralog => rc.placed_long,
        _ => rc.enclosing.saturating_add(rc.censored_long),
    }
}

/// A diploid long-read call at an [`eligible`] locus.
fn diploid_long(c: &LocusCall, e: Eligible) -> bool {
    e != Eligible::No && c.ploidy == 2 && c.read_tech.is_long_read()
}

/// [`depth`] of every diploid long-read call at a [`Eligible::Pack`] locus with reads, sorted.
fn sample_depths(calls: &[LocusCall], eligible: &[Eligible]) -> Vec<u32> {
    let mut d: Vec<u32> = (calls.iter().zip(eligible))
        .filter(|&(c, &e)| e == Eligible::Pack && diploid_long(c, e))
        .map(|(c, &e)| depth(c, e))
        .filter(|&n| n > 0)
        .collect();
    d.sort_unstable();
    d
}

/// Median of the sorted `depths` without one entry of `own` (the locus's own depth, when it is
/// among them), if at least `min_loci` other loci remain.
fn others_median(depths: &[u32], own: Option<u32>, min_loci: usize) -> Option<f64> {
    let mut d = depths.to_vec();
    if let Some(i) = own.and_then(|n| d.binary_search(&n).ok()) {
        d.remove(i);
    }
    (min_loci > 0 && d.len() >= min_loci).then(|| crate::catalog::contig::median(&mut d))
}

/// `(observed / median, P(X <= observed | Poisson(median)))` of a diploid long-read hom at an
/// eligible locus (`INFO/HEMI_RATIO`, `HEMI_P`), against the median of the other loci.
fn hom_depth_test(
    (c, role): (&LocusCall, Eligible),
    depths: &[u32],
    p: &HemizygousParams,
) -> Option<(f64, f64)> {
    let hom = match c.alleles.as_slice() {
        [a, b] => a.repcn == b.repcn && a.branch_id == b.branch_id && !c.low_support,
        _ => false,
    };
    let n = depth(c, role);
    let own = (role == Eligible::Pack).then_some(n);
    let median = others_median(depths, own, p.min_loci).filter(|&m| m >= p.min_sample_depth)?;
    hom.then(|| (u32_to_f64(n) / median, poisson_cdf(n, median)))
}

/// Rewrites each diploid long-read hom at an eligible locus (one allele, no low-support second
/// allele) whose depth is `min_depth_ratio..=max_depth_ratio` of the median of the other loci,
/// and at most `max_diploid_p` likely for two copies, as one allele; every tested hom keeps its
/// `(ratio, P)` in `hemi_test`. `eligible[i]`: [`eligible`] of `calls[i]`'s locus. The caller
/// runs it on `--assay wgs` only.
pub fn mark_hemizygous(calls: &mut [LocusCall], eligible: &[Eligible], p: &HemizygousParams) {
    let depths = sample_depths(calls, eligible);
    for (c, &e) in calls.iter_mut().zip(eligible) {
        if !diploid_long(c, e) {
            continue;
        }
        let Some((ratio, pv)) = hom_depth_test((c, e), &depths, p) else {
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
    "##INFO=<ID=HEMI_RATIO,Number=1,Type=Float,Description=\"Long-read diploid hom, --assay wgs, autosomal pack locus (never --catalog loci): spanning plus censored reads (at a pack-paralog locus only those at MAPQ >= hemizygous.paralog_min_mapq) over the median of the sample's other pack loci without a paralog (hemizygous section; one copy 0.5)\">",
    "##INFO=<ID=HEMI_P,Number=1,Type=Float,Description=\"Poisson P(reads <= observed) for two copies at that median (HEMIZYGOUS_SUSPECT at <= hemizygous.max_diploid_p and HEMI_RATIO in min_depth_ratio..max_depth_ratio)\">",
];
