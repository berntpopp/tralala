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
//! With enough pack loci ([`HemizygousParams::fit_min_loci`], #94) "the median" is each locus's
//! own expected depth: `HiFi` depth falls with flank `GC` (HG002 Revio: `VWA1` at 0.27 of the
//! median, ONT normal there), so a robust line of log depth on flank `GC`
//! ([`HemizygousParams::gc_flank_bp`]) over the sample's pack loci gives it, and the loci's
//! spread around that line past Poisson (`HiFi` sd about 0.25 in log depth, ONT none) widens the
//! two-copy test to a negative binomial. HG002 then keeps `NOTCH2NLC` (half depth over about
//! 100 kb on both platforms, `P` 3e-4 `HiFi`, 5e-5 ONT) and clears the `GC`-rich ones (`VWA1`
//! `P` 0.016, `RILPL1` 0.05, `THAP11` 0.14, `CACNA1A` 0.18).
//!
//! [`EvidenceCounts::placed_long`]: super::EvidenceCounts::placed_long

use serde::{Deserialize, Serialize};

use super::{CalledAllele, LocusCall};
use crate::catalog::{ChromClass, LocusSpec};
use crate::num::{ln_neg_binomial_pmf, logsumexp, u32_to_f64};

/// `STR_FLAGS` value of a hom reported as one allele from its depth.
pub const HEMIZYGOUS_FLAG: &str = "HEMIZYGOUS_SUSPECT";

/// `VCF` header line for [`HEMIZYGOUS_FLAG`] (written when a call carries it).
pub const HEMIZYGOUS_META: &str = "##tralala_str_flag=<ID=HEMIZYGOUS_SUSPECT,Description=\"Long reads: an autosomal locus whose reads all show one allele at hemizygous.min_depth_ratio..max_depth_ratio of its expected read depth (HEMI_RATIO) and at most hemizygous.max_diploid_p likely for two copies (HEMI_P), --assay wgs only, at a pack-paralog locus on its reads at MAPQ >= hemizygous.paralog_min_mapq only (a heterozygous deletion of the locus): reported as one allele (GT 1, as on male chrX), not a hom\">";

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
    /// Reference `GC` within this many bp of either end of the tract is a locus's flank `GC`
    /// (`5000`; #94: `HiFi` depth falls with it, HG002 Revio by about a quarter per +0.1 `GC`,
    /// ONT not); `0` turns the `GC` fit off.
    pub gc_flank_bp: u32,
    /// Pack loci the sample's depth fit needs (`20`): with that many, each locus is tested
    /// against its `GC`-expected depth (Theil-Sen of log depth on flank `GC`) and the spread of
    /// the loci around the fit widens the Poisson test (negative binomial); with fewer, against
    /// the median under Poisson (pre-#94). `0` turns the fit off.
    pub fit_min_loci: u16,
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
        gc_flank_bp: 5_000,
        fit_min_loci: 20,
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

/// `P(X <= n)` for `X ~ NB(mean, phi)` (`Var = mean + phi mean^2`; Poisson at `phi` `0`).
fn depth_cdf(n: u32, mean: f64, phi: f64) -> f64 {
    let terms: Vec<f64> = (0..=u64::from(n))
        .map(|k| ln_neg_binomial_pmf(k, mean, phi))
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

/// Median of `v` (unsorted; `0` when empty).
fn median_f64(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    let mid = v.len() >> 1;
    match v.len() {
        0 => 0.0,
        n if n % 2 == 1 => v[mid],
        _ => f64::midpoint(v[mid - 1], v[mid]),
    }
}

/// The sample's depth model (#94): `ln depth = a + b * gc`, and the share of the loci's spread
/// past Poisson as negative-binomial `phi`.
#[derive(Debug, Clone, Copy)]
struct DepthFit {
    a: f64,
    b: f64,
    phi: f64,
}

/// Theil-Sen line through `pts` (`(gc, ln depth)`): median pairwise slope, median intercept.
fn theil_sen(pts: &[(f64, f64)]) -> (f64, f64) {
    let slopes = (pts.iter().enumerate())
        .flat_map(|(i, p)| pts[i + 1..].iter().map(move |q| (p, q)))
        .filter(|(p, q)| (q.0 - p.0).abs() > 1e-9)
        .map(|(p, q)| (q.1 - p.1) / (q.0 - p.0));
    let b = median_f64(slopes.collect());
    (median_f64(pts.iter().map(|p| p.1 - b * p.0).collect()), b)
}

/// [`DepthFit`] over every diploid long-read call at a [`Eligible::Pack`] locus with reads (and
/// a flank `GC`; `gc[i]` of `calls[i]`, none past its end), when at least `fit_min_loci`.
fn depth_fit(
    calls: &[LocusCall],
    eligible: &[Eligible],
    gc: &[Option<f64>],
    p: &HemizygousParams,
) -> Option<DepthFit> {
    let pts: Vec<(f64, f64)> = (calls.iter().zip(eligible).enumerate())
        .filter(|&(_, (c, &e))| e == Eligible::Pack && diploid_long(c, e))
        .filter_map(|(i, (c, &e))| Some((gc.get(i).copied()??, depth(c, e))))
        .filter(|&(_, n)| n > 0)
        .map(|(g, n)| (g, u32_to_f64(n).ln()))
        .collect();
    if p.fit_min_loci == 0 || pts.len() < usize::from(p.fit_min_loci) {
        return None;
    }
    let (a, b) = theil_sen(&pts);
    let res: Vec<f64> = pts.iter().map(|q| q.1 - a - b * q.0).collect();
    let mid = median_f64(res.clone());
    // 1.4826 MAD: the normal sd; Poisson alone gives a log-depth variance of 1 / depth.
    let sd = 1.4826 * median_f64(res.iter().map(|r| (r - mid).abs()).collect());
    let mean = median_f64(pts.iter().map(|q| q.1.exp()).collect());
    let phi = (sd * sd - 1.0 / mean).max(0.0);
    Some(DepthFit { a, b, phi })
}

/// Whether `a` and `b` are one allele called twice, not two haplotypes of one length: a het whose
/// alleles share their unit count but differ in class, bp or sequence has both its copies.
pub(crate) fn one_allele(a: &CalledAllele, b: &CalledAllele) -> bool {
    a.repcn == b.repcn
        && a.branch_id == b.branch_id
        && a.allele_bp == b.allele_bp
        && a.alt_seq == b.alt_seq
}

/// `(observed / expected, P(X <= observed))` of a diploid long-read hom at an eligible locus
/// (`INFO/HEMI_RATIO`, `HEMI_P`): with a [`DepthFit`] and the locus's flank `GC`, against its
/// `GC`-expected depth under the fit's negative binomial; else against the median of the other
/// loci under Poisson.
fn hom_depth_test(
    (c, role, gc): (&LocusCall, Eligible, Option<f64>),
    (depths, fit): (&[u32], Option<DepthFit>),
    p: &HemizygousParams,
) -> Option<(f64, f64)> {
    let suspect = super::long::second_allele::SECOND_ALLELE_FLAG;
    let hom = match c.alleles.as_slice() {
        [a, b] => one_allele(a, b) && !c.low_support && !c.str_flags.iter().any(|f| f == suspect),
        _ => false,
    };
    let n = depth(c, role);
    let own = (role == Eligible::Pack).then_some(n);
    let median = others_median(depths, own, p.min_loci).filter(|&m| m >= p.min_sample_depth)?;
    let (mean, phi) = match (fit, gc) {
        (Some(model), Some(flank_gc)) => ((model.a + model.b * flank_gc).exp(), model.phi),
        _ => (median, 0.0),
    };
    hom.then(|| (u32_to_f64(n) / mean, depth_cdf(n, mean, phi)))
}

/// Rewrites each diploid long-read hom at an eligible locus (one allele, no low-support or
/// suspected second allele) whose depth is `min_depth_ratio..=max_depth_ratio` of its expected depth
/// (its `GC`-expected depth with a sample fit, else the median of the other loci) and at most `max_diploid_p` likely for two copies, as one allele; every
/// tested hom keeps its `(ratio, P)` in `hemi_test`. `eligible[i]`: [`eligible`] of `calls[i]`'s
/// locus; `gc[i]`: its flank `GC` ([`HemizygousParams::gc_flank_bp`]; none past the slice's
/// end). The caller runs it on `--assay wgs` only.
pub fn mark_hemizygous(
    calls: &mut [LocusCall],
    eligible: &[Eligible],
    gc: &[Option<f64>],
    p: &HemizygousParams,
) {
    let depths = sample_depths(calls, eligible);
    let fit = depth_fit(calls, eligible, gc, p);
    for (i, (c, &e)) in calls.iter_mut().zip(eligible).enumerate() {
        if !diploid_long(c, e) {
            continue;
        }
        let own = (&*c, e, gc.get(i).copied().flatten());
        let Some((ratio, pv)) = hom_depth_test(own, (&depths, fit), p) else {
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
    "##INFO=<ID=HEMI_RATIO,Number=1,Type=Float,Description=\"Long-read diploid hom, --assay wgs, autosomal pack locus (never --catalog loci): spanning plus censored reads (at a pack-paralog locus only those at MAPQ >= hemizygous.paralog_min_mapq) over the locus's expected depth (one copy 0.5): with >= hemizygous.fit_min_loci pack loci without a paralog, a Theil-Sen line of their log depth on reference GC within hemizygous.gc_flank_bp of the tract, taken at the locus's GC; else the median of those loci\">",
    "##INFO=<ID=HEMI_P,Number=1,Type=Float,Description=\"P(reads <= observed) for two copies at that expected depth: negative binomial with the loci's spread around the GC line past Poisson, Poisson at the median (HEMIZYGOUS_SUSPECT at <= hemizygous.max_diploid_p and HEMI_RATIO in min_depth_ratio..max_depth_ratio)\">",
];
