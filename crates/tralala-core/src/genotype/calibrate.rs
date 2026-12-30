//! Window-safe sample auto-calibration (`SampleProfile` — `Opus C1, C6, I1, I2`).

use std::sync::Arc;

use crate::catalog::LocusSpec;
pub use crate::genotype::assay_detect::is_targeted_long_assay;
use crate::genotype::assay_detect::{detect_assay_mode, detect_pcr_mode, detect_tech_mode};
use crate::genotype::flank_depth::{
    compute_flank_depth_and_coverage, dup_scale_of, estimate_gc_ratio, near_flank_gc_of,
    tract_gc_of,
};
use crate::genotype::insert_kde::adaptive_kde;
use crate::genotype::insert_window::{
    LearnedWindow, ht_weight, learn_window, splice_truncated_tail,
};
use crate::genotype::params::ShortModelParams;
use crate::genotype::pure_pad::pure_pad_bp;
use crate::genotype::types::{
    AssayMode, GenotypeConfig, LocusRefContext, PcrMode, RawReadRecord, TechMode,
};
use crate::num::{f64_to_u32_clamped, i64_to_f64, u32_to_f64, u64_to_f64, usize_to_f64};

pub(crate) const HARD_MAX_INSERT: usize = 5_000;

/// Longest tract (bp) a read of `read_len` encloses with `anchor_bp` of flank on each side. The
/// rules differ in the anchor they ask for: `min_anchor_bp` for a certain anchor, the shorter
/// `enclosing_min_anchor_bp` for the least a read can still enclose with.
pub(super) fn enclosable_bp(read_len: f64, anchor_bp: usize) -> f64 {
    read_len - 2.0 * usize_to_f64(anchor_bp)
}

/// Calibrated library depth, `Horvitz`-`Thompson` insert `PMF`, and `GC` efficiency profile.
#[derive(Debug, Clone, PartialEq)]
pub struct SampleProfile {
    /// Resolved sequencing platform.
    pub tech: TechMode,
    /// Resolved library enrichment / shotgun assay.
    pub assay: AssayMode,
    /// Resolved `PCR` stutter regime.
    pub pcr: PcrMode,
    /// `true` when paired-end templates predominate.
    pub is_paired_end: bool,
    /// Mean primary read length `R` in bp.
    pub mean_read_len: f64,
    /// Window-edge-safe diploid/sample flank depth (`>= 1.0`).
    pub flank_depth: f64,
    /// Per-haplotype fragment-pair start rate `flank_depth / (2 * R * max(1, ploidy))` (`Opus C1`).
    pub rho: f64,
    /// `max(1, depth with 0x400 / deduplicated depth)` on short reads (else 1): scales in-repeat rates only.
    pub dup_scale: f64,
    /// Smoothed empirical insert-size mean `mu_F`.
    pub insert_mean: f64,
    /// Smoothed empirical insert-size standard deviation `sd_F`.
    pub insert_sd: f64,
    /// `99th` percentile of insert-size distribution (`F_99`).
    pub f99_insert: u64,
    /// Maximum tabulated insert size (`<= 5000`).
    pub max_insert: usize,
    /// Relative `GC` efficiency `gamma(gc_motif) / gamma(gc_flank)` clamped to `[0.05, 4.0]`.
    pub gc_ratio: f64,
    /// `gc_ratio` is the bin prior, not a fit: no flank window has the motif's `GC` (`WS-3T`).
    pub gc_extrapolated: bool,
    /// Reference tract `GC`: a long allele's pure-pair fragment `GC` for
    /// `gc_dropout.tract_efficiency` ([`Self::pure_pair_positions`]).
    pub tract_gc: Option<f64>,
    /// Reference `GC` within a mean insert of the tract: the flank part of an anchored-`IRR`
    /// fragment (`short_rates::anchored_irr_efficiency`).
    pub airr_flank_gc: Option<f64>,
    /// `[left, right]` flank bases a pooled pure mate reads past the tract
    /// (`pure_pad::pure_pad_bp`, ws-42e; `min_anchor_bp - 1` without a pooled band).
    pub pure_pad_bp: [usize; 2],
    /// Short-read scores profile the in-repeat efficiency (`gc_dropout`); set only on the
    /// re-solve of a locus whose called alleles lack the pure pairs `gc_ratio` predicts.
    pub gc_profile_irr: bool,
    /// The size-only read class temper short-read scores apply (`depth_temper`); set only on
    /// the re-solve of a locus whose plain call has an allele the reads cannot enclose.
    pub depth_tempered: Option<super::depth_temper::DepthTemperParams>,
    /// [`GenotypeConfig::short_model`] as this sample's read technology sees it
    /// ([`ShortModelParams::for_read_tech`]: long reads keep their own low-quality gate).
    pub short_model: ShortModelParams,
    /// Shared: a re-solve clones the profile.
    insert: Arc<InsertTables>,
}

/// The normalized insert distribution `pmf[x]` and its prefix sums ([`cumulative_tables`]).
#[derive(Debug, PartialEq)]
struct InsertTables {
    pmf: Vec<f64>,
    cdf: Vec<f64>,
    first_moment: Vec<f64>,
}

#[path = "packed_profile.rs"]
mod packed;
pub(crate) use packed::{PackedProfile, ParamPool};

/// Insert histogram and largest insert of the flank pairs, else of all pairs when fewer than 5
/// flank pairs exist and all pairs give more.
fn flank_insert_hist(
    reads: &[RawReadRecord],
    locus: &LocusSpec,
    learned: LearnedWindow,
    assay: AssayMode,
) -> (Vec<f64>, usize) {
    let (mut hist, mut max_obs, n_flank_pairs) =
        collect_ht_insert_weights(reads, locus, learned, true, assay);
    if n_flank_pairs < 5 {
        let fallback = collect_ht_insert_weights(reads, locus, learned, false, assay);
        if fallback.2 > n_flank_pairs {
            hist = fallback.0;
            max_obs = fallback.1;
        }
    }
    (hist, max_obs)
}

/// A smoothed insert-size distribution and its summary.
struct InsertFit {
    mean: f64,
    sd: f64,
    f99: u64,
    max_ins: usize,
    tables: InsertTables,
}

fn collect_ht_insert_weights(
    reads: &[RawReadRecord],
    locus: &LocusSpec,
    learned: LearnedWindow,
    exclude_locus: bool,
    assay: AssayMode,
) -> (Vec<f64>, usize, usize) {
    let mut hist = vec![0.0_f64; HARD_MAX_INSERT + 1];
    let mut max_obs = 0_usize;
    let mut n_used = 0_usize;
    let excl_beg = i64::try_from(locus.start0.saturating_sub(20)).unwrap_or(0);
    let excl_end = i64::try_from(locus.end + 20).unwrap_or(i64::MAX);

    for r in reads {
        if r.is_unmapped() || r.is_mate_unmapped() || !r.is_paired() || r.tlen <= 0 {
            continue;
        }
        if r.is_reverse() == r.is_mate_reverse() || r.next_ref_id != r.ref_id {
            continue;
        }
        // Keep only primary retained records: drop 0x400 PCR duplicates on WGS/Capture.
        if !SampleProfile::should_retain_read(r, assay) || r.is_supplementary() {
            continue;
        }
        let x_u = usize::try_from(r.tlen).unwrap_or(0);
        if x_u == 0 || x_u > HARD_MAX_INSERT {
            continue;
        }
        let mate_end = r.pos0 + i64::from(r.tlen);
        if r.pos0 < learned.win.0 || mate_end > learned.win.1 {
            continue;
        }
        if exclude_locus && r.pos0 < excl_end && mate_end > excl_beg {
            continue;
        }
        // Horvitz-Thompson window truncation and locus-exclusion debiasing (`Opus I2`).
        let excl = exclude_locus.then_some((excl_beg, excl_end));
        let w_ht = ht_weight(i64::from(r.tlen), learned, excl);
        hist[x_u] += w_ht;
        max_obs = max_obs.max(x_u);
        n_used += 1;
    }
    (hist, max_obs, n_used)
}

/// Upper tail cutoff `max(f99 + 3 * sd, 750)` of an empirical insert KDE before adding
/// `pmf_floor`: past it, the floor decays exponentially so distant satellite `anchor_dist_bp`
/// IRRs cannot accumulate `pmf_floor` mass across hundreds of bins (#59).
fn empirical_floor_cutoff(pmf: &[f64], max_ins: usize) -> f64 {
    let total: f64 = pmf[1..=max_ins].iter().sum();
    if total <= 0.0 {
        return 750.0;
    }
    let inv = 1.0 / total;
    let (mut cdf, mut mean, mut f99) = (0.0_f64, 0.0_f64, max_ins);
    for (x, &p) in pmf.iter().enumerate().take(max_ins + 1).skip(1) {
        let q = p * inv;
        cdf += q;
        if f99 == max_ins && cdf >= 0.99 {
            f99 = x;
        }
        mean += usize_to_f64(x) * q;
    }
    let var: f64 = pmf
        .iter()
        .enumerate()
        .take(max_ins + 1)
        .skip(1)
        .map(|(x, &p)| (p * inv) * (usize_to_f64(x) - mean).powi(2))
        .sum();
    (usize_to_f64(f99) + 3.0 * var.max(25.0).sqrt()).max(750.0)
}

fn smooth_and_index_insert_pmf(
    raw_hist: &[f64],
    max_ins: usize,
    fallback_mean: f64,
    pmf_floor: f64,
    trunc_bp: Option<usize>,
) -> InsertFit {
    let mut pmf = vec![0.0_f64; max_ins + 1];
    let raw_sum: f64 = raw_hist[1..=max_ins].iter().sum();

    if raw_sum <= 0.0 {
        let sd = 50.0_f64;
        for (x, slot) in pmf.iter_mut().enumerate().skip(1) {
            let z = (usize_to_f64(x) - fallback_mean) / sd;
            *slot = (-0.5 * z * z).exp() + pmf_floor;
        }
    } else {
        pmf = adaptive_kde(raw_hist, max_ins);
        if let Some(c_trunc) = trunc_bp {
            splice_truncated_tail(&mut pmf, raw_hist, max_ins, c_trunc);
        }
        let tail_cut = empirical_floor_cutoff(&pmf, max_ins);
        for (x, slot) in pmf.iter_mut().enumerate().skip(1) {
            let excess = (usize_to_f64(x) - tail_cut).max(0.0);
            *slot += raw_sum * pmf_floor * (-0.05 * excess).exp();
        }
    }
    finalize_insert_tables(pmf, max_ins)
}

/// Prefix sums of `f(x)` and of `x f(x)` over the insert `pmf` (index `0` holds no mass).
fn cumulative_tables(pmf: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let (mut cdf, mut first_moment) = (vec![0.0_f64; pmf.len()], vec![0.0_f64; pmf.len()]);
    for x in 1..pmf.len() {
        cdf[x] = cdf[x - 1] + pmf[x];
        first_moment[x] = first_moment[x - 1] + usize_to_f64(x) * pmf[x];
    }
    (cdf, first_moment)
}

fn finalize_insert_tables(mut pmf: Vec<f64>, max_ins: usize) -> InsertFit {
    let total: f64 = pmf[1..=max_ins].iter().sum();
    let inv = if total > 0.0 { 1.0 / total } else { 1.0 };
    for p in pmf.iter_mut().skip(1) {
        *p *= inv;
    }
    let (cdf, first_moment) = cumulative_tables(&pmf);
    let mean = first_moment[max_ins];
    let f99 = (1..=max_ins).find(|&x| cdf[x] >= 0.99).unwrap_or(max_ins) as u64;
    let mut var = 0.0_f64;
    for (x, &p) in pmf.iter().enumerate().skip(1) {
        let diff = usize_to_f64(x) - mean;
        var += p * diff * diff;
    }
    InsertFit {
        mean,
        sd: var.max(25.0).sqrt(),
        f99,
        max_ins,
        tables: InsertTables {
            pmf,
            cdf,
            first_moment,
        },
    }
}

/// Fits the insert-size PMF for short-read loci with any paired reads (or empty fallback), or
/// returns a lightweight summary without allocating the 1,200-bin PMF on long-read or pure
/// single-end loci.
fn fit_insert_distribution(
    reads: &[RawReadRecord],
    locus: &LocusSpec,
    (tech, assay, need_pmf): (TechMode, AssayMode, bool),
    mean_read_len: f64,
    sm: &ShortModelParams,
) -> InsertFit {
    let fallback_mu = (2.4 * mean_read_len).clamp(300.0, 550.0);
    if tech.is_long_read() || !need_pmf {
        return InsertFit {
            mean: fallback_mu,
            sd: 50.0,
            f99: u64::from(f64_to_u32_clamped((fallback_mu + 2.326 * 50.0).round())),
            max_ins: 0,
            tables: InsertTables {
                pmf: vec![0.0],
                cdf: vec![0.0],
                first_moment: vec![0.0],
            },
        };
    }
    let learned = learn_window(sm.insert_window, reads, locus, assay);
    let (hist, max_obs) = flank_insert_hist(reads, locus, learned, assay);
    let max_ins = (max_obs + 150).clamp(sm.default_max_insert_bp, HARD_MAX_INSERT);
    smooth_and_index_insert_pmf(
        &hist,
        max_ins,
        fallback_mu,
        sm.insert_pmf_floor,
        learned.trunc_bp,
    )
}

impl SampleProfile {
    /// Returns `true` if `read` passes primary/duplicate filtering for `assay` (`Opus C6`).
    ///
    /// Retains `0x400` duplicates on `Amplicon` and `Cas9`, discarding them on `Wgs` and `Capture`.
    #[inline]
    #[must_use]
    pub const fn should_retain_read(read: &RawReadRecord, assay: AssayMode) -> bool {
        if read.is_secondary() || read.is_qc_fail() {
            return false;
        }
        if read.is_duplicate() && !matches!(assay, AssayMode::Amplicon | AssayMode::Cas9) {
            return false;
        }
        true
    }

    /// Auto-calibrates `SampleProfile` on a locus window (`WGS`, panel, `Amplicon`, `Cas9`, or `FASTQ`).
    #[must_use]
    pub fn calibrate(
        reads: &[RawReadRecord],
        locus: &LocusSpec,
        ref_ctx: &LocusRefContext,
        ploidy: usize,
        cfg: &GenotypeConfig,
    ) -> Self {
        let tech = detect_tech_mode(reads, cfg.tech);
        let assay = detect_assay_mode(reads, locus, tech, cfg);
        let pcr = detect_pcr_mode(reads, assay, cfg);

        let retained: Vec<&RawReadRecord> = reads
            .iter()
            .filter(|r| Self::should_retain_read(r, assay) && !r.is_supplementary())
            .collect();
        let paired_cnt = retained.iter().filter(|r| r.is_paired()).count();
        let is_paired_end =
            !tech.is_long_read() && (retained.is_empty() || paired_cnt * 2 >= retained.len());

        let mean_read_len = if retained.is_empty() {
            if tech.is_long_read() { 15_000.0 } else { 150.0 }
        } else {
            let total_bp: usize = retained.iter().map(|r| r.seq.len()).sum();
            (usize_to_f64(total_bp) / usize_to_f64(retained.len())).max(30.0)
        };

        let raw_win_w = u64_to_f64(ref_ctx.win_end0.saturating_sub(ref_ctx.win_start0)).max(1000.0);
        let need_pmf = is_paired_end || reads.iter().any(RawReadRecord::is_paired);
        let ins = fit_insert_distribution(
            reads,
            locus,
            (tech, assay, need_pmf),
            mean_read_len,
            &cfg.short_model,
        );

        let (depth_vec, mut flank_depth, _) =
            compute_flank_depth_and_coverage(&retained, locus, ref_ctx, ins.f99);
        let dup_scale = dup_scale_of(reads, (locus, ref_ctx), (tech, assay, ins.f99), flank_depth);
        if retained.iter().all(|r| r.is_unmapped() || r.pos0 < 0) && !retained.is_empty() {
            // Alignment-free FASTQ mode fallback: estimate depth from read bp over window span.
            let total_bp: usize = retained.iter().map(|r| r.seq.len()).sum();
            flank_depth = (usize_to_f64(total_bp) / raw_win_w.max(500.0)).max(1.0);
        }
        let rho = flank_depth / (2.0 * mean_read_len * usize_to_f64(ploidy.max(1)));
        let gc_bins = (flank_depth, &cfg.short_model.gc_dropout);
        let gcr = estimate_gc_ratio(&depth_vec, locus, ref_ctx, gc_bins);

        Self {
            tech,
            assay,
            pcr,
            is_paired_end,
            mean_read_len,
            flank_depth,
            rho,
            dup_scale,
            insert_mean: ins.mean,
            insert_sd: ins.sd,
            f99_insert: ins.f99,
            max_insert: ins.max_ins,
            gc_ratio: gcr.0,
            gc_extrapolated: gcr.1,
            tract_gc: tract_gc_of(ref_ctx),
            airr_flank_gc: near_flank_gc_of(ref_ctx, locus, ins.mean),
            pure_pad_bp: pure_pad_bp(locus, ref_ctx, (mean_read_len, assay, tech), cfg),
            gc_profile_irr: false,
            depth_tempered: None,
            short_model: (cfg.short_model)
                .for_read_tech(tech.is_long_read())
                .for_gc_locus(assay, gcr.2),
            insert: Arc::new(ins.tables),
        }
    }

    /// Smoothed natural-log insert probability `ln f_F(x)` (`NEG_INFINITY` when `x <= 0`, `Opus I2`).
    #[inline]
    #[must_use]
    pub fn ln_insert_prob(&self, x: i64) -> f64 {
        if x <= 0 {
            return f64::NEG_INFINITY;
        }
        if let Ok(xu) = usize::try_from(x)
            && xu <= self.max_insert
        {
            return self.insert.pmf[xu].ln();
        }
        let excess = i64_to_f64(x) - usize_to_f64(self.max_insert);
        self.insert.pmf[self.max_insert].ln() - 0.05 * excess
    }

    /// Linear smoothed insert probability `f_F(x)` (`0.0` when `x <= 0`).
    #[inline]
    #[must_use]
    pub fn insert_prob(&self, x: i64) -> f64 {
        if x <= 0 {
            return 0.0;
        }
        if let Ok(xu) = usize::try_from(x)
            && xu <= self.max_insert
        {
            return self.insert.pmf[xu];
        }
        self.ln_insert_prob(x).exp()
    }

    /// Computes `sum_{x = lo ..= hi} f_F(x)` in `O(1)` via prefix `CDF`.
    #[inline]
    #[must_use]
    pub fn insert_mass_range(&self, lo: usize, hi: usize) -> f64 {
        let lo_c = lo.max(1);
        let hi_c = hi.min(self.max_insert);
        if lo_c > hi_c {
            0.0
        } else {
            (self.insert.cdf[hi_c] - self.insert.cdf[lo_c - 1]).max(0.0)
        }
    }

    /// Computes `sum_{x = 1 ..= max_insert} f_F(x) * max(0, L - x)` in `O(1)`.
    #[inline]
    #[must_use]
    pub fn expected_excess_span(&self, len_bp: u32) -> f64 {
        if len_bp <= 1 {
            return 0.0;
        }
        let k = (len_bp as usize - 1).min(self.max_insert);
        (u32_to_f64(len_bp) * self.insert.cdf[k] - self.insert.first_moment[k]).max(0.0)
    }

    /// Start positions of the pure in-repeat pairs of a `len_bp` allele: fragments inside it
    /// widened by `min_anchor_bp - 1` bp each side, the flank a mate reads unanchored (ws-29),
    /// plus the pooled flank band past it (`pure_pad_bp`, ws-42e), so
    /// `len + pads + 1 - x` starts of an `x` bp fragment. A single-end fragment is the read
    /// itself (ws-30).
    #[must_use]
    pub fn pure_pair_positions(&self, len_bp: u32) -> f64 {
        let extra = u32::try_from(self.pooled_band_bp(len_bp)).unwrap_or(0);
        self.pure_pair_efficiency(len_bp) * self.pure_span(len_bp.saturating_add(extra))
    }

    /// Of the local classes' expected positions, the pooled band's fragments
    /// ([`Self::pure_pair_positions`] takes them): they are not seen at the locus.
    #[must_use]
    pub fn pooled_band_positions(&self, len_bp: u32) -> f64 {
        let extra = u32::try_from(self.pooled_band_bp(len_bp)).unwrap_or(0);
        if extra == 0 {
            return 0.0;
        }
        self.pure_span(len_bp.saturating_add(extra)) - self.pure_span(len_bp)
    }

    /// Positions of pure in-repeat fragments inside `len_bp` plus the unanchored band.
    fn pure_span(&self, len_bp: u32) -> f64 {
        let pad = self.short_model.min_anchor_bp.saturating_sub(1);
        let window = u32::try_from(2 * pad + 1).unwrap_or(0);
        let padded = len_bp.saturating_add(window);
        if self.is_paired_end {
            self.expected_excess_span(padded)
        } else {
            (f64::from(padded) - self.mean_read_len).max(0.0)
        }
    }

    /// Flank bases past the unanchored band a pooled mate of a `len_bp` allele reads, both sides:
    /// side pad `k` counts where the mate's `read - k` repeat bases fit the allele (`k >= read -
    /// len`), so an allele shorter than a read gains none until its mates can be pure.
    fn pooled_band_bp(&self, len_bp: u32) -> usize {
        let band = self.short_model.min_anchor_bp.saturating_sub(1);
        let read = f64_to_u32_clamped(self.mean_read_len.round()) as usize;
        let lo = (band + 1).max(read.saturating_sub(len_bp as usize));
        (self.pure_pad_bp.iter())
            .map(|&k| (k + 1).saturating_sub(lo))
            .sum()
    }

    /// Kept share of a `len_bp` allele's pure pairs (`gc_dropout.tract_efficiency` at the tract
    /// `GC`), ramped in from the mean insert to 1.5 inserts: an allele no longer than an insert
    /// keeps every pure pair, so the sizes at the clinical boundaries of short alleles (`C9`
    /// 61 units = 366 bp, `CSTB` 30 x 12 = 360 bp) never move (sim: `C9` intermediates 13/50
    /// called 62-84 and `CSTB` 25/25 called 35 when the efficiency applied there).
    fn pure_pair_efficiency(&self, len_bp: u32) -> f64 {
        let p = &self.short_model.gc_dropout;
        if !p.tract_efficiency_enabled {
            return 1.0;
        }
        self.tract_gc.map_or(1.0, |tract| {
            let ins = self.insert_mean.max(1.0);
            let w = (2.0 * (u32_to_f64(len_bp) - ins) / ins).clamp(0.0, 1.0);
            w.mul_add(p.tract_efficiency_at(tract) - 1.0, 1.0)
        })
    }

    /// Computes `sum_{x = min_span ..= max_insert} (x - min_span + 1) * f_F(x)` in `O(1)`.
    #[inline]
    #[must_use]
    pub fn expected_spanning_positions(&self, min_span: usize) -> f64 {
        if min_span == 0 {
            return self.insert_mean + 1.0;
        }
        if min_span > self.max_insert {
            return 0.0;
        }
        let m1 = min_span - 1;
        let tail_prob = (self.insert.cdf[self.max_insert] - self.insert.cdf[m1]).max(0.0);
        let tail_mom =
            (self.insert.first_moment[self.max_insert] - self.insert.first_moment[m1]).max(0.0);
        (tail_mom - usize_to_f64(m1) * tail_prob).max(0.0)
    }
}

#[cfg(test)]
mod tests {
    use super::{SampleProfile, smooth_and_index_insert_pmf};

    /// A sparse insert tail (lone fragments at 800–967 bp, as in real WGS profiles) must smooth
    /// to a density: with 6 bp spikes a 42 bp allele shift moved one fragment's rate 30,000x
    /// and outvoted 19 enclosing reads (reseq2 HOXA13 14/14 called 0/14).
    #[test]
    fn sparse_insert_tail_smooths_to_a_density() {
        let mut hist = vec![0.0_f64; 1_201];
        for i in 0..200_usize {
            hist[300 + (i * 37) % 200] += 1.0;
        }
        for x in [800_usize, 880, 967] {
            hist[x] += 1.0;
        }
        let t = smooth_and_index_insert_pmf(&hist, 1_200, 400.0, 1e-7, None);
        let ratio = t.tables.pmf[1_009] / t.tables.pmf[967];
        assert!(ratio > 0.1, "pmf(1009)/pmf(967) = {ratio:e}");
    }

    /// #59: past `max(f99 + 3*sd, 750)` on an empirical insert fit, `pmf_floor` decays
    /// exponentially so distant ranges do not accumulate floor mass while staying finite.
    #[test]
    fn empirical_pmf_floor_decays_past_far_tail_cutoff() {
        let mut hist = vec![0.0_f64; 2_501];
        for i in 0..200_usize {
            hist[340 + (i * 29) % 120] += 1.0;
        }
        let fit = smooth_and_index_insert_pmf(&hist, 2_500, 400.0, 1e-7, None);
        let far_mass = fit.tables.cdf[2_500] - fit.tables.cdf[1_249];
        assert!(far_mass < 1e-12, "far_mass = {far_mass:e}");
        assert!(fit.tables.pmf[2_500] > 0.0 && fit.tables.pmf[2_500].ln().is_finite());
        assert!(
            fit.tables.pmf[700] >= 5e-8,
            "pmf(700) = {:e}",
            fit.tables.pmf[700]
        );
    }

    /// Long-read samples keep the long-read low-quality gate; short reads get the short one.
    #[test]
    fn sample_settings_carry_the_tech_low_quality_gate() {
        use crate::catalog::parse_trgt_catalog;
        use crate::genotype::types::{GenotypeConfig, LocusRefContext, TechMode};
        let Ok(mut loci) = parse_trgt_catalog("chr1\t5000\t5030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
        else {
            return;
        };
        let locus = loci.remove(0);
        let window = vec![b'A'; 10_000];
        let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &window) else {
            return;
        };
        let gate = |tech| {
            let cfg = GenotypeConfig {
                tech,
                ..GenotypeConfig::default()
            };
            SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &cfg)
                .short_model
                .low_qual_mean_q
        };
        let sm = GenotypeConfig::default().short_model;
        for (tech, want) in [
            (TechMode::HiFi, sm.long_low_qual_mean_q),
            (TechMode::Ont, sm.long_low_qual_mean_q),
            (TechMode::ShortRead, sm.low_qual_mean_q),
        ] {
            assert!(
                (gate(tech) - want).abs() < 1e-12,
                "{tech:?}: {}",
                gate(tech)
            );
        }
        assert!((sm.long_low_qual_mean_q - 20.0).abs() < 1e-12);
    }

    /// `flank_depth` (hence `rho`) stays deduplicated; `0x400` reads only raise `dup_scale`.
    #[test]
    fn duplicates_raise_dup_scale_not_flank_depth() {
        use crate::catalog::parse_trgt_catalog;
        use crate::genotype::types::{GenotypeConfig, LocusRefContext, RawReadRecord};
        let Ok(mut loci) = parse_trgt_catalog("chr1\t5000\t5030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
        else {
            return;
        };
        let locus = loci.remove(0);
        let window: Vec<u8> = (0..10_000_usize)
            .map(|i| b"ACGT"[(i * 7 + (i >> 2)) % 4])
            .collect();
        let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &window) else {
            return;
        };
        let calib = |mark: u16| {
            let mut reads = Vec::new();
            for (k, p) in (500..9_000_usize).step_by(7).enumerate() {
                let flag = if k % 4 == 0 { mark } else { 0 };
                for (pos, f) in [(p, 0x1 | 0x40), (p + 200, 0x1 | 0x10 | 0x80)] {
                    reads.push(RawReadRecord {
                        qname: format!("q{p}").into_bytes(),
                        seq: window[pos..pos + 100].to_vec(),
                        qual: vec![35; 100],
                        pos0: i64::try_from(pos).unwrap_or(0),
                        end0: i64::try_from(pos + 100).unwrap_or(0),
                        mapq: 60,
                        flag: f | flag,
                        cigar_ops: vec![100 << 4],
                        ..RawReadRecord::default()
                    });
                }
            }
            SampleProfile::calibrate(&reads, &locus, &ref_ctx, 2, &GenotypeConfig::default())
        };
        let (dup, dedup) = (calib(0x400), calib(0x200));
        assert!(
            (dup.flank_depth - dedup.flank_depth).abs() < 1e-9,
            "{dup:?} {dedup:?}"
        );
        assert!(dup.dup_scale > 1.2 && (dedup.dup_scale - 1.0).abs() < 1e-12);
    }
}

#[cfg(test)]
#[path = "calibrate_insert_tests.rs"]
mod insert_tests;
