//! Window-safe sample auto-calibration (`SampleProfile` — `Opus C1, C6, I1, I2`).

use std::collections::BTreeMap;

use crate::catalog::LocusSpec;
use crate::genotype::flank_depth::{
    compute_flank_depth_and_coverage, dup_scale_of, estimate_gc_ratio,
};
use crate::genotype::insert_kde::adaptive_kde;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{
    AssayMode, GenotypeConfig, LocusRefContext, PcrMode, RawReadRecord, TechMode,
};
use crate::num::{i64_to_f64, u32_to_f64, u64_to_f64, usize_to_f64};

pub(crate) const HARD_MAX_INSERT: usize = 5_000;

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
    /// Short-read scores profile the in-repeat efficiency (`gc_dropout`); set only on the
    /// re-solve of a locus whose called alleles lack the pure pairs `gc_ratio` predicts.
    pub gc_profile_irr: bool,
    /// Fitted fragment-`GC` range of the locus flank windows (`WS-3Z`, [`super::gc_bias`]).
    pub(crate) gc_fit: Option<super::gc_bias::GcFit>,
    /// [`GenotypeConfig::short_model`] as this sample's read technology sees it
    /// ([`ShortModelParams::for_read_tech`]: long reads keep their own low-quality gate).
    pub short_model: ShortModelParams,
    pmf: Vec<f64>,
    ln_pmf: Vec<f64>,
    cdf: Vec<f64>,
    first_moment: Vec<f64>,
}

/// Insert histogram and largest insert of the flank pairs, else of all pairs when fewer than 5
/// flank pairs exist and all pairs give more.
fn flank_insert_hist(reads: &[RawReadRecord], locus: &LocusSpec, ht_w: f64) -> (Vec<f64>, usize) {
    let (mut hist, mut max_obs, n_flank_pairs) =
        collect_ht_insert_weights(reads, locus, ht_w, true);
    if n_flank_pairs < 5 {
        let fallback = collect_ht_insert_weights(reads, locus, ht_w, false);
        if fallback.2 > n_flank_pairs {
            hist = fallback.0;
            max_obs = fallback.1;
        }
    }
    (hist, max_obs)
}

fn detect_tech_mode(reads: &[RawReadRecord], requested: TechMode) -> TechMode {
    if requested != TechMode::Auto {
        return requested;
    }
    let mut lengths: Vec<usize> = Vec::new();
    let mut quals: Vec<f64> = Vec::new();
    let mut paired_cnt = 0_usize;
    let mut has_high_rq = false;
    for r in reads {
        if r.is_secondary() || r.is_supplementary() || r.is_qc_fail() || r.seq.is_empty() {
            continue;
        }
        lengths.push(r.seq.len());
        quals.push(r.mean_qual());
        if r.is_paired() {
            paired_cnt += 1;
        }
        if r.rq.is_some_and(|rq| rq >= 0.98) {
            has_high_rq = true;
        }
    }
    if lengths.is_empty() {
        return TechMode::ShortRead;
    }
    lengths.sort_unstable();
    let med_len = lengths[lengths.len() >> 1];
    if med_len <= 350 || paired_cnt * 2 >= lengths.len() {
        return TechMode::ShortRead;
    }
    quals.sort_by(f64::total_cmp);
    let med_q = quals[quals.len() >> 1];
    if has_high_rq || med_q >= 25.0 {
        TechMode::HiFi
    } else if med_q >= 12.0 {
        TechMode::Ont
    } else {
        TechMode::Clr
    }
}

fn best_cluster_center(coords: &[i64]) -> i64 {
    let mut bins: BTreeMap<i64, usize> = BTreeMap::new();
    for &c in coords {
        #[expect(clippy::integer_division, reason = "10-bp coordinate quantization bin")]
        let b = c / 10;
        *bins.entry(b).or_insert(0) += 1;
    }
    let best_bin = bins
        .iter()
        .max_by_key(|&(b, cnt)| {
            let neighbor = bins.get(&(*b + 1)).copied().unwrap_or(0);
            (*cnt + neighbor, -*b)
        })
        .map_or(0, |(&b, _)| b);
    best_bin * 10 + 5
}

fn detect_assay_mode(
    reads: &[RawReadRecord],
    locus: &LocusSpec,
    tech: TechMode,
    cfg: &GenotypeConfig,
) -> AssayMode {
    if cfg.assay != AssayMode::Auto {
        return cfg.assay;
    }
    // Amplicon ends are primers in the flanks; reads parked on the repeat tract without an
    // anchor of flank (pure in-repeat reads of another locus) all start alike but prove nothing.
    let anchor = i64::try_from(cfg.short_model.min_anchor_bp).unwrap_or(i64::MAX);
    let lo = i64::try_from(locus.start0)
        .unwrap_or(i64::MAX)
        .saturating_sub(anchor);
    let hi = i64::try_from(locus.end)
        .unwrap_or(i64::MAX)
        .saturating_add(anchor);
    let mut starts = Vec::new();
    let mut ends = Vec::new();
    for r in reads {
        let anchored = r.pos0 <= lo || r.end0 >= hi;
        if !r.is_unmapped() && !r.is_secondary() && !r.is_supplementary() && r.pos0 >= 0 && anchored
        {
            starts.push(r.pos0);
            ends.push(r.end0);
        }
    }
    if starts.len() < 8 {
        return AssayMode::Wgs;
    }
    let s_center = best_cluster_center(&starts);
    let e_center = best_cluster_center(&ends);
    if e_center <= s_center || e_center - s_center > 20_000 {
        return AssayMode::Wgs;
    }
    let mut clustered = 0_usize;
    let mut outside = 0_usize;
    for (&s, &e) in starts.iter().zip(&ends) {
        if (s - s_center).abs() <= 12 || (e - e_center).abs() <= 12 {
            clustered += 1;
        }
        if s < s_center - 25 || e > e_center + 25 {
            outside += 1;
        }
    }
    let n = usize_to_f64(starts.len());
    if usize_to_f64(clustered) / n >= 0.60 && usize_to_f64(outside) / n <= 0.05 {
        let has_meth = reads.iter().any(|r| r.cpg_meth.is_some());
        if tech.is_long_read() && (cfg.pcr == PcrMode::PcrFree || has_meth) {
            AssayMode::Cas9
        } else {
            AssayMode::Amplicon
        }
    } else {
        AssayMode::Wgs
    }
}

fn detect_pcr_mode(reads: &[RawReadRecord], assay: AssayMode, cfg: &GenotypeConfig) -> PcrMode {
    let requested = cfg.pcr;
    if requested != PcrMode::Auto {
        return requested;
    }
    match assay {
        AssayMode::Amplicon | AssayMode::Capture => PcrMode::Pcr,
        AssayMode::Cas9 => PcrMode::PcrFree,
        AssayMode::Wgs | AssayMode::Auto => {
            let primary: Vec<&RawReadRecord> = reads
                .iter()
                .filter(|r| !r.is_secondary() && !r.is_supplementary() && !r.is_qc_fail())
                .collect();
            let dup = primary.iter().filter(|r| r.is_duplicate()).count();
            if !primary.is_empty()
                && usize_to_f64(dup) / usize_to_f64(primary.len())
                    > cfg.short_model.pcr_dup_fraction_min
            {
                PcrMode::Pcr
            } else {
                PcrMode::PcrFree
            }
        }
    }
}

struct InsertTables {
    mean: f64,
    sd: f64,
    f99: u64,
    max_ins: usize,
    pmf: Vec<f64>,
    ln_pmf: Vec<f64>,
    cdf: Vec<f64>,
    first_moment: Vec<f64>,
}

/// Reference span covered by mapped reads: the harvest window that truncates fragments (the
/// `--tech auto` reference window can be 40 kb around a ±2.5–5 kb harvest, issue #21.1).
fn covered_span_bp(retained: &[&RawReadRecord]) -> Option<f64> {
    let mapped = retained.iter().filter(|r| !r.is_unmapped() && r.pos0 >= 0);
    let lo = mapped.clone().map(|r| r.pos0).min()?;
    let hi = mapped.map(|r| r.end0).max()?;
    (hi > lo).then(|| i64_to_f64(hi - lo))
}

fn collect_ht_insert_weights(
    reads: &[RawReadRecord],
    locus: &LocusSpec,
    win_width: f64,
    exclude_locus: bool,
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
        let x_u = usize::try_from(r.tlen).unwrap_or(0);
        if x_u == 0 || x_u > HARD_MAX_INSERT {
            continue;
        }
        let mate_end = r.pos0 + i64::from(r.tlen);
        if exclude_locus && r.pos0 < excl_end && mate_end > excl_beg {
            continue;
        }
        // Horvitz-Thompson window truncation debiasing (`Opus I2`).
        let w_ht = 1.0 / (win_width - usize_to_f64(x_u) + 1.0).max(1.0);
        hist[x_u] += w_ht;
        max_obs = max_obs.max(x_u);
        n_used += 1;
    }
    (hist, max_obs, n_used)
}

fn smooth_and_index_insert_pmf(
    raw_hist: &[f64],
    max_ins: usize,
    fallback_mean: f64,
    pmf_floor: f64,
) -> InsertTables {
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
        for slot in pmf.iter_mut().skip(1) {
            *slot += raw_sum * pmf_floor;
        }
    }
    finalize_insert_tables(pmf, max_ins)
}

fn finalize_insert_tables(mut pmf: Vec<f64>, max_ins: usize) -> InsertTables {
    let total: f64 = pmf[1..=max_ins].iter().sum();
    let inv = if total > 0.0 { 1.0 / total } else { 1.0 };
    let mut ln_pmf = vec![f64::NEG_INFINITY; max_ins + 1];
    let mut cdf = vec![0.0_f64; max_ins + 1];
    let mut first_moment = vec![0.0_f64; max_ins + 1];
    let mut mean = 0.0_f64;
    let mut f99 = max_ins as u64;
    let mut found_f99 = false;

    for x in 1..=max_ins {
        pmf[x] *= inv;
        ln_pmf[x] = pmf[x].ln();
        let xf = usize_to_f64(x);
        cdf[x] = cdf[x - 1] + pmf[x];
        first_moment[x] = first_moment[x - 1] + xf * pmf[x];
        mean += xf * pmf[x];
        if !found_f99 && cdf[x] >= 0.99 {
            f99 = x as u64;
            found_f99 = true;
        }
    }
    let mut var = 0.0_f64;
    for (x, &p) in pmf.iter().enumerate().skip(1) {
        let diff = usize_to_f64(x) - mean;
        var += p * diff * diff;
    }
    InsertTables {
        mean,
        sd: var.max(25.0).sqrt(),
        f99,
        max_ins,
        pmf,
        ln_pmf,
        cdf,
        first_moment,
    }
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
        let ht_w = covered_span_bp(&retained).unwrap_or(raw_win_w);
        let (hist, max_obs) = flank_insert_hist(reads, locus, ht_w);
        let sm = &cfg.short_model;
        let max_ins = (max_obs + 150).clamp(sm.default_max_insert_bp, HARD_MAX_INSERT);
        let fallback_mu = (2.4 * mean_read_len).clamp(300.0, 550.0);
        let ins = smooth_and_index_insert_pmf(&hist, max_ins, fallback_mu, sm.insert_pmf_floor);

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
        let (gc_ratio, gc_extrapolated, gc_fit) =
            estimate_gc_ratio(&depth_vec, locus, ref_ctx, gc_bins);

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
            gc_ratio,
            gc_extrapolated,
            gc_profile_irr: false,
            gc_fit,
            short_model: cfg.short_model.for_read_tech(tech.is_long_read()),
            pmf: ins.pmf,
            ln_pmf: ins.ln_pmf,
            cdf: ins.cdf,
            first_moment: ins.first_moment,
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
            return self.ln_pmf[xu];
        }
        let excess = i64_to_f64(x) - usize_to_f64(self.max_insert);
        self.ln_pmf[self.max_insert] - 0.05 * excess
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
            return self.pmf[xu];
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
            (self.cdf[hi_c] - self.cdf[lo_c - 1]).max(0.0)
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
        (u32_to_f64(len_bp) * self.cdf[k] - self.first_moment[k]).max(0.0)
    }

    /// Calls `f(x, (x - min_span + 1) · f_F(x))` for each insert `x` of
    /// [`Self::expected_spanning_positions`].
    pub(crate) fn for_each_spanning_position(
        &self,
        min_span: usize,
        mut f: impl FnMut(usize, f64),
    ) {
        for x in min_span.max(1)..=self.max_insert {
            f(x, usize_to_f64(x - min_span + 1) * self.pmf[x]);
        }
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
        let tail_prob = (self.cdf[self.max_insert] - self.cdf[m1]).max(0.0);
        let tail_mom = (self.first_moment[self.max_insert] - self.first_moment[m1]).max(0.0);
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
        let t = smooth_and_index_insert_pmf(&hist, 1_200, 400.0, 1e-7);
        let ratio = t.pmf[1_009] / t.pmf[967];
        assert!(ratio > 0.1, "pmf(1009)/pmf(967) = {ratio:e}");
    }

    /// Issue #21.1: Horvitz-Thompson debiasing must use the covered read span (here 5 kb), not
    /// the 40 kb `--tech auto` reference window, or fragments truncated by the harvest window
    /// leave the pmf favouring short inserts.
    #[test]
    fn insert_pmf_debiases_by_covered_span_not_reference_window() {
        use crate::catalog::parse_trgt_catalog;
        use crate::genotype::types::{GenotypeConfig, LocusRefContext, RawReadRecord};
        let Ok(mut loci) = parse_trgt_catalog("chr1\t20000\t20030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
        else {
            return;
        };
        let locus = loci.remove(0);
        let window: Vec<u8> = (0..40_000_usize)
            .map(|i| b"ACGT"[(i * 7 + (i >> 2)) % 4])
            .collect();
        let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &window) else {
            return;
        };
        let mut reads = Vec::new();
        for x in [300_usize, 900] {
            for p in (25_000..30_000 - x).step_by(5) {
                let mk = |pos: usize, flag: u16, tlen: i32| RawReadRecord {
                    qname: format!("{x}_{p}").into_bytes(),
                    seq: window[pos..pos + 100].to_vec(),
                    qual: vec![35; 100],
                    pos0: i64::try_from(pos).unwrap_or(0),
                    end0: i64::try_from(pos + 100).unwrap_or(0),
                    mapq: 60,
                    flag,
                    tlen,
                    next_pos0: i64::try_from(p + x - 100 + p - pos).unwrap_or(0),
                    cigar_ops: vec![100 << 4],
                    ..RawReadRecord::default()
                };
                let t = i32::try_from(x).unwrap_or(0);
                reads.push(mk(p, 0x1 | 0x2 | 0x20 | 0x40, t));
                reads.push(mk(p + x - 100, 0x1 | 0x2 | 0x10 | 0x80, -t));
            }
        }
        let prof =
            SampleProfile::calibrate(&reads, &locus, &ref_ctx, 2, &GenotypeConfig::default());
        let ratio = prof.insert_prob(900) / prof.insert_prob(300);
        assert!(
            (0.95..=1.05).contains(&ratio),
            "pmf(900)/pmf(300) = {ratio}"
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
