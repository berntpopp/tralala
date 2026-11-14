//! Window-safe sample auto-calibration (`SampleProfile` — `Opus C1, C6, I1, I2`).

use std::collections::BTreeMap;

use crate::catalog::LocusSpec;
use crate::genotype::types::{
    AssayMode, GenotypeConfig, LocusRefContext, PcrMode, RawReadRecord, TechMode,
};
use crate::num::{i64_to_f64, u32_to_f64, u64_to_f64, usize_to_f64};

const INSERT_SMOOTH_SIGMA: f64 = 6.0;
const INSERT_SMOOTH_RADIUS: isize = 36;
const INSERT_PMF_FLOOR: f64 = 1e-7;
const DEFAULT_MAX_INSERT: usize = 1_200;
const HARD_MAX_INSERT: usize = 5_000;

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
    pmf: Vec<f64>,
    ln_pmf: Vec<f64>,
    cdf: Vec<f64>,
    first_moment: Vec<f64>,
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

fn detect_assay_mode(reads: &[RawReadRecord], tech: TechMode, cfg: &GenotypeConfig) -> AssayMode {
    if cfg.assay != AssayMode::Auto {
        return cfg.assay;
    }
    let mut starts = Vec::new();
    let mut ends = Vec::new();
    for r in reads {
        if !r.is_unmapped() && !r.is_secondary() && !r.is_supplementary() && r.pos0 >= 0 {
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

fn detect_pcr_mode(reads: &[RawReadRecord], assay: AssayMode, requested: PcrMode) -> PcrMode {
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
            if !primary.is_empty() && usize_to_f64(dup) / usize_to_f64(primary.len()) > 0.12 {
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
) -> InsertTables {
    let mut pmf = vec![0.0_f64; max_ins + 1];
    let raw_sum: f64 = raw_hist[1..=max_ins].iter().sum();

    if raw_sum <= 0.0 {
        let sd = 50.0_f64;
        for (x, slot) in pmf.iter_mut().enumerate().skip(1) {
            let z = (usize_to_f64(x) - fallback_mean) / sd;
            *slot = (-0.5 * z * z).exp() + INSERT_PMF_FLOOR;
        }
    } else {
        let mut kernel = [0.0_f64; (2 * INSERT_SMOOTH_RADIUS + 1) as usize];
        for (idx, d) in (-INSERT_SMOOTH_RADIUS..=INSERT_SMOOTH_RADIUS).enumerate() {
            #[expect(clippy::cast_precision_loss, reason = "|d| <= 36")]
            let df = d as f64;
            let z = df / INSERT_SMOOTH_SIGMA;
            kernel[idx] = (-0.5 * z * z).exp();
        }
        for (x, &w) in raw_hist.iter().enumerate().take(max_ins + 1).skip(1) {
            if w <= 0.0 {
                continue;
            }
            for (k_i, d) in (-INSERT_SMOOTH_RADIUS..=INSERT_SMOOTH_RADIUS).enumerate() {
                let target = x.checked_add_signed(d).unwrap_or(0);
                if (1..=max_ins).contains(&target) {
                    pmf[target] += w * kernel[k_i];
                }
            }
        }
        for slot in pmf.iter_mut().skip(1) {
            *slot += raw_sum * INSERT_PMF_FLOOR;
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

fn compute_flank_depth_and_coverage(
    retained: &[&RawReadRecord],
    locus: &LocusSpec,
    ref_ctx: &LocusRefContext,
    f99_insert: u64,
) -> (Vec<u32>, f64, f64) {
    let win_len = ref_ctx.ref_window.len();
    if win_len == 0 {
        return (Vec::new(), 1.0, 1000.0);
    }
    let mut depth = vec![0_u32; win_len];
    let ws = ref_ctx.win_start0;
    let we = ref_ctx.win_end0;
    for r in retained {
        if r.is_unmapped() || r.pos0 < 0 || r.end0 <= r.pos0 {
            continue;
        }
        let s0 = u64::try_from(r.pos0).unwrap_or(0).max(ws);
        let e0 = u64::try_from(r.end0).unwrap_or(0).min(we);
        if s0 < e0 {
            let si = usize::try_from(s0 - ws).unwrap_or(0);
            let ei = usize::try_from(e0 - ws).unwrap_or(0);
            for d in &mut depth[si..ei] {
                *d = d.saturating_add(1);
            }
        }
    }
    let Some(cov_s) = depth.iter().position(|&d| d > 0) else {
        return (depth, 1.0, u64_to_f64(we.saturating_sub(ws)).max(1.0));
    };
    let cov_e = depth.iter().rposition(|&d| d > 0).unwrap_or(cov_s);
    let cov_width = usize_to_f64(cov_e - cov_s + 1);
    let fd = safe_interior_flank_mean(&depth, (cov_s, cov_e), ws, locus, f99_insert);
    (depth, fd, cov_width)
}

fn safe_interior_flank_mean(
    depth: &[u32],
    cov_bounds: (usize, usize),
    win_start0: u64,
    locus: &LocusSpec,
    f99_insert: u64,
) -> f64 {
    let (cov_s, cov_e) = cov_bounds;
    let excl_l = locus.start0.saturating_sub(150);
    let excl_r = locus.end + 150;
    let abs_cov_s = win_start0 + (cov_s as u64);
    let abs_cov_e = win_start0 + (cov_e as u64);
    let avail_l = excl_l.saturating_sub(abs_cov_s);
    let avail_r = abs_cov_e.saturating_sub(excl_r);
    #[expect(
        clippy::integer_division,
        reason = "window truncation margin = avail_flank / 3"
    )]
    let margin_l = f99_insert.min(avail_l / 3);
    #[expect(
        clippy::integer_division,
        reason = "window truncation margin = avail_flank / 3"
    )]
    let margin_r = f99_insert.min(avail_r / 3);

    let mut sum = 0_u64;
    let mut cnt = 0_u64;
    for (idx, &d) in depth.iter().enumerate().take(cov_e + 1).skip(cov_s) {
        let gpos = win_start0 + (idx as u64);
        if gpos < abs_cov_s + margin_l || gpos + margin_r > abs_cov_e {
            continue;
        }
        if gpos >= excl_l && gpos < excl_r {
            continue;
        }
        sum += u64::from(d);
        cnt += 1;
    }
    if cnt > 0 {
        (u64_to_f64(sum) / u64_to_f64(cnt)).max(1.0)
    } else {
        let raw_sum: u64 = depth[cov_s..=cov_e].iter().map(|&d| u64::from(d)).sum();
        let raw_cnt = (cov_e - cov_s + 1) as u64;
        (u64_to_f64(raw_sum) / u64_to_f64(raw_cnt.max(1))).max(1.0)
    }
}

fn gc_fraction(seq: &[u8]) -> Option<f64> {
    let mut gc = 0_u32;
    let mut valid = 0_u32;
    for &b in seq {
        match b {
            b'C' | b'G' | b'c' | b'g' => {
                gc += 1;
                valid += 1;
            }
            b'A' | b'T' | b'a' | b't' => valid += 1,
            _ => {}
        }
    }
    (valid > 0).then(|| u32_to_f64(gc) / u32_to_f64(valid))
}

fn gc_decile_bin(gc: f64) -> usize {
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "clamped to 0.0..=10.0"
    )]
    let idx = (gc * 10.0).round().clamp(0.0, 10.0) as usize;
    idx
}

fn estimate_gc_ratio(
    depth: &[u32],
    locus: &LocusSpec,
    ref_ctx: &LocusRefContext,
    flank_depth: f64,
) -> f64 {
    let Some(motif_gc) = locus
        .motifs_ref_oriented
        .first()
        .and_then(|m| gc_fraction(m))
    else {
        return 1.0;
    };
    if depth.len() < 200 || ref_ctx.ref_window.len() != depth.len() {
        return 1.0;
    }
    let excl_l = locus.start0.saturating_sub(150);
    let excl_r = locus.end + 150;
    let mut bin_sum = [3.0 * flank_depth; 11];
    let mut bin_cnt = [3.0_f64; 11];
    let mut flank_gc_sum = 0.0_f64;
    let mut flank_win_cnt = 0.0_f64;

    for (w_i, d_chunk) in depth.as_chunks::<100>().0.iter().enumerate() {
        let pos = w_i * 100;
        let g0 = ref_ctx.win_start0 + (pos as u64);
        let mean_d = d_chunk.iter().map(|&d| u32_to_f64(d)).sum::<f64>() * 0.01;
        if (g0 + 100 <= excl_l || g0 >= excl_r)
            && mean_d > 0.1 * flank_depth
            && let Some(gc) = gc_fraction(&ref_ctx.ref_window[pos..pos + 100])
        {
            let b_idx = gc_decile_bin(gc);
            bin_sum[b_idx] += mean_d;
            bin_cnt[b_idx] += 1.0;
            flank_gc_sum += gc;
            flank_win_cnt += 1.0;
        }
    }
    if flank_win_cnt < 2.0 {
        return 1.0;
    }
    let m_bin = gc_decile_bin(motif_gc);
    let f_bin = gc_decile_bin(flank_gc_sum / flank_win_cnt);
    let gamma_motif = bin_sum[m_bin] / bin_cnt[m_bin];
    let gamma_flank = (bin_sum[f_bin] / bin_cnt[f_bin]).max(1e-6);
    (gamma_motif / gamma_flank).clamp(0.05, 4.0)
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
        let assay = detect_assay_mode(reads, tech, cfg);
        let pcr = detect_pcr_mode(reads, assay, cfg.pcr);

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
        let (mut hist, mut max_obs, n_flank_pairs) =
            collect_ht_insert_weights(reads, locus, raw_win_w, true);
        if n_flank_pairs < 5 {
            let fallback = collect_ht_insert_weights(reads, locus, raw_win_w, false);
            if fallback.2 > n_flank_pairs {
                hist = fallback.0;
                max_obs = fallback.1;
            }
        }
        let max_ins = (max_obs + 150).clamp(DEFAULT_MAX_INSERT, HARD_MAX_INSERT);
        let fallback_mu = (2.4 * mean_read_len).clamp(300.0, 550.0);
        let ins = smooth_and_index_insert_pmf(&hist, max_ins, fallback_mu);

        let (depth_vec, mut flank_depth, _) =
            compute_flank_depth_and_coverage(&retained, locus, ref_ctx, ins.f99);
        if retained.iter().all(|r| r.is_unmapped() || r.pos0 < 0) && !retained.is_empty() {
            // Alignment-free FASTQ mode fallback: estimate depth from read bp over window span.
            let total_bp: usize = retained.iter().map(|r| r.seq.len()).sum();
            flank_depth = (usize_to_f64(total_bp) / raw_win_w.max(500.0)).max(1.0);
        }
        let rho = flank_depth / (2.0 * mean_read_len * usize_to_f64(ploidy.max(1)));
        let gc_ratio = estimate_gc_ratio(&depth_vec, locus, ref_ctx, flank_depth);

        Self {
            tech,
            assay,
            pcr,
            is_paired_end,
            mean_read_len,
            flank_depth,
            rho,
            insert_mean: ins.mean,
            insert_sd: ins.sd,
            f99_insert: ins.f99,
            max_insert: ins.max_ins,
            gc_ratio,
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
