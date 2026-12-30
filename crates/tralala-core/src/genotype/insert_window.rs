//! Insert histogram window (`"insert_window"` JSON section, ws-7i; learned support `#67`):
//! flank pairs whose fragments lie wholly in a fixed window around the locus, Horvitz-Thompson
//! weighted by their exact start positions there, with a bounded MAP right-truncated log-normal
//! tail when both flanks are truncated below `1,200 bp`.

use std::f64::consts::PI;

use serde::{Deserialize, Serialize};

use crate::catalog::LocusSpec;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::types::{AssayMode, RawReadRecord};
use crate::num::{i64_to_f64, usize_to_f64};

/// Width of each contiguous flank coverage tile walked outward from the locus (`#67`).
const TILE_BP: u64 = 50;
/// Minimum flank coverage on at least one side to keep the nominal `+-1,500 bp` window unchanged
/// (protects full-coverage WGS and unilateral 1.2-kb flank deletions).
const FULL_FLANK_BP: u64 = 1_200;
/// Maximum consecutive empty 50-bp tiles tolerated before declaring flank truncation.
const MAX_EMPTY_TILES: usize = 2;
/// Minimum truncated flank reach (after locus exclusion) required to fit a right-truncated tail.
const MIN_TRUNC_BP: usize = 150;
/// Maximum Horvitz-Thompson weight multiplier relative to `x = 1` on truncated windows.
const MAX_TRUNC_HT_MULT: f64 = 10.0;

/// The `"insert_window"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct InsertWindowParams {
    /// Flank bp each side of the locus (`1500`, the smallest short-read harvest pad): a fragment
    /// wholly inside has both mates harvested whatever its length, so its start positions are
    /// known exactly. The covered span of all reads was not: one stray read megabases away
    /// flattened the weights and thinned the upper insert tail (spanning sizes one unit low).
    /// `0`: no fragment fits, so the insert sizes are not learned but the read length's default.
    pub flank_bp: u64,
}

impl InsertWindowParams {
    /// The defaults.
    pub const DEFAULT: Self = Self { flank_bp: 1_500 };

    /// `[start, end)` reference window of the insert histogram around `locus`.
    #[must_use]
    pub(crate) fn window(self, locus: &LocusSpec) -> (i64, i64) {
        let lo = locus.start0.saturating_sub(self.flank_bp);
        let hi = locus.end.saturating_add(self.flank_bp);
        (
            i64::try_from(lo).unwrap_or(0),
            i64::try_from(hi).unwrap_or(i64::MAX),
        )
    }
}

impl Default for InsertWindowParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// Effective insert-histogram window and optional right-truncation cutoff (`#67`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct LearnedWindow {
    pub(crate) win: (i64, i64),
    /// `Some(c_trunc)` iff both flanks are truncated below `1,200 bp`; `None` preserves v0.8.0
    /// `InsertTables` bit-identically.
    pub(crate) trunc_bp: Option<usize>,
}

/// Marks 50-bp flank tiles covered by retained primary mapped reads (derived strictly from
/// harvested reads, never `ref_ctx.ref_window`).
fn mark_flank_tiles(
    reads: &[RawReadRecord],
    (loc_lo, loc_hi): (i64, i64),
    n_tiles: usize,
    assay: AssayMode,
) -> (Vec<bool>, Vec<bool>) {
    let mut left = vec![false; n_tiles];
    let mut right = vec![false; n_tiles];
    let tile_i = i64::try_from(TILE_BP).unwrap_or(50);
    let max_span = tile_i.saturating_mul(i64::try_from(n_tiles).unwrap_or(30));
    for r in reads {
        if r.is_unmapped()
            || r.is_supplementary()
            || !SampleProfile::should_retain_read(r, assay)
            || r.pos0 < 0
            || r.end0 <= r.pos0
        {
            continue;
        }
        if r.pos0 < loc_lo && r.end0 > loc_lo - max_span {
            let d_near = (loc_lo - r.end0).max(0);
            let d_far = (loc_lo - r.pos0 - 1).min(max_span - 1);
            let t0 = usize::try_from(d_near.div_euclid(tile_i)).unwrap_or(0);
            let t1 = usize::try_from(d_far.div_euclid(tile_i)).unwrap_or(0);
            for slot in &mut left[t0..=t1.min(n_tiles - 1)] {
                *slot = true;
            }
        }
        if r.end0 > loc_hi && r.pos0 < loc_hi + max_span {
            let d_near = (r.pos0 - loc_hi).max(0);
            let d_far = (r.end0 - loc_hi - 1).min(max_span - 1);
            let t0 = usize::try_from(d_near.div_euclid(tile_i)).unwrap_or(0);
            let t1 = usize::try_from(d_far.div_euclid(tile_i)).unwrap_or(0);
            for slot in &mut right[t0..=t1.min(n_tiles - 1)] {
                *slot = true;
            }
        }
    }
    (left, right)
}

/// Walks outward from the locus across 50-bp tiles, stopping after [`MAX_EMPTY_TILES`]
/// consecutive empty tiles, and returns the covered flank length in bp.
fn contiguous_flank_bp(tiles: &[bool]) -> u64 {
    let mut last_cov = 0_usize;
    let mut empty_run = 0_usize;
    for (idx, &cov) in tiles.iter().enumerate() {
        if cov {
            last_cov = idx + 1;
            empty_run = 0;
        } else {
            empty_run += 1;
            if empty_run >= MAX_EMPTY_TILES {
                break;
            }
        }
    }
    (last_cov as u64).saturating_mul(TILE_BP)
}

/// Learns empirical covered flank bounds from harvested reads (`#67`).
///
/// Skips truncation and tail splicing whenever `max(avail_l, avail_r) >= 1,200 bp` (full-coverage
/// WGS or unilateral 1.2-kb flank deletion), returning the exact nominal window and `None`.
#[must_use]
pub(crate) fn learn_window(
    params: InsertWindowParams,
    reads: &[RawReadRecord],
    locus: &LocusSpec,
    assay: AssayMode,
) -> LearnedWindow {
    let nominal = params.window(locus);
    let n_tiles = usize::try_from(params.flank_bp.div_euclid(TILE_BP).min(60)).unwrap_or(0);
    if n_tiles == 0 || reads.is_empty() {
        return LearnedWindow {
            win: nominal,
            trunc_bp: None,
        };
    }
    let loc_lo = i64::try_from(locus.start0).unwrap_or(0);
    let loc_hi = i64::try_from(locus.end).unwrap_or(i64::MAX);
    let (left_tiles, right_tiles) = mark_flank_tiles(reads, (loc_lo, loc_hi), n_tiles, assay);
    let avail_l = contiguous_flank_bp(&left_tiles);
    let avail_r = contiguous_flank_bp(&right_tiles);
    let best = avail_l.max(avail_r);
    if best == 0 || best >= FULL_FLANK_BP {
        return LearnedWindow {
            win: nominal,
            trunc_bp: None,
        };
    }
    let trunc_bp = usize::try_from(best.saturating_sub(20)).unwrap_or(0);
    if trunc_bp < MIN_TRUNC_BP {
        return LearnedWindow {
            win: nominal,
            trunc_bp: None,
        };
    }
    let eff_lo = loc_lo
        .saturating_sub(i64::try_from(avail_l).unwrap_or(0))
        .max(nominal.0);
    let eff_hi = loc_hi
        .saturating_add(i64::try_from(avail_r).unwrap_or(0))
        .min(nominal.1);
    LearnedWindow {
        win: (eff_lo, eff_hi),
        trunc_bp: Some(trunc_bp),
    }
}

/// Start positions in `win` of a fragment of `x` bp wholly inside it, less those overlapping
/// `excl` (longer fragments overlap the left-out locus pairs more often).
pub(crate) fn ht_positions(x: i64, win: (i64, i64), excl: Option<(i64, i64)>) -> f64 {
    let all = (win.1 - win.0 - x + 1).max(0);
    let hit = excl.map_or(0, |(b, e)| {
        (e.min(win.1 - x + 1) - (b - x + 1).max(win.0)).max(0)
    });
    i64_to_f64((all - hit).max(1))
}

/// Horvitz-Thompson weight `1 / positions`, capped at [`MAX_TRUNC_HT_MULT`] relative to `x = 1`
/// only when `learned.trunc_bp.is_some()` (bit-identical to `1 / ht_positions` otherwise).
#[inline]
pub(crate) fn ht_weight(x: i64, learned: LearnedWindow, excl: Option<(i64, i64)>) -> f64 {
    let pos = ht_positions(x, learned.win, excl);
    if learned.trunc_bp.is_none() {
        return 1.0 / pos;
    }
    let min_pos = ht_positions(1, learned.win, excl) / MAX_TRUNC_HT_MULT;
    1.0 / pos.max(min_pos)
}

/// Standard normal CDF `Phi(z)` via Abramowitz & Stegun 7.1.26 (`|err| < 1.5e-7`).
fn normal_cdf(z: f64) -> f64 {
    let x = z.abs() / std::f64::consts::SQRT_2;
    let t = 1.0 / (1.0 + 0.327_591_1 * x);
    let poly = t
        * (0.254_829_592
            + t * (-0.284_496_736
                + t * (1.421_413_741 + t * (-1.453_152_027 + t * 1.061_405_429))));
    let erfc_x = poly * (-x * x).exp();
    if z >= 0.0 {
        1.0 - 0.5 * erfc_x
    } else {
        0.5 * erfc_x
    }
}

/// Scale-invariant MAP objective for a right-truncated log-normal at `c_ln = ln(c_trunc)`.
fn trunc_ln_objective(mu: f64, sig: f64, (s1, s2, c_ln): (f64, f64, f64)) -> f64 {
    let quad = (s2 - 2.0 * mu * s1 + mu * mu).max(0.0);
    let cdf_c = normal_cdf((c_ln - mu) / sig).max(1e-15);
    let ll = -sig.ln() - cdf_c.ln() - 0.5 * quad / (sig * sig);
    let mu0 = 380.0_f64.ln();
    let prior = -0.05 * (0.5 * ((mu - mu0) / 0.35).powi(2) + 0.5 * ((sig - 0.22) / 0.12).powi(2));
    ll + prior
}

/// Deterministic 2-stage bounded MAP fit of `(mu, sigma)` for a right-truncated log-normal.
fn fit_truncated_lognormal(raw_hist: &[f64], c_trunc: usize) -> Option<(f64, f64)> {
    let hi = c_trunc.min(raw_hist.len().saturating_sub(1));
    let (mut w_sum, mut s1, mut s2) = (0.0_f64, 0.0_f64, 0.0_f64);
    for (x, &w) in raw_hist.iter().enumerate().take(hi + 1).skip(1) {
        if w > 0.0 {
            let lx = usize_to_f64(x).ln();
            w_sum += w;
            s1 += w * lx;
            s2 += w * lx * lx;
        }
    }
    if w_sum <= 0.0 {
        return None;
    }
    let stats = (s1 / w_sum, s2 / w_sum, usize_to_f64(hi).ln());
    let (mu_lo, mu_hi) = (200.0_f64.ln(), 700.0_f64.ln());
    let (sig_lo, sig_hi) = (0.12_f64, 0.45_f64);
    let mut best = (f64::NEG_INFINITY, 380.0_f64.ln(), 0.22_f64);
    for i in 0..=24_usize {
        let mu = mu_lo + (mu_hi - mu_lo) * usize_to_f64(i) / 24.0;
        for j in 0..=14_usize {
            let sig = sig_lo + (sig_hi - sig_lo) * usize_to_f64(j) / 14.0;
            let val = trunc_ln_objective(mu, sig, stats);
            if val > best.0 {
                best = (val, mu, sig);
            }
        }
    }
    let (d_mu, d_sig) = ((mu_hi - mu_lo) / 24.0, (sig_hi - sig_lo) / 14.0);
    let (c_mu, c_sig) = (best.1, best.2);
    for i in 0..=10_usize {
        let mu = (c_mu + d_mu * (usize_to_f64(i) / 5.0 - 1.0)).clamp(mu_lo, mu_hi);
        for j in 0..=10_usize {
            let sig = (c_sig + d_sig * (usize_to_f64(j) / 5.0 - 1.0)).clamp(sig_lo, sig_hi);
            let val = trunc_ln_objective(mu, sig, stats);
            if val > best.0 {
                best = (val, mu, sig);
            }
        }
    }
    Some((best.1, best.2))
}

/// Splices a monotone bounded MAP right-truncated log-normal tail onto `pmf` past `x_splice`
/// when both flanks were truncated below `1,200 bp` (`#67`).
pub(crate) fn splice_truncated_tail(
    pmf: &mut [f64],
    raw_hist: &[f64],
    max_ins: usize,
    c_trunc: usize,
) {
    let Some((mu, sig)) = fit_truncated_lognormal(raw_hist, c_trunc) else {
        return;
    };
    let mode_x = crate::num::f64_to_u32_clamped((mu - sig * sig).exp().ceil()) as usize;
    let base_splice = (c_trunc.saturating_mul(85).div_euclid(100)).max(100);
    let x_splice = base_splice
        .max(mode_x)
        .min(c_trunc)
        .min(max_ins.saturating_sub(1));
    if x_splice == 0 || x_splice >= max_ins {
        return;
    }
    let m_body: f64 = pmf[1..=x_splice].iter().sum();
    if m_body <= 0.0 {
        return;
    }
    let f_splice = normal_cdf((usize_to_f64(x_splice).ln() - mu) / sig).clamp(0.05, 0.999_999);
    let scale = m_body / f_splice;
    let norm = sig * (2.0 * PI).sqrt();
    for (x, slot) in pmf
        .iter_mut()
        .enumerate()
        .take(max_ins + 1)
        .skip(x_splice + 1)
    {
        let xf = usize_to_f64(x);
        let z = (xf.ln() - mu) / sig;
        *slot = scale * (-0.5 * z * z).exp() / (xf * norm);
    }
}

#[cfg(test)]
mod tests {
    use super::{
        InsertWindowParams, LearnedWindow, ht_positions, ht_weight, learn_window,
        splice_truncated_tail,
    };
    use crate::catalog::parse_trgt_catalog;
    use crate::genotype::calibrate::SampleProfile;
    use crate::genotype::types::{AssayMode, GenotypeConfig, LocusRefContext, RawReadRecord};
    use crate::num::usize_to_f64;

    #[test]
    fn positions_drop_fragments_overlapping_the_locus() {
        // 1000 bp window, 100 bp fragment: 901 starts; 40 bp locus at 500 hits starts 401..=539.
        assert!((ht_positions(100, (0, 1000), None) - 901.0).abs() < 1e-9);
        assert!((ht_positions(100, (0, 1000), Some((500, 540))) - 762.0).abs() < 1e-9);
        assert!((ht_positions(2000, (0, 1000), None) - 1.0).abs() < 1e-9);
    }

    fn mk_pair(p: i64, tlen: i32) -> [RawReadRecord; 2] {
        let r1 = RawReadRecord {
            seq: vec![b'A'; 150],
            qual: vec![35; 150],
            pos0: p,
            end0: p + 150,
            mapq: 60,
            flag: 0x1 | 0x2 | 0x20 | 0x40,
            tlen,
            cigar_ops: vec![150 << 4],
            ..RawReadRecord::default()
        };
        let r2 = RawReadRecord {
            seq: vec![b'A'; 150],
            qual: vec![35; 150],
            pos0: p + i64::from(tlen) - 150,
            end0: p + i64::from(tlen),
            mapq: 60,
            flag: 0x1 | 0x2 | 0x10 | 0x80,
            tlen: -tlen,
            cigar_ops: vec![150 << 4],
            ..RawReadRecord::default()
        };
        [r1, r2]
    }

    /// Unilateral 1.2-kb WGS flank deletion (left flank covered only 200 bp, right flank full
    /// 1,500 bp): `max(avail_l, avail_r) >= 1,200 bp` MUST skip tail splicing and produce
    /// bit-identical `InsertTables` / `SampleProfile` to nominal `+-1,500 bp`.
    #[test]
    fn unilateral_flank_deletion_keeps_nominal_window_bit_identical() {
        let Ok(mut loci) = parse_trgt_catalog("chr1\t5000\t5030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
        else {
            return;
        };
        let locus = loci.remove(0);
        let window = vec![b'A'; 10_000];
        let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &window) else {
            return;
        };
        let mut reads = Vec::new();
        // Left flank truncated at 200 bp (4800..5000), right flank full 1,500 bp (5030..6530).
        reads.extend(mk_pair(4_800, 180));
        for p in (5_060..6_150_i64).step_by(15) {
            reads.extend(mk_pair(p, 380));
        }
        let learned = learn_window(InsertWindowParams::DEFAULT, &reads, &locus, AssayMode::Wgs);
        assert_eq!(learned.trunc_bp, None);
        assert_eq!(learned.win, InsertWindowParams::DEFAULT.window(&locus));
        let prof =
            SampleProfile::calibrate(&reads, &locus, &ref_ctx, 2, &GenotypeConfig::default());
        assert!(prof.insert_mean > 350.0 && prof.insert_mean < 410.0);
        // HT weight with trunc_bp == None is bit-identical to 1.0 / ht_positions.
        let w = ht_weight(380, learned, Some((4_980, 5_050)));
        assert_eq!(
            w.to_bits(),
            (1.0 / ht_positions(380, learned.win, Some((4_980, 5_050)))).to_bits()
        );
    }

    /// Truncated capture window (`+-450 bp` both flanks): `learn_window` detects truncation,
    /// caps HT weights at `<= 10x`, and `splice_truncated_tail` restores a smooth monotone tail
    /// past `c_trunc` with no 20-nat cliff.
    #[test]
    fn truncated_capture_window_splices_monotone_lognormal_tail() {
        let Ok(mut loci) = parse_trgt_catalog("chr1\t5000\t5030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
        else {
            return;
        };
        let locus = loci.remove(0);
        let mut reads = Vec::new();
        for p in (4_550..4_750_i64).step_by(10) {
            reads.extend(mk_pair(p, 250));
        }
        for p in (5_060..5_220_i64).step_by(10) {
            reads.extend(mk_pair(p, 250));
        }
        let learned = learn_window(
            InsertWindowParams::DEFAULT,
            &reads,
            &locus,
            AssayMode::Capture,
        );
        assert_eq!(learned.trunc_bp, Some(430));
        assert_eq!(learned.win, (4_550, 5_480));
        let w1 = ht_weight(1, learned, Some((4_980, 5_050)));
        let wedge = ht_weight(429, learned, Some((4_980, 5_050)));
        assert!(wedge <= 10.000_1 * w1, "w1={w1} wedge={wedge}");

        let mut raw = vec![0.0_f64; 1_201];
        for (x, slot) in raw.iter_mut().enumerate().take(431).skip(200) {
            let z = (usize_to_f64(x).ln() - 400.0_f64.ln()) / 0.22;
            *slot = (-0.5 * z * z).exp() / usize_to_f64(x);
        }
        let mut pmf = raw.clone();
        splice_truncated_tail(&mut pmf, &raw, 1_200, 430);
        assert!(pmf[550] > 1e-3 * pmf[400], "cliff remained: {}", pmf[550]);
        for x in 431..1_200_usize {
            assert!(
                pmf[x + 1] <= pmf[x] + 1e-18,
                "non-monotone tail at {x}: {} -> {}",
                pmf[x],
                pmf[x + 1]
            );
        }
        let zero = LearnedWindow {
            win: (0, 1000),
            trunc_bp: None,
        };
        assert!(ht_weight(100, zero, None) > 0.0);
    }
}
