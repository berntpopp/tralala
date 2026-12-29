//! Flank depth, its duplicate-inclusive ratio, and the motif/flank `GC` coverage ratio of a locus window.

use crate::catalog::LocusSpec;
use crate::genotype::gc_dropout::GcDropoutParams;
use crate::genotype::types::{AssayMode, LocusRefContext, RawReadRecord, TechMode};
use crate::num::{u32_to_f64, u64_to_f64, usize_to_f64};

/// Kept in-repeat duplicates (markdup cannot dedupe them, `drop_duplicates`) vs deduplicated depth.
pub(super) fn dup_scale_of(
    reads: &[RawReadRecord],
    (locus, ref_ctx): (&LocusSpec, &LocusRefContext),
    (tech, assay, f99): (TechMode, AssayMode, u64),
    fd_dedup: f64,
) -> f64 {
    // Amplicon/Cas9 retain `0x400` reads everywhere, so nothing is rescaled.
    if tech.is_long_read()
        || matches!(assay, AssayMode::Amplicon | AssayMode::Cas9)
        || !reads.iter().any(RawReadRecord::is_duplicate)
    {
        return 1.0;
    }
    let primary: Vec<&RawReadRecord> = reads
        .iter()
        .filter(|r| !r.is_secondary() && !r.is_qc_fail() && !r.is_supplementary())
        .collect();
    let fd_all = compute_flank_depth_and_coverage(&primary, locus, ref_ctx, f99).1;
    (fd_all / fd_dedup).max(1.0)
}

pub(super) fn compute_flank_depth_and_coverage(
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

/// Reference tract `GC`: the tract, not `motifs[0]`, is what an expansion's fragments read
/// (`GCN` lists `GCA` first); `None` without bases.
pub(super) fn tract_gc_of(ref_ctx: &LocusRefContext) -> Option<f64> {
    gc_fraction((ref_ctx.ref_bases).get(usize::from(ref_ctx.has_pad_base)..)?)
}

/// Reference `GC` within `bp` of either end of the tract, the flank part of its anchored
/// fragments (`None` without bases).
pub(super) fn near_flank_gc_of(
    ref_ctx: &LocusRefContext,
    locus: &LocusSpec,
    bp: f64,
) -> Option<f64> {
    let w = &ref_ctx.ref_window;
    let at = |pos: u64| {
        usize::try_from(pos.saturating_sub(ref_ctx.win_start0)).map_or(w.len(), |i| i.min(w.len()))
    };
    let reach = crate::num::f64_to_u32_clamped(bp.round()) as usize;
    let (start, end) = (at(locus.start0), at(locus.end));
    let left = w.get(start.saturating_sub(reach)..start)?;
    let right = w.get(end..end.saturating_add(reach).min(w.len()))?;
    gc_fraction(&[left, right].concat())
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

pub(super) fn estimate_gc_ratio(
    depth: &[u32],
    locus: &LocusSpec,
    ref_ctx: &LocusRefContext,
    (flank_depth, gcp): (f64, &GcDropoutParams),
) -> (f64, bool, Option<f64>) {
    let Some(motif_gc) = tract_gc_of(ref_ctx).or_else(|| {
        locus
            .motifs_ref_oriented
            .first()
            .and_then(|m| gc_fraction(m))
    }) else {
        return (1.0, false, None);
    };
    // No flank depth to fit (FASTQ-baited input, short windows): nothing to call unfitted.
    if depth.len() < 200 || ref_ctx.ref_window.len() != depth.len() {
        return (1.0, false, None);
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
        return (1.0, false, None);
    }
    let flank_gc = flank_gc_sum / flank_win_cnt;
    let m_bin = gc_decile_bin(motif_gc);
    let f_bin = gc_decile_bin(flank_gc);
    let gamma_motif = bin_sum[m_bin] / bin_cnt[m_bin];
    let gamma_flank = (bin_sum[f_bin] / bin_cnt[f_bin]).max(1e-6);
    let ratio = (gamma_motif / gamma_flank).clamp(0.05, 4.0);
    let bins = (gcp.min_bin_windows, gcp.max_extrapolation_bins);
    (
        ratio,
        gc_extrapolated(&bin_cnt, m_bin, bins),
        Some(flank_gc),
    )
}

/// Whether the motif's `GC` decile lies past the deciles the flank windows fitted by more than
/// `max_bins`, unless it holds `min_windows` itself (the 3 pseudo-windows per bin are the prior).
fn gc_extrapolated(
    bin_cnt: &[f64; 11],
    m_bin: usize,
    (min_windows, max_bins): (usize, usize),
) -> bool {
    let real = |i: usize| bin_cnt[i] - 3.0;
    if real(m_bin) >= usize_to_f64(min_windows).max(1.0) {
        return false;
    }
    let seen: Vec<usize> = (0..11).filter(|&i| real(i) >= 1.0).collect();
    match (seen.first(), seen.last()) {
        (Some(&lo), Some(&hi)) => m_bin + max_bins < lo || m_bin > hi + max_bins,
        _ => false,
    }
}

#[cfg(test)]
mod tests {
    use super::gc_extrapolated;

    /// 3 pseudo-windows per decile plus `real` flank windows in the listed deciles.
    fn bins(real: &[(usize, f64)]) -> [f64; 11] {
        let mut b = [3.0; 11];
        for &(i, n) in real {
            b[i] += n;
        }
        b
    }

    #[test]
    fn motif_gc_past_the_flank_deciles_is_extrapolated() {
        // FMR1 capture: flank windows at GC 0.4..0.8, pure CGG (decile 10) two deciles out.
        let fmr1 = bins(&[(4, 2.0), (5, 4.0), (6, 5.0), (7, 1.0), (8, 2.0)]);
        assert!(gc_extrapolated(&fmr1, 10, (2, 1)));
        // DM1: CTG (decile 7) holds 9 flank windows of its own.
        assert!(!gc_extrapolated(
            &bins(&[(6, 4.0), (7, 9.0), (8, 1.0)]),
            7,
            (2, 1)
        ));
        // One decile past the flanks, or inside their range, interpolates.
        assert!(!gc_extrapolated(&bins(&[(4, 3.0), (6, 3.0)]), 7, (2, 1)));
        assert!(!gc_extrapolated(&bins(&[(4, 3.0), (6, 3.0)]), 5, (2, 1)));
        assert!(
            !gc_extrapolated(&bins(&[]), 5, (2, 1)),
            "no windows: nothing fitted"
        );
    }

    /// The reference tract sets the efficiency, not `motifs[0]`: TRGT `GCN` lists `GCA`
    /// (`GC` 0.67) first, but hg38 `TOF_TBX1`'s tract is `GC` 0.93 (sim keeps ~0.7 of its
    /// in-tract fragments); a `CAG` tract keeps 1.
    #[test]
    fn tract_efficiency_reads_the_reference_tract() -> Result<(), Box<dyn std::error::Error>> {
        let p = crate::genotype::gc_dropout::GcDropoutParams::default();
        let eff = |motifs: &str, tract: &[u8]| -> Result<f64, Box<dyn std::error::Error>> {
            let end = 2000 + tract.len();
            let bed = format!("chr22\t2000\t{end}\tID=T;MOTIFS={motifs};STRUC=(GCN)n\n");
            let locus = crate::catalog::parse_trgt_catalog(&bed)?.remove(0);
            let window = [b"ACGT".repeat(500), tract.to_vec(), b"ACGT".repeat(500)].concat();
            let ctx = crate::genotype::types::LocusRefContext::from_window(&locus, 0, &window)?;
            let gc = super::tract_gc_of(&ctx).ok_or("no tract")?;
            Ok(p.tract_efficiency_at(gc))
        };
        let tbx1 = eff("GCN", b"GCCGCCGCGGCCGCCGCCGCCGCTGCCGCAGCTGCCGCGGCCGCC")?;
        assert!((tbx1 - 0.714).abs() < 0.01, "TBX1 {tbx1}");
        assert!((eff("CAG", &b"CAG".repeat(20))? - 1.0).abs() < 1e-12);
        Ok(())
    }

    /// FASTQ-baited input (no aligned depth) or too few flank windows: no fit, so not unfitted.
    #[test]
    fn missing_flank_depth_is_not_extrapolated() -> Result<(), Box<dyn std::error::Error>> {
        let bed = "chr9\t2000\t2078\tID=C9;MOTIFS=GGGGCC;STRUC=(GGGGCC)n\n";
        let locus = crate::catalog::parse_trgt_catalog(bed)?.remove(0);
        let window = [
            b"ACGT".repeat(500),
            b"GGGGCC".repeat(13),
            b"ACGT".repeat(500),
        ]
        .concat();
        let ctx = crate::genotype::types::LocusRefContext::from_window(&locus, 0, &window)?;
        let p = crate::genotype::gc_dropout::GcDropoutParams::default();
        assert_eq!(
            super::estimate_gc_ratio(&[30; 100], &locus, &ctx, (30.0, &p)),
            (1.0, false, None)
        );
        let flat = vec![0_u32; window.len()];
        assert_eq!(
            super::estimate_gc_ratio(&flat, &locus, &ctx, (30.0, &p)),
            (1.0, false, None)
        );
        Ok(())
    }

    /// TRGT `(GCN)n` lists `GCA` (67% GC, decile 7) first while the reference tract is 93% GC
    /// (decile 9): with 50%-GC flanks, `estimate_gc_ratio` must evaluate the tract's GC decile
    /// (extrapolated) rather than `motifs_ref_oriented[0]`.
    #[test]
    fn estimate_gc_ratio_prefers_tract_gc_over_first_motif()
    -> Result<(), Box<dyn std::error::Error>> {
        let tract = b"GCCGCCGCGGCCGCCGCCGCCGCTGCCGCAGCTGCCGCGGCCGCC";
        let end = 2000 + tract.len();
        let bed = format!("chr22\t2000\t{end}\tID=T;MOTIFS=GCN;STRUC=(GCN)n\n");
        let locus = crate::catalog::parse_trgt_catalog(&bed)?.remove(0);
        // 50%-GC flanks (decile 5): decile 7 (`GCA`) is 2 away, decile 9 (tract) is 4 away.
        // Give flanks deciles 5..=6 (50% and 60% GC): decile 7 is 1 away (not extrapolated),
        // while decile 9 (tract) is 3 away (extrapolated!).
        let flank = [b"ACGT".repeat(250), b"ACGTGCACGT".repeat(100)].concat();
        let window = [flank.as_slice(), tract, flank.as_slice()].concat();
        let ctx = crate::genotype::types::LocusRefContext::from_window(&locus, 0, &window)?;
        let depth = vec![30_u32; window.len()];
        let p = crate::genotype::gc_dropout::GcDropoutParams::default();
        let (_, extrap, _) = super::estimate_gc_ratio(&depth, &locus, &ctx, (30.0, &p));
        assert!(
            extrap,
            "93%-GC tract past 50-60%-GC flanks must extrapolate"
        );
        Ok(())
    }
}
