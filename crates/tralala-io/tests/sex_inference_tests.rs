//! `--sex auto` index-count karyotype inference on WGS-like vs targeted (panel/WES) coverage (#39).

use tralala_core::catalog::{Karyotype, LocusSpec, SexInferenceParams, parse_trgt_catalog};
use tralala_core::genotype::{RawReadRecord, ReadBag};
use tralala_io::IoError;
use tralala_io::bai::{BAI_PSEUDO_BIN, BamIndex};
use tralala_io::bam::{BamContig, BamHeader, encode_bam_header};
use tralala_io::harvest::{
    infer_sex_from_index_with_status, infer_sex_from_locus_depth, sex_index_counts,
};

/// `GRCh38` primary autosome lengths, `chr1..chr22`.
const HG38_AUTOSOMES: [u64; 22] = [
    248_956_422,
    242_193_529,
    198_295_559,
    190_214_555,
    181_538_259,
    170_805_979,
    159_345_973,
    145_138_636,
    138_394_717,
    133_797_422,
    135_086_622,
    133_275_309,
    114_364_328,
    107_043_718,
    101_991_189,
    90_338_345,
    83_257_441,
    80_373_285,
    58_617_616,
    64_444_167,
    46_709_983,
    50_818_468,
];
const HG38_X: u64 = 156_040_895;
const HG38_Y: u64 = 57_227_415;

/// Header and `.bai` over `(name, len, mapped_reads)` contigs.
fn index_of(contigs: &[(String, u64, u64)]) -> Result<(BamHeader, BamIndex), IoError> {
    let mut bai = Vec::new();
    bai.extend_from_slice(b"BAI\x01");
    bai.extend_from_slice(&i32::try_from(contigs.len()).unwrap_or(0).to_le_bytes());
    for &(_, _, mapped) in contigs {
        bai.extend_from_slice(&1_i32.to_le_bytes());
        bai.extend_from_slice(&BAI_PSEUDO_BIN.to_le_bytes());
        bai.extend_from_slice(&2_i32.to_le_bytes());
        bai.extend_from_slice(&0_u64.to_le_bytes());
        bai.extend_from_slice(&100_u64.to_le_bytes());
        bai.extend_from_slice(&mapped.to_le_bytes());
        bai.extend_from_slice(&0_u64.to_le_bytes());
        bai.extend_from_slice(&0_i32.to_le_bytes());
    }
    let idx = BamIndex::from_bai_reader(std::io::Cursor::new(bai))?;
    let named: Vec<BamContig> = contigs
        .iter()
        .map(|(name, len, _)| BamContig {
            name: name.clone(),
            len: *len,
        })
        .collect();
    let mut hdr_buf = Vec::new();
    encode_bam_header(&mut hdr_buf, "@HD\tVN:1.6\n", &named)?;
    let hdr = BamHeader::read_from(&mut std::io::Cursor::new(hdr_buf))?;
    Ok((hdr, idx))
}

/// Index-based inference over `(name, len, mapped_reads)` contigs, default thresholds.
fn infer(contigs: &[(String, u64, u64)]) -> Result<(Karyotype, bool), IoError> {
    let (hdr, idx) = index_of(contigs)?;
    Ok(infer_sex_from_index_with_status(&hdr, &idx))
}

/// `chr1..22` reads from `per_auto(i, len)`, then `chrX`/`chrY` read counts.
fn genome(per_auto: impl Fn(usize, u64) -> u64, x: u64, y: u64) -> Vec<(String, u64, u64)> {
    let mut c: Vec<(String, u64, u64)> = HG38_AUTOSOMES
        .iter()
        .enumerate()
        .map(|(i, &len)| (format!("chr{}", i + 1), len, per_auto(i, len)))
        .collect();
    c.push(("chrX".to_owned(), HG38_X, x));
    c.push(("chrY".to_owned(), HG38_Y, y));
    c
}

#[test]
fn uniform_wgs_index_counts_infer_xy_and_xx() -> Result<(), IoError> {
    // ~0.01 reads/bp (1x of 100 bp reads) on every autosome.
    let male = genome(
        |_, len| len.div_euclid(100),
        HG38_X.div_euclid(200),
        HG38_Y.div_euclid(400),
    );
    assert_eq!(infer(&male)?, (Karyotype::Xy, false));
    let female = genome(|_, len| len.div_euclid(100), HG38_X.div_euclid(100), 0);
    assert_eq!(infer(&female)?, (Karyotype::Xx, false));
    Ok(())
}

#[test]
fn female_targeted_panel_falls_back_instead_of_xxx_or_x0() -> Result<(), IoError> {
    // 60-locus panel, ~8.3k reads per locus: 3 loci on chr1..12, 2 on chr13..22.
    let per_locus = 500_000_u64.div_euclid(60);
    let panel = |x_loci: u64| {
        genome(
            |i, _| if i < 12 { 3 } else { 2 } * per_locus,
            x_loci * per_locus,
            0,
        )
    };
    assert_eq!(infer(&panel(4))?, (Karyotype::Xx, true));
    assert_eq!(infer(&panel(2))?, (Karyotype::Xx, true));
    Ok(())
}

#[test]
fn a_missing_autosome_is_not_wgs_and_falls_back() -> Result<(), IoError> {
    let mut wes = genome(
        |_, len| len.div_euclid(100),
        HG38_X.div_euclid(200),
        HG38_Y.div_euclid(400),
    );
    wes[20].2 = 0;
    assert_eq!(infer(&wes)?, (Karyotype::Xx, true));
    Ok(())
}

#[test]
fn sex_params_reach_index_count_inference() -> Result<(), IoError> {
    let male = genome(
        |_, len| len.div_euclid(100),
        HG38_X.div_euclid(200),
        HG38_Y.div_euclid(400),
    );
    let (hdr, idx) = index_of(&male)?;
    let counts = sex_index_counts(&hdr, &idx);
    assert_eq!(
        counts.infer(&SexInferenceParams::default()),
        (Karyotype::Xy, false)
    );
    let strict = SexInferenceParams {
        min_autosome_reads: u64::MAX,
        ..SexInferenceParams::default()
    };
    assert_eq!(counts.infer(&strict), (Karyotype::Xx, true));
    Ok(())
}

#[test]
fn uneven_wgs_with_trisomy_21_still_infers_xy() -> Result<(), IoError> {
    // Real WGS: chr22 (GC-rich) at 0.77x the mean, chr21 trisomic (1.5x) at 0.86x, so the
    // densities span 1.29 / 0.77 = 1.68; a ratio cap below that would fall back to XX.
    let male = genome(
        |i, len| {
            let d = len.div_euclid(100);
            match i {
                20 => (d * 129).div_euclid(100),
                21 => (d * 77).div_euclid(100),
                _ => d,
            }
        },
        HG38_X.div_euclid(200),
        HG38_Y.div_euclid(400),
    );
    assert_eq!(infer(&male)?, (Karyotype::Xy, false));
    Ok(())
}

#[test]
fn index_counts_report_x_and_y_density_over_autosomes() -> Result<(), IoError> {
    let male = genome(
        |_, len| len.div_euclid(100),
        HG38_X.div_euclid(200),
        HG38_Y.div_euclid(400),
    );
    let (hdr, idx) = index_of(&male)?;
    let (x, y) = sex_index_counts(&hdr, &idx)
        .auto_ratios()
        .ok_or_else(|| IoError::InvalidIndex("no autosome reads".to_owned()))?;
    assert!((x - 0.5).abs() < 1e-3 && (y - 0.25).abs() < 1e-3, "{x} {y}");
    let empty = genome(|_, _| 0, 0, 0);
    let (hdr, idx) = index_of(&empty)?;
    assert_eq!(sex_index_counts(&hdr, &idx).auto_ratios(), None);
    Ok(())
}

/// Panel-like loci (#76): `n_auto` on `chr1..` and `n_x` on non-PAR `chrX`, each with
/// `depth(is_x)` primary reads over its flanks.
fn panel_loci(
    n_auto: usize,
    n_x: usize,
    depth: impl Fn(bool) -> usize,
) -> Result<(Vec<LocusSpec>, Vec<ReadBag>), String> {
    let auto = (0..n_auto).map(|i| {
        let c = i + 1;
        format!("chr{c}\t1000000\t1000030\tID=A{i};MOTIFS=CAG;STRUC=(CAG)n\n")
    });
    let x = (0..n_x).map(|i| {
        let (s, e) = (20_000_000 + i * 1_000_000, 20_000_030 + i * 1_000_000);
        format!("chrX\t{s}\t{e}\tID=X{i};MOTIFS=CGG;STRUC=(CGG)n\n")
    });
    let cat: String = auto.chain(x).collect();
    let loci = parse_trgt_catalog(&cat).map_err(|e| e.to_string())?;
    let bags = loci
        .iter()
        .map(|l| {
            let reads: Vec<RawReadRecord> = (0..depth(l.chrom == "chrX"))
                .map(|k| RawReadRecord {
                    qname: format!("r{k}").into_bytes(),
                    pos0: i64::try_from(l.start0).unwrap_or(0) - 500,
                    end0: i64::try_from(l.end).unwrap_or(0) + 500,
                    ..RawReadRecord::default()
                })
                .collect();
            ReadBag::from(reads)
        })
        .collect();
    Ok((loci, bags))
}

#[test]
fn panel_locus_depth_infers_xy_at_half_x_depth_and_xx_at_equal_depth() -> Result<(), String> {
    let p = SexInferenceParams::default();
    let (loci, bags) = panel_loci(12, 4, |x| if x { 20 } else { 40 })?;
    let (k, ratio) = infer_sex_from_locus_depth(&loci, &bags, &p).ok_or("no inference")?;
    assert_eq!(k, Karyotype::Xy);
    assert!((ratio - 0.5).abs() < 1e-9, "{ratio}");
    let (loci, bags) = panel_loci(12, 4, |_| 40)?;
    let (k, ratio) = infer_sex_from_locus_depth(&loci, &bags, &p).ok_or("no inference")?;
    assert_eq!(k, Karyotype::Xx);
    assert!((ratio - 1.0).abs() < 1e-9, "{ratio}");
    Ok(())
}

/// Reads the sequencer failed (`0x200`) or that repeat another (`0x400`) are no depth: 20 of
/// each on every `chrX` locus would read `XY` as `XX`.
#[test]
fn qc_fail_and_duplicate_reads_add_no_locus_depth() -> Result<(), String> {
    let p = SexInferenceParams::default();
    let (loci, mut bags) = panel_loci(12, 4, |x| if x { 20 } else { 40 })?;
    for (l, bag) in loci.iter().zip(&mut bags).filter(|b| b.0.chrom == "chrX") {
        for flag in [0x200, 0x400] {
            for r in bag.to_records().into_iter().take(20) {
                bag.push(RawReadRecord { flag, ..r });
            }
        }
        assert_eq!(bag.len(), 60, "{}", l.id);
    }
    let (k, ratio) = infer_sex_from_locus_depth(&loci, &bags, &p).ok_or("no inference")?;
    assert_eq!(k, Karyotype::Xy);
    assert!((ratio - 0.5).abs() < 1e-9, "{ratio}");
    Ok(())
}

#[test]
fn too_few_panel_loci_keep_the_xx_fallback() -> Result<(), String> {
    let p = SexInferenceParams::default();
    let half_x = |x| if x { 20 } else { 40 };
    let (loci, bags) = panel_loci(12, 2, half_x)?;
    assert_eq!(infer_sex_from_locus_depth(&loci, &bags, &p), None);
    let (loci, bags) = panel_loci(9, 4, half_x)?;
    assert_eq!(infer_sex_from_locus_depth(&loci, &bags, &p), None);
    // Loci without reads do not count towards the minimum.
    let (loci, bags) = panel_loci(12, 4, |x| if x { 0 } else { 40 })?;
    assert_eq!(infer_sex_from_locus_depth(&loci, &bags, &p), None);
    Ok(())
}

#[test]
fn locus_depth_ratio_threshold_is_a_checked_param() {
    let p = SexInferenceParams::default();
    assert!((p.max_xy_locus_depth_ratio - 0.75).abs() < 1e-12);
    assert!(p.rules().iter().all(|r| r.1));
    let bad = SexInferenceParams {
        max_xy_locus_depth_ratio: 1.5,
        ..p
    };
    assert!(!bad.rules().iter().all(|r| r.1));
}
