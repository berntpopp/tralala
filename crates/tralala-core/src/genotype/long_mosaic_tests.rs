//! Haploid long-read mosaic (`#13`) 4-cell TDD matrix and `chrX`/`chrY` negative controls.

use crate::catalog::{Karyotype, LocusSpec, load_pack_json, parse_trgt_catalog};
use crate::genotype::genotype_locus;
use crate::genotype::types::{
    AssayMode, GenotypeConfig, LocusCall, LocusRefContext, RawReadRecord, TechMode,
};
use crate::rng::RngStream;

struct HaploidWin {
    locus: LocusSpec,
    ref_ctx: LocusRefContext,
    left: Vec<u8>,
    right: Vec<u8>,
}

fn rand_flank(len: usize, seed: u64) -> Vec<u8> {
    let mut rng = RngStream::new(seed, "HAP_FLANK");
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

fn fmr1_win() -> Result<HaploidWin, String> {
    let path = format!(
        "{}/../../packs/FXS_FMR1/pack.json",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    let mut locus = load_pack_json(&text, "hg38").map_err(|e| e.to_string())?;
    let ref_rep = b"CGG".repeat(30);
    let left = rand_flank(3_000, 13_001);
    let right = rand_flank(3_000, 13_002);
    (locus.start0, locus.end) = (3_000, 3_000 + u64::try_from(ref_rep.len()).unwrap_or(0));
    let win = [left.as_slice(), &ref_rep, &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &win).map_err(|e| e.to_string())?;
    Ok(HaploidWin {
        locus,
        ref_ctx,
        left,
        right,
    })
}

fn span_read(win: &HaploidWin, name: &str, rep: &[u8], hp: Option<u8>) -> RawReadRecord {
    let fl = 1_200_usize;
    let seq = [&win.left[win.left.len() - fl..], rep, &win.right[..fl]].concat();
    let ref_bp = usize::try_from(win.locus.ref_len_bp()).unwrap_or(0);
    let mut cigar = vec![u32::try_from(fl).unwrap_or(1_200) << 4];
    if rep.len() >= ref_bp {
        cigar.push(u32::try_from(ref_bp).unwrap_or(0) << 4);
        let ins = rep.len() - ref_bp;
        if ins > 0 {
            cigar.push((u32::try_from(ins).unwrap_or(0) << 4) | 1);
        }
    } else {
        cigar.push(u32::try_from(rep.len()).unwrap_or(0) << 4);
        cigar.push((u32::try_from(ref_bp - rep.len()).unwrap_or(0) << 4) | 2);
    }
    cigar.push(u32::try_from(fl).unwrap_or(1_200) << 4);
    RawReadRecord {
        qname: name.as_bytes().to_vec(),
        qual: vec![35; seq.len()],
        seq,
        pos0: i64::try_from(win.locus.start0).unwrap_or(3_000) - 1_200,
        end0: i64::try_from(win.locus.end).unwrap_or(3_090) + 1_200,
        mapq: 60,
        next_ref_id: -1,
        next_pos0: -1,
        rq: Some(0.999),
        hp,
        cigar_ops: cigar,
        ..RawReadRecord::default()
    }
}

fn cens_read(win: &HaploidWin, name: &str, tail: &[u8]) -> RawReadRecord {
    let fl = 800_usize;
    let seq = [&win.left[win.left.len() - fl..], tail].concat();
    let clip = u32::try_from(tail.len()).unwrap_or(0);
    let start = i64::try_from(win.locus.start0).unwrap_or(3_000);
    RawReadRecord {
        qname: name.as_bytes().to_vec(),
        qual: vec![28; seq.len()],
        seq,
        pos0: start - 800,
        end0: start,
        mapq: 60,
        next_ref_id: -1,
        next_pos0: -1,
        rq: Some(0.99),
        trail_soft_clip: clip,
        cigar_ops: vec![800_u32 << 4, (clip << 4) | 4],
        ..RawReadRecord::default()
    }
}

fn male_cfg(tech: TechMode) -> GenotypeConfig {
    GenotypeConfig {
        tech,
        assay: AssayMode::Wgs,
        sex: Karyotype::Xy,
        ..GenotypeConfig::default()
    }
}

fn call_fmr1(
    spanning: &[(usize, usize, Option<u8>)],
    censored: &[(usize, usize)],
    tech: TechMode,
) -> Result<LocusCall, String> {
    let win = fmr1_win()?;
    let mut reads = Vec::new();
    for &(units, count, hp) in spanning {
        let rep = b"CGG".repeat(units);
        for _ in 0..count {
            let name = format!("s{}", reads.len());
            reads.push(span_read(&win, &name, &rep, hp));
        }
    }
    for &(units, count) in censored {
        let tail = b"CGG".repeat(units);
        for _ in 0..count {
            let name = format!("c{}", reads.len());
            reads.push(cens_read(&win, &name, &tail));
        }
    }
    Ok(genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &reads,
        &male_cfg(tech),
        None,
    ))
}

fn has_flag(call: &LocusCall, flag: &str) -> bool {
    call.str_flags.iter().any(|f| f == flag)
}

fn assert_frac(call: &LocusCall, want: f64) {
    assert_eq!(call.mosaic_frac.len(), 1, "{:?}", call.mosaic_frac);
    assert!(
        (call.mosaic_frac[0] - want).abs() < 1e-3,
        "got {}, want {want}",
        call.mosaic_frac[0]
    );
}

/// Cell 1 (`20x260u + 5x30u`): P0 `flag_left_out` must NOT clobber `affected` to `inconclusive`.
#[test]
fn haploid_cell1_spanned_pathogenic_major_normal_minor_stays_affected() -> Result<(), String> {
    let call = call_fmr1(&[(260, 20, None), (30, 5, None)], &[], TechMode::HiFi)?;
    assert_eq!(call.ploidy, 1);
    assert_eq!(call.alleles.len(), 1);
    assert_eq!(call.alleles[0].repcn, 260);
    assert_eq!(call.str_zyg.as_deref(), Some("affected"));
    assert!(!call.low_support, "must not clobber to LowSupport");
    assert!(call.gq >= 30, "GQ crushed to {}", call.gq);
    assert_eq!(call.mosaic_repcn, vec![30]);
    assert_frac(&call, 0.2);
    assert!(has_flag(&call, "MOSAIC_NORMAL"), "{:?}", call.str_flags);
    assert!(
        !has_flag(&call, "MOSAIC_PATHOGENIC"),
        "{:?}",
        call.str_flags
    );
    assert!(
        !has_flag(&call, "SECOND_ALLELE_SUSPECT"),
        "{:?}",
        call.str_flags
    );
    Ok(())
}

/// Cell 2 (`20x30u + 5x260u`): normal majority with spanned pathogenic minority -> `MOSAIC_PATHOGENIC`.
#[test]
fn haploid_cell2_spanned_normal_major_pathogenic_minor_flags_mosaic_pathogenic()
-> Result<(), String> {
    let call = call_fmr1(&[(30, 20, None), (260, 5, None)], &[], TechMode::HiFi)?;
    assert_eq!(call.alleles.len(), 1);
    assert_eq!(call.alleles[0].repcn, 30);
    assert_eq!(call.str_zyg.as_deref(), Some("inconclusive"));
    assert!(!call.low_support);
    assert_eq!(call.mosaic_repcn, vec![260]);
    assert_frac(&call, 0.2);
    assert!(has_flag(&call, "MOSAIC_PATHOGENIC"), "{:?}", call.str_flags);
    Ok(())
}

/// Cell 3 (`12x30u + 3x>400u`): majority-spanned orientation with rescued censored expansion.
#[test]
fn haploid_cell3_majority_spanned_with_censored_expansion_records_mosaic() -> Result<(), String> {
    for tech in [TechMode::HiFi, TechMode::Ont] {
        let call = call_fmr1(&[(30, 12, None)], &[(420, 3)], tech)?;
        assert_eq!(call.alleles.len(), 1);
        assert!(
            call.alleles[0].repcn >= 400,
            "got {}",
            call.alleles[0].repcn
        );
        assert_eq!(call.str_zyg.as_deref(), Some("affected"));
        assert!(!call.low_support);
        assert_eq!(call.mosaic_repcn, vec![30]);
        assert_frac(&call, 0.8);
        assert!(has_flag(&call, "MOSAIC_NORMAL"), "{:?}", call.str_flags);
        assert!(has_flag(&call, "LOWER_BOUND_SIZE"), "{:?}", call.str_flags);
        assert!(
            !has_flag(&call, "MOSAIC_PATHOGENIC"),
            "{:?}",
            call.str_flags
        );
    }
    Ok(())
}

/// Cell 4 (`3x80u + 12x>400u`): majority-censored orientation with shorter premutation spanners.
#[test]
fn haploid_cell4_majority_censored_with_premutation_spanners_records_mosaic() -> Result<(), String>
{
    for tech in [TechMode::HiFi, TechMode::Ont] {
        let call = call_fmr1(&[(80, 3, None)], &[(420, 12)], tech)?;
        assert_eq!(call.alleles.len(), 1);
        assert!(
            call.alleles[0].repcn >= 400,
            "got {}",
            call.alleles[0].repcn
        );
        assert_eq!(call.str_zyg.as_deref(), Some("affected"));
        assert!(!call.low_support);
        assert_eq!(call.mosaic_repcn, vec![80]);
        assert_frac(&call, 0.2);
        assert!(
            has_flag(&call, "MOSAIC_PREMUTATION"),
            "{:?}",
            call.str_flags
        );
        assert!(has_flag(&call, "LOWER_BOUND_SIZE"), "{:?}", call.str_flags);
        assert!(
            !has_flag(&call, "MOSAIC_PATHOGENIC"),
            "{:?}",
            call.str_flags
        );
    }
    Ok(())
}

/// Censored pathogenic minority below the 20% rescue share (`12x30u + 2x>400u`) still emits
/// `MOSAIC_PATHOGENIC` and upgrades `unaffected` to `inconclusive`.
#[test]
fn haploid_subthreshold_censored_expansion_emits_mosaic_pathogenic() -> Result<(), String> {
    let call = call_fmr1(&[(30, 12, None)], &[(420, 2)], TechMode::HiFi)?;
    assert_eq!(call.alleles[0].repcn, 30);
    assert_eq!(call.str_zyg.as_deref(), Some("inconclusive"));
    assert_eq!(call.mosaic_repcn.len(), 1);
    assert!(call.mosaic_repcn[0] >= 400, "got {:?}", call.mosaic_repcn);
    assert_frac(&call, 2.0 / 14.0);
    assert!(has_flag(&call, "MOSAIC_PATHOGENIC"), "{:?}", call.str_flags);
    Ok(())
}

/// Negative controls on haploid `chrX`/`chrY`: clean loci, 1 stray read (even haplotagged),
/// and 2-unit stutter must emit zero mosaic components.
#[test]
fn haploid_chrx_and_chry_negative_controls_emit_zero_false_mosaics() -> Result<(), String> {
    // Clean chrX, 1 stray read (even with stray HP tag), stutter, and 1 stray spanner + 10 censored.
    for (span, cens, want_zyg) in [
        (&[(30, 15, None)][..], &[][..], "unaffected"),
        (
            &[(30, 14, Some(1)), (260, 1, Some(2))][..],
            &[][..],
            "unaffected",
        ),
        (&[(30, 18, None), (32, 2, None)][..], &[][..], "unaffected"),
        (&[(30, 1, None)][..], &[(420, 10)][..], "affected"),
    ] {
        let call = call_fmr1(span, cens, TechMode::HiFi)?;
        assert!(call.mosaic_repcn.is_empty(), "{:?}", call.mosaic_repcn);
        assert!(call.mosaic_frac.is_empty(), "{:?}", call.mosaic_frac);
        assert_eq!(call.str_zyg.as_deref(), Some(want_zyg));
    }
    // Non-clinical chrY catalog locus with clean reads + 1 stray read.
    let mut locus = parse_trgt_catalog("chrY\t3000\t3080\tID=Y_STR;MOTIFS=AGAT;STRUC=(AGAT)n\n")
        .map_err(|e| e.to_string())?
        .remove(0);
    let rep = b"AGAT".repeat(20);
    let (left, right) = (rand_flank(3_000, 13_003), rand_flank(3_000, 13_004));
    (locus.start0, locus.end) = (3_000, 3_000 + u64::try_from(rep.len()).unwrap_or(0));
    let win_seq = [left.as_slice(), &rep, &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &win_seq).map_err(|e| e.to_string())?;
    let win = HaploidWin {
        locus,
        ref_ctx,
        left,
        right,
    };
    let mut reads: Vec<RawReadRecord> = (0..15)
        .map(|i| span_read(&win, &format!("y{i}"), &rep, None))
        .collect();
    reads.push(span_read(&win, "ystray", &b"AGAT".repeat(35), None));
    let call = genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &reads,
        &male_cfg(TechMode::HiFi),
        None,
    );
    assert_eq!(call.ploidy, 1);
    assert_eq!(call.alleles[0].repcn, 20);
    assert!(call.mosaic_repcn.is_empty(), "{:?}", call.mosaic_repcn);
    assert!(call.mosaic_frac.is_empty(), "{:?}", call.mosaic_frac);
    Ok(())
}
