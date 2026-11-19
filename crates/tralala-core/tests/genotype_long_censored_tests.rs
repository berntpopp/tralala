//! Long-read right-censored rescue: expansions that no read spans, versus spanning clusters.

use tralala_core::catalog::{Karyotype, parse_trgt_catalog};
use tralala_core::genotype::{GenotypeConfig, RawReadRecord, TechMode, genotype_locus};

#[path = "long_common.rs"]
mod long_common;
use long_common::*;

#[test]
fn right_censored_long_read_rescue_calls_expanded_allele() -> TestResult {
    let specs = parse_trgt_catalog("chr9\t3000\t3060\tID=C9_LR;MOTIFS=GGGGCC;STRUC=(GGGGCC)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"GGGGCC".repeat(10), 3_333)?;
    let mut reads = Vec::new();
    for i in 0..12 {
        reads.push(make_spanning_long_read(
            format!("sp10_{i}").as_bytes(),
            &win,
            &b"GGGGCC".repeat(10),
            None,
            (0.995, 30),
        ));
    }

    for i in 0..8 {
        let left_len = 800_usize;
        let tail = b"GGGGCC".repeat(100);
        let mut seq = win.left_flank[win.left_flank.len() - left_len..].to_vec();
        seq.extend_from_slice(&tail);
        let pos0 = i64::try_from(win.locus.start0)? - 800;
        let end0 = i64::try_from(win.locus.start0)?;
        reads.push(RawReadRecord {
            qname: format!("cens_{i}").into_bytes(),
            qual: vec![28; seq.len()],
            seq,
            ref_id: 0,
            pos0,
            end0,
            mapq: 60,
            flag: 0,
            next_ref_id: -1,
            next_pos0: -1,
            tlen: 0,
            rq: Some(0.99),
            trail_soft_clip: 600,
            cigar_ops: vec![(800_u32 << 4), (600_u32 << 4) | 4],
            ..RawReadRecord::default()
        });
    }

    let cfg = GenotypeConfig {
        tech: TechMode::Ont,
        ..GenotypeConfig::default()
    };
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    assert_eq!(call.alleles[0].repcn, 10);
    assert!(
        call.str_flags.iter().any(|f| f == "LOWER_BOUND_SIZE"),
        "censored-only size is flagged: {:?}",
        call.str_flags
    );
    assert!(
        call.alleles[1].repcn >= 100,
        "expected rescued expansion >= 100 units, got {}",
        call.alleles[1].repcn
    );
    assert!(call.read_counts.censored_long >= 8);
    Ok(())
}

#[test]
fn haploid_censored_full_mutation_beats_single_short_spanning_read() -> TestResult {
    let specs = parse_trgt_catalog("chrX\t3000\t3090\tID=FMR1_LR;MOTIFS=CGG;STRUC=(CGG)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"CGG".repeat(30), 4_242)?;
    let normal = b"CGG".repeat(30);
    let cfg = GenotypeConfig {
        tech: TechMode::Ont,
        sex: Karyotype::Xy,
        ..GenotypeConfig::default()
    };

    // Male full mutation: one short (mosaic or misanchored) spanning read, ten censored expansions.
    let mut reads = vec![make_spanning_long_read(
        b"sp30",
        &win,
        &normal,
        None,
        (0.995, 30),
    )];
    for i in 0..10 {
        reads.push(censored_long_read(
            &win,
            &format!("cens_{i}"),
            &b"CGG".repeat(300),
        )?);
    }
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    assert_eq!(call.alleles.len(), 1);
    assert!(call.alleles[0].repcn > 200, "got {}", call.alleles[0].repcn);

    // Negative control: one stray censored read must not override 20 normal spanning reads.
    let mut reads: Vec<RawReadRecord> = (0..20)
        .map(|i| {
            make_spanning_long_read(format!("n{i}").as_bytes(), &win, &normal, None, (0.995, 30))
        })
        .collect();
    reads.push(censored_long_read(&win, "stray", &b"CGG".repeat(300))?);
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    assert_eq!(call.alleles[0].repcn, 30);
    Ok(())
}

#[test]
fn censored_expansion_replaces_minor_stutter_cluster_of_a_het() -> TestResult {
    // Issue #20: 20 reads at 35, 6 stutter-like reads at 30 and 8 reads ending 100 units in.
    // No spanning allele explains the censored reads, so the minor cluster yields to them.
    let specs = parse_trgt_catalog("chr4\t3000\t3105\tID=FGF_LR;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"CAG".repeat(35), 7_272)?;
    let mut reads = deep_spanning_reads(&win, 20, 35);
    for i in 0..6 {
        let name = format!("st_{i}");
        let seq = b"CAG".repeat(30);
        reads.push(make_spanning_long_read(
            name.as_bytes(),
            &win,
            &seq,
            None,
            (0.999, 35),
        ));
    }
    for i in 0..8 {
        reads.push(censored_long_read(
            &win,
            &format!("c{i}"),
            &b"CAG".repeat(100),
        )?);
    }
    let cfg = GenotypeConfig {
        tech: TechMode::HiFi,
        ..GenotypeConfig::default()
    };
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    let got: Vec<u32> = call.alleles.iter().map(|a| a.repcn).collect();
    assert!(got[0] == 35 && got[1] >= 100, "got {got:?}");
    Ok(())
}

#[test]
fn spanning_expansion_minor_cluster_is_not_replaced_by_censored_reads() -> TestResult {
    // lr2n native HiFi very_long (EPM1 3/417, FRA2A 8/1667, ...): the expansion is spanned by
    // fewer reads than the normal allele, so it is the *minor* cluster. Censored reads that
    // overshoot it (misanchored far flanks) must not replace a directly measured allele: it0/L7
    // called 3/417, fd37990 called 3/594 (GQ 1). Only a shorter, stutter-like minor yields (#20).
    let specs = parse_trgt_catalog("chr4\t3000\t3030\tID=VL_LR;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"CAG".repeat(10), 7_272)?;
    let mut reads = deep_spanning_reads(&win, 20, 10);
    for i in 0..6 {
        let name = format!("exp_{i}");
        let seq = b"CAG".repeat(200);
        reads.push(make_spanning_long_read(
            name.as_bytes(),
            &win,
            &seq,
            None,
            (0.999, 10),
        ));
    }
    for i in 0..8 {
        reads.push(censored_long_read(
            &win,
            &format!("c{i}"),
            &b"CAG".repeat(240),
        )?);
    }
    let cfg = GenotypeConfig {
        tech: TechMode::HiFi,
        ..GenotypeConfig::default()
    };
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    let got: Vec<u32> = call.alleles.iter().map(|a| a.repcn).collect();
    assert_eq!(got, vec![10, 200], "got {got:?}");
    Ok(())
}
