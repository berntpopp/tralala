//! Long-read right-censored rescue: expansions that no read spans, versus spanning clusters.

use tralala_core::catalog::{Karyotype, parse_trgt_catalog};
use tralala_core::genotype::{GenotypeConfig, RawReadRecord, TechMode, genotype_locus};
use tralala_core::rng::RngStream;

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

/// A tail where a read of a length-biased `U[1000, 5000]` bp sample ends inside an allele of
/// `allele_bp`: whole `GGGGCC` units, at least 150 bp, never past the allele (no read spans).
fn censored_tail(rng: &mut RngStream, allele_bp: u64) -> Vec<u8> {
    loop {
        let len = 1_000 + rng.below(4_001);
        let rest = rng.below(len);
        if rng.below(5_000) < len && (150..allele_bp).contains(&rest) {
            return b"GGGGCC".repeat(usize::try_from(rest.div_euclid(6)).unwrap_or(25));
        }
    }
}

/// `(REPCN, REPCI)` of a C9orf72 het's expanded allele (10 units spanned) seen only by four
/// censored reads.
fn censored_only_c9_expansion(
    rng: &mut RngStream,
    cfg: &GenotypeConfig,
    units: u32,
) -> TestResult<(u32, u32, u32)> {
    let specs = parse_trgt_catalog("chr9\t3000\t3060\tID=C9_LR;MOTIFS=GGGGCC;STRUC=(GGGGCC)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"GGGGCC".repeat(10), 3_333)?;
    let normal = b"GGGGCC".repeat(10);
    let mut reads: Vec<RawReadRecord> = (0..12)
        .map(|i| {
            let name = format!("sp_{i}");
            make_spanning_long_read(name.as_bytes(), &win, &normal, None, (0.995, 30))
        })
        .collect();
    for i in 0..4 {
        let tail = censored_tail(rng, u64::from(units) * 6);
        reads.push(censored_long_read(&win, &format!("cens_{i}"), &tail)?);
    }
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, cfg, None);
    let a = call
        .alleles
        .iter()
        .max_by_key(|a| a.repcn)
        .ok_or("no allele")?;
    Ok((a.repcn, a.ci_lo, a.ci_hi))
}

/// Mean relative size error, `REPCI` hits and calls above the truth over `reps` simulated
/// 300-unit expansions.
fn censored_size_error(cfg: &GenotypeConfig, reps: u32) -> TestResult<(f64, u32, u32)> {
    let truth = 300_u32;
    let mut rng = RngStream::new(0x12E, "CENSORED_TAILS");
    let (mut rel_err, mut covered, mut above) = (0.0_f64, 0_u32, 0_u32);
    for _ in 0..reps {
        let (repcn, lo, hi) = censored_only_c9_expansion(&mut rng, cfg, truth)?;
        rel_err += (f64::from(repcn) - f64::from(truth)) / f64::from(truth) / f64::from(reps);
        covered += u32::from((lo..=hi).contains(&truth));
        above += u32::from(repcn > truth);
    }
    Ok((rel_err, covered, above))
}

/// ws-19 (was ws-12e): a censored-only allele (`LOWER_BOUND_SIZE`) is sized at what the reads
/// show, its longest tail: never above the truth, ~20 % short with four reads. The `gap_scale`
/// extrapolation past that tail only widens `REPCI`, which still holds the truth.
#[test]
fn censored_only_expansion_is_its_longest_tail_and_repci_holds_the_truth() -> TestResult {
    let cfg = GenotypeConfig {
        tech: TechMode::Ont,
        ..GenotypeConfig::default()
    };
    let reps = 24;
    let (rel_err, covered, above) = censored_size_error(&cfg, reps)?;
    assert_eq!(above, 0, "REPCN above the truth in {above}/{reps}");
    assert!(rel_err < -0.1, "mean relative size error {rel_err:+.3}");
    assert!(
        covered * 10 >= reps * 9,
        "REPCI holds the truth in {covered}/{reps}"
    );
    // `gap_scale` leaves the size alone.
    let mut old = cfg;
    old.short_model.long_censored.gap_scale = 0.0;
    let (old_err, _, _) = censored_size_error(&old, reps)?;
    assert!((old_err - rel_err).abs() < 1e-12, "{old_err} vs {rel_err}");
    Ok(())
}

/// ws-18 (ONT C9, somatic spread): 11 normal spanning reads, one spanning read of a 400-unit
/// expansion and eight reads ending 600 units in. The lone expanded spanner is too few for a
/// phase cluster; it must count for the censored expansion (its `ALLR`/`SD`), not widen the
/// normal allele's spread to 400 units.
#[test]
fn lone_expanded_spanner_supports_the_censored_expansion_not_the_normal_allele() -> TestResult {
    let specs = parse_trgt_catalog("chr9\t3000\t3060\tID=C9_LR;MOTIFS=GGGGCC;STRUC=(GGGGCC)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"GGGGCC".repeat(10), 3_333)?;
    let mut reads: Vec<RawReadRecord> = (0..12)
        .map(|i| {
            let units = if i == 0 { 400 } else { 10 };
            let rep = b"GGGGCC".repeat(units);
            make_spanning_long_read(format!("sp_{i}").as_bytes(), &win, &rep, None, (0.995, 30))
        })
        .collect();
    for i in 0..8 {
        let tail = b"GGGGCC".repeat(600);
        reads.push(censored_long_read(&win, &format!("cens_{i}"), &tail)?);
    }
    let cfg = GenotypeConfig {
        tech: TechMode::Ont,
        ..GenotypeConfig::default()
    };
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    let spread = |i: usize| call.alleles[i].spread.map(|s| (s.min, s.max, s.support));
    assert_eq!(call.alleles[0].repcn, 10);
    assert_eq!(spread(0), Some((10, 10, 11)), "normal allele");
    assert!(
        call.alleles[1].repcn >= 600,
        "got {}",
        call.alleles[1].repcn
    );
    assert_eq!(spread(1), Some((400, 400, 1)), "expansion");
    let flags = &call.str_flags;
    assert!(flags.iter().any(|f| f == "LOWER_BOUND_SIZE"), "{flags:?}");
    assert!(
        !flags.iter().any(|f| f == "SINGLE_READ_ALLELE"),
        "{flags:?}"
    );
    Ok(())
}

/// `tail` (nearest the repeat's far end last), then 1,600 bp of right flank, aligned from the
/// locus end on: the mirror of [`censored_long_read`].
fn left_clipped_read(win: &SynthLongWindow, name: &str, tail: &[u8]) -> TestResult<RawReadRecord> {
    let seq = [tail, &win.right_flank[..1_600]].concat();
    let clip = u32::try_from(tail.len())?;
    let pos0 = i64::try_from(win.locus.end)?;
    Ok(RawReadRecord {
        qname: name.as_bytes().to_vec(),
        qual: vec![28; seq.len()],
        seq,
        ref_id: 0,
        pos0,
        end0: pos0 + 1_600,
        mapq: 60,
        next_ref_id: -1,
        next_pos0: -1,
        rq: Some(0.99),
        lead_soft_clip: clip,
        cigar_ops: vec![(clip << 4) | 4, 1_600 << 4],
        ..RawReadRecord::default()
    })
}

/// Ten reads over a normal `C9orf72` allele of 8 units.
fn normal_reads(win: &SynthLongWindow) -> Vec<RawReadRecord> {
    let normal = b"GGCCCC".repeat(8);
    (0..10)
        .map(|i| {
            let name = format!("n{i}");
            make_spanning_long_read(name.as_bytes(), win, &normal, None, (0.999, 35))
        })
        .collect()
}

/// Reads that end in the repeat count from either flank, however long their clip is. Those from
/// the right flank were dropped once it held over 1,500 bases.
#[test]
fn left_clipped_reads_of_an_expansion_count_at_any_clip_length() -> TestResult {
    let specs = parse_trgt_catalog("chr9\t3000\t3018\tID=C9;MOTIFS=GGCCCC;STRUC=(GGCCCC)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"GGCCCC".repeat(3), 7_273)?;
    let cfg = GenotypeConfig {
        tech: TechMode::HiFi,
        ..GenotypeConfig::default()
    };
    for (junk, units) in [(0, 100), (0, 300), (0, 900), (300, 100), (3_000, 100)] {
        let tail = [make_flank(junk, 77), b"GGCCCC".repeat(units)].concat();
        let mut reads = normal_reads(&win);
        for i in 0..4 {
            reads.push(left_clipped_read(&win, &format!("c{i}"), &tail)?);
        }
        let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
        let got: Vec<u32> = call.alleles.iter().map(|a| a.repcn).collect();
        let units = u32::try_from(units)?;
        assert_eq!(
            call.read_counts.censored_long, 4,
            "{units} units, {junk} bp of junk"
        );
        assert!(
            got[0] == 8 && (units - 1..=units).contains(&got[1]),
            "{units}: {got:?}"
        );
    }
    Ok(())
}

/// ... nor does it matter that the aligner stops some bases before the repeat, or starts past it.
#[test]
fn clipped_reads_count_when_the_alignment_stops_short_of_the_repeat() -> TestResult {
    let specs = parse_trgt_catalog("chr9\t3000\t3018\tID=C9;MOTIFS=GGCCCC;STRUC=(GGCCCC)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"GGCCCC".repeat(3), 7_273)?;
    let cfg = GenotypeConfig {
        tech: TechMode::HiFi,
        ..GenotypeConfig::default()
    };
    let tail = b"GGCCCC".repeat(500);
    for (from_left, short_by) in [0_u32, 1, 3, 10, 40]
        .map(|b| [(true, b), (false, b)])
        .concat()
    {
        let mut reads = normal_reads(&win);
        for i in 0..4 {
            let name = format!("c{i}");
            let mut r = if from_left {
                censored_long_read(&win, &name, &tail)?
            } else {
                left_clipped_read(&win, &name, &tail)?
            };
            let bases = i64::from(short_by);
            if from_left {
                r.cigar_ops[0] -= short_by << 4;
                r.cigar_ops[1] += short_by << 4;
                (r.end0, r.trail_soft_clip) = (r.end0 - bases, r.trail_soft_clip + short_by);
            } else {
                r.cigar_ops[0] += short_by << 4;
                r.cigar_ops[1] -= short_by << 4;
                (r.pos0, r.lead_soft_clip) = (r.pos0 + bases, r.lead_soft_clip + short_by);
            }
            reads.push(r);
        }
        let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
        let got: Vec<u32> = call.alleles.iter().map(|a| a.repcn).collect();
        let what = format!("from the left {from_left}, {short_by} bases short: {got:?}");
        assert_eq!(call.read_counts.censored_long, 4, "{what}");
        assert!(got[0] == 8 && (499..=500).contains(&got[1]), "{what}");
    }
    Ok(())
}
