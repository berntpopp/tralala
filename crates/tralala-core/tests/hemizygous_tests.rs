//! #89: a long-read autosomal hom at about half the sample's depth (a heterozygous deletion of
//! the locus) is one allele: `GT` `1` (as on male `chrX`), flagged `HEMIZYGOUS_SUSPECT`.
//! A hom at normal depth, one within Poisson noise of the median, a het, a thin sample, too few
//! loci or a catalog locus keep their diploid call. At a locus whose pack declares a paralog
//! (#91) only uniquely placed reads (`MAPQ >= hemizygous.paralog_min_mapq`) count.

use tralala_core::catalog::{GenomicInterval, parse_trgt_catalog};
use tralala_core::genotype::hemizygous::{
    Eligible, HEMIZYGOUS_FLAG, HemizygousParams, eligible, mark_hemizygous,
};
use tralala_core::genotype::{
    CalledAllele, EvidenceCounts, GenotypeConfig, LocusCall, TechMode, genotype_locus,
};
use tralala_core::repeat_mut::RepeatMutReport;
use tralala_core::vcf::write_vcf;

#[path = "long_common.rs"]
mod long_common;

use long_common::{TestResult, build_long_window, censored_long_read, make_spanning_long_read};

fn allele(repcn: u32) -> CalledAllele {
    CalledAllele {
        repcn,
        ci_lo: repcn,
        ci_hi: repcn,
        allele_bp: 4 * repcn,
        motif_counts: vec![repcn],
        branch_id: "default".to_owned(),
        alt_seq: None,
        class_resolved: true,
        purity: Some(1.0),
        somatic_sd: None,
        cpg_meth: None,
        spread: None,
        km_sized: false,
    }
}

/// A long-read call of `units` with `reads` spanning reads, at `chr1:pos`.
fn call(units: (u32, u32), reads: u32, pos: u64) -> LocusCall {
    LocusCall {
        locus_id: format!("L{pos}"),
        read_tech: TechMode::Ont,
        chrom: "chr1".to_owned(),
        pos_1based: pos,
        end_1based: pos + 24,
        ref_bases: b"TCTTTCTTTCTTTCTTTCTTTCTTT".to_vec(),
        has_pad_base: true,
        motifs_ref: vec![b"CTTT".to_vec()],
        struc: "(CTTT)n".to_owned(),
        ploidy: 2,
        alleles: vec![allele(units.0), allele(units.1)],
        gq: 15,
        biallelic_ridge: false,
        sum_repcn_ci: None,
        both_alleles_ge: None,
        capture_lower_bound: false,
        lower_bound_bp: None,
        frameshift: None,
        repeat_mut: RepeatMutReport::default(),
        read_counts: EvidenceCounts {
            enclosing: reads,
            ..EvidenceCounts::default()
        },
        pack_gene: None,
        str_band: vec![Some("risk".to_owned()), Some("risk".to_owned())],
        str_zyg: Some("at_risk".to_owned()),
        str_flags: Vec::new(),
        low_support: false,
        mosaic_repcn: Vec::new(),
        mosaic_frac: Vec::new(),
        mosaic_switch: false,
        read_evidence: None,
        pool_evidence: None,
        hemi_test: None,
    }
}

/// Six loci at 30 reads (alternating hom and het) and `probe` last.
fn sample(probe: LocusCall) -> Vec<LocusCall> {
    let mut calls: Vec<LocusCall> = (0..6)
        .map(|i| call((10, 10 + (i % 2)), 30 + i % 3, 1_000 * u64::from(i + 1)))
        .collect();
    calls.push(probe);
    calls
}

/// `c` without its depth test (`INFO/HEMI_RATIO`, `HEMI_P`): the call itself.
fn untested(c: &LocusCall) -> LocusCall {
    LocusCall {
        hemi_test: None,
        ..c.clone()
    }
}

fn marked(calls: &mut [LocusCall]) -> &LocusCall {
    let auto = vec![Eligible::Pack; calls.len()];
    mark_hemizygous(calls, &auto, &HemizygousParams::DEFAULT);
    &calls[calls.len() - 1]
}

#[test]
fn half_depth_single_allele_hom_becomes_one_allele() -> TestResult {
    let mut calls = sample(call((308, 308), 12, 90_000));
    let before: Vec<LocusCall> = calls[..6].to_vec();
    let c = marked(&mut calls).clone();
    assert_eq!((c.ploidy, c.alleles.len()), (1, 1));
    assert_eq!(c.alleles[0].repcn, 308);
    assert_eq!(c.str_band, vec![Some("risk".to_owned())]);
    assert_eq!(c.str_zyg.as_deref(), Some("at_risk"));
    assert!(c.str_flags.iter().any(|f| f == HEMIZYGOUS_FLAG));
    let after: Vec<LocusCall> = calls[..6].iter().map(untested).collect();
    assert_eq!(after, before, "normal-depth calls changed");
    let (ratio, p) = c.hemi_test.ok_or("no depth test")?;
    // 12 reads against the other six loci's median of 31.
    assert!(
        (ratio - 12.0 / 31.0).abs() < 1e-9 && p < 1e-3,
        "{ratio} {p}"
    );
    assert!(calls[0].hemi_test.is_some_and(|(r, p)| r > 0.9 && p > 0.1));
    assert!(calls[1].hemi_test.is_none(), "a het is not tested");
    let mut buf = Vec::new();
    write_vcf(&mut buf, "S", &[("chr1".to_owned(), 1_000_000)], &[c])?;
    let out = String::from_utf8(buf)?;
    let row = out.lines().find(|l| !l.starts_with('#')).unwrap_or("");
    let sample_col = row.rsplit('\t').next().unwrap_or("");
    assert!(sample_col.starts_with("1:"), "{row}");
    assert!(
        out.contains("##tralala_str_flag=<ID=HEMIZYGOUS_SUSPECT,"),
        "{out}"
    );
    Ok(())
}

#[test]
fn normal_depth_hom_and_half_depth_het_are_unchanged() {
    // 18 of a 31-read median: ratio 0.58, but P(X <= 18 | Poisson(31)) = 0.8 % > 0.5 %.
    let noise = call((6, 6), 18, 90_000);
    for probe in [call((6, 6), 29, 90_000), call((6, 300), 12, 90_000), noise] {
        let mut calls = sample(probe.clone());
        assert_eq!(untested(marked(&mut calls)), probe);
    }
}

#[test]
fn thin_sample_few_loci_short_reads_and_sex_chromosomes_are_unchanged() {
    // A 16-read sample: half of it is within Poisson noise of a diploid.
    let mut thin = sample(call((6, 6), 8, 90_000));
    for c in &mut thin[..6] {
        c.read_counts.enclosing = 16;
    }
    let probe = thin[6].clone();
    assert_eq!(untested(marked(&mut thin)), probe);
    let mut few = sample(call((6, 6), 12, 90_000)).split_off(3);
    let probe = few[3].clone();
    assert_eq!(untested(marked(&mut few)), probe);
    let mut short = sample(call((6, 6), 12, 90_000));
    for c in &mut short {
        c.read_tech = TechMode::ShortRead;
    }
    let probe = short[6].clone();
    assert_eq!(untested(marked(&mut short)), probe);
    let mut x = sample(call((6, 6), 12, 90_000));
    let mut auto = vec![Eligible::Pack; x.len()];
    auto[6] = Eligible::No;
    let probe = x[6].clone();
    mark_hemizygous(&mut x, &auto, &HemizygousParams::DEFAULT);
    assert_eq!(untested(&x[6]), probe);
}

#[test]
fn only_pack_loci_on_autosomes_are_eligible_paralog_loci_on_placed_reads() -> TestResult {
    let p = HemizygousParams::DEFAULT;
    let mut locus =
        parse_trgt_catalog("chr15\t1000\t1024\tID=G;MOTIFS=CTTT;STRUC=(CTTT)n\n")?.remove(0);
    assert_eq!(eligible(&locus, &p), Eligible::No, "catalog locus");
    locus.pack_gene = Some("G".to_owned());
    assert_eq!(eligible(&locus, &p), Eligible::Pack);
    locus.paralogs.push(GenomicInterval {
        chrom: "chr15".to_owned(),
        start0: 150_000,
        end: 150_024,
        note: None,
    });
    assert_eq!(eligible(&locus, &p), Eligible::Paralog, "GOLGA8A (#91)");
    let off = HemizygousParams {
        paralog_min_mapq: 0,
        ..p
    };
    assert_eq!(eligible(&locus, &off), Eligible::No, "pre-#91: off");
    locus.paralogs.clear();
    locus.chrom_class = tralala_core::catalog::ChromClass::X;
    assert_eq!(eligible(&locus, &p), Eligible::No, "not an autosome");
    Ok(())
}

/// [`sample`] plus a paralog-locus hom with `reads` in all, `placed` of them uniquely placed,
/// and a paralog-locus het of 5 placed reads (in no median).
fn paralog_sample(reads: u32, placed: u32) -> (Vec<LocusCall>, Vec<Eligible>) {
    let mut probe = call((20, 20), reads, 90_000);
    probe.read_counts.placed_long = placed;
    let mut het = call((20, 21), 40, 95_000);
    het.read_counts.placed_long = 5;
    let mut calls = sample(probe);
    calls.push(het);
    let mut ok = vec![Eligible::Pack; calls.len()];
    (ok[6], ok[7]) = (Eligible::Paralog, Eligible::Paralog);
    (calls, ok)
}

/// #91 GOLGA8A: one copy shows at half depth in its uniquely placed reads, while the reads tied
/// with GOLGA8B (`MAPQ` 0) bring all of them to a diploid's depth.
#[test]
fn paralog_locus_with_half_its_placed_reads_is_one_allele() -> TestResult {
    let (mut calls, ok) = paralog_sample(30, 14);
    mark_hemizygous(&mut calls, &ok, &HemizygousParams::DEFAULT);
    let c = &calls[6];
    assert_eq!((c.ploidy, c.alleles.len()), (1, 1));
    assert!(c.str_flags.iter().any(|f| f == HEMIZYGOUS_FLAG));
    let (ratio, p) = c.hemi_test.ok_or("no depth test")?;
    // Against the six pack loci's median (31): paralog loci are in no median.
    assert!(
        (ratio - 14.0 / 31.0).abs() < 1e-9 && p < 1e-3,
        "{ratio} {p}"
    );
    Ok(())
}

/// A diploid paralog locus: many reads tied (`MAPQ` 0), the placed ones at the sample's depth.
#[test]
fn diploid_paralog_locus_with_many_tied_reads_keeps_its_call() -> TestResult {
    let (mut calls, ok) = paralog_sample(70, 30);
    let probe = calls[6].clone();
    mark_hemizygous(&mut calls, &ok, &HemizygousParams::DEFAULT);
    assert_eq!(untested(&calls[6]), probe);
    let (ratio, _) = calls[6].hemi_test.ok_or("no depth test")?;
    assert!((ratio - 30.0 / 31.0).abs() < 1e-9, "{ratio}");
    Ok(())
}

/// `hemizygous.paralog_min_mapq` `0`: paralog loci take no part (pre-#91).
#[test]
fn paralog_extension_off_leaves_paralog_loci_untested() -> TestResult {
    let mut locus =
        parse_trgt_catalog("chr15\t1000\t1024\tID=G;MOTIFS=CTTT;STRUC=(CTTT)n\n")?.remove(0);
    locus.pack_gene = Some("G".to_owned());
    locus.paralogs.push(GenomicInterval {
        chrom: "chr15".to_owned(),
        start0: 150_000,
        end: 150_024,
        note: None,
    });
    let off = HemizygousParams {
        paralog_min_mapq: 0,
        ..HemizygousParams::DEFAULT
    };
    let (mut calls, mut ok) = paralog_sample(30, 14);
    (ok[6], ok[7]) = (eligible(&locus, &off), eligible(&locus, &off));
    let probe = calls[6].clone();
    mark_hemizygous(&mut calls, &ok, &off);
    assert_eq!(calls[6], probe);
    Ok(())
}

/// The long-read genotyper counts its spanning and censored reads at `MAPQ >=
/// hemizygous.paralog_min_mapq` in `placed_long`.
#[test]
fn long_read_call_counts_its_uniquely_placed_reads() -> TestResult {
    let bed = "chr9\t3000\t3018\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n";
    let locus = parse_trgt_catalog(bed)?.remove(0);
    let win = build_long_window(locus, &b"CAG".repeat(6), 9_491)?;
    let mut reads: Vec<_> = (0..10)
        .map(|i| {
            let q = format!("n{i}");
            make_spanning_long_read(q.as_bytes(), &win, &b"CAG".repeat(6), None, (1.0, 35))
        })
        .collect();
    for i in 0..3 {
        reads.push(censored_long_read(
            &win,
            &format!("c{i}"),
            &b"CAG".repeat(100),
        )?);
    }
    for r in reads.iter_mut().step_by(3) {
        r.mapq = 0;
    }
    let cfg = GenotypeConfig {
        tech: TechMode::HiFi,
        ..GenotypeConfig::default()
    };
    let c = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    let rc = c.read_counts;
    assert_eq!((rc.enclosing, rc.censored_long), (10, 3), "{rc:?}");
    // Reads 0, 3, 6, 9 (spanning) and 12 (censored) are tied.
    assert_eq!(rc.placed_long, 8, "{rc:?}");
    Ok(())
}

/// HG002 `--catalog` (TRGT BED): `NIID_NOTCH2NLC` at ratio 0.45 among catalog loci is no flag.
#[test]
fn catalog_mode_locus_never_gets_hemizygous_suspect() -> TestResult {
    let locus = parse_trgt_catalog("chr1\t1000\t1024\tID=N;MOTIFS=GGC;STRUC=(GGC)n\n")?.remove(0);
    let mut calls = sample(call((20, 20), 12, 90_000));
    let ok = vec![eligible(&locus, &HemizygousParams::DEFAULT); calls.len()];
    mark_hemizygous(&mut calls, &ok, &HemizygousParams::DEFAULT);
    let c = &calls[6];
    assert_eq!((c.ploidy, c.alleles.len(), c.hemi_test), (2, 2, None));
    assert_eq!(c.str_flags, Vec::<String>::new());
    Ok(())
}
