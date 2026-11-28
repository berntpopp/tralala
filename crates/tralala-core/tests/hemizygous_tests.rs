//! #89: a long-read autosomal hom at about half the sample's depth (a heterozygous deletion of
//! the locus) is one allele: `GT` `1` (as on male `chrX`), flagged `HEMIZYGOUS_SUSPECT`.
//! A hom at normal depth, one within Poisson noise of the median, a het, a thin sample, too few
//! loci or a locus whose pack declares a paralog keep their diploid call.

use tralala_core::catalog::{GenomicInterval, parse_trgt_catalog};
use tralala_core::genotype::hemizygous::{
    HEMIZYGOUS_FLAG, HemizygousParams, eligible, mark_hemizygous,
};
use tralala_core::genotype::{CalledAllele, EvidenceCounts, LocusCall, TechMode};
use tralala_core::repeat_mut::RepeatMutReport;
use tralala_core::vcf::write_vcf;

type TestResult = Result<(), Box<dyn std::error::Error>>;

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
    let auto = vec![true; calls.len()];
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
    // 16 of a 31-read median: ratio 0.52, but P(X <= 16 | Poisson(31)) = 0.4 % > 0.1 %.
    let noise = call((6, 6), 16, 90_000);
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
    let mut auto = vec![true; x.len()];
    auto[6] = false;
    let probe = x[6].clone();
    mark_hemizygous(&mut x, &auto, &HemizygousParams::DEFAULT);
    assert_eq!(untested(&x[6]), probe);
}

#[test]
fn only_pack_loci_on_autosomes_without_a_paralog_are_eligible() -> TestResult {
    let mut locus =
        parse_trgt_catalog("chr15\t1000\t1024\tID=G;MOTIFS=CTTT;STRUC=(CTTT)n\n")?.remove(0);
    assert!(!eligible(&locus), "catalog locus: its paralogs are unknown");
    locus.pack_gene = Some("G".to_owned());
    assert!(eligible(&locus));
    locus.paralogs.push(GenomicInterval {
        chrom: "chr15".to_owned(),
        start0: 150_000,
        end: 150_024,
        note: None,
    });
    assert!(
        !eligible(&locus),
        "NOTCH2NLC, GOLGA8A: depth is not copy number"
    );
    locus.paralogs.clear();
    locus.chrom_class = tralala_core::catalog::ChromClass::X;
    assert!(!eligible(&locus), "not an autosome");
    Ok(())
}

/// HG002 `--catalog` (TRGT BED): `NIID_NOTCH2NLC` at ratio 0.45 among catalog loci is no flag.
#[test]
fn catalog_mode_locus_never_gets_hemizygous_suspect() -> TestResult {
    let locus = parse_trgt_catalog("chr1\t1000\t1024\tID=N;MOTIFS=GGC;STRUC=(GGC)n\n")?.remove(0);
    let mut calls = sample(call((20, 20), 12, 90_000));
    let ok = vec![eligible(&locus); calls.len()];
    mark_hemizygous(&mut calls, &ok, &HemizygousParams::DEFAULT);
    let c = &calls[6];
    assert_eq!((c.ploidy, c.alleles.len(), c.hemi_test), (2, 2, None));
    assert_eq!(c.str_flags, Vec::<String>::new());
    Ok(())
}
