//! #89: a long-read autosomal hom at about half the sample's depth (a heterozygous deletion of
//! the locus, GOLGA8A) is one allele: `GT` `1` (as on male `chrX`), flagged `HEMIZYGOUS_SUSPECT`.
//! A hom at normal depth, a het, a thin sample or too few loci keep their diploid call.

use tralala_core::genotype::hemizygous::{HEMIZYGOUS_FLAG, HemizygousParams, mark_hemizygous};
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

fn marked(calls: &mut [LocusCall]) -> &LocusCall {
    let auto = vec![true; calls.len()];
    mark_hemizygous(calls, &auto, &HemizygousParams::DEFAULT);
    &calls[calls.len() - 1]
}

#[test]
fn half_depth_single_allele_hom_becomes_one_allele() -> TestResult {
    let mut calls = sample(call((308, 308), 16, 90_000));
    let before: Vec<LocusCall> = calls[..6].to_vec();
    let c = marked(&mut calls).clone();
    assert_eq!((c.ploidy, c.alleles.len()), (1, 1));
    assert_eq!(c.alleles[0].repcn, 308);
    assert_eq!(c.str_band, vec![Some("risk".to_owned())]);
    assert_eq!(c.str_zyg.as_deref(), Some("at_risk"));
    assert!(c.str_flags.iter().any(|f| f == HEMIZYGOUS_FLAG));
    assert_eq!(calls[..6], before[..], "normal-depth calls changed");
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
    for probe in [call((6, 6), 29, 90_000), call((6, 300), 15, 90_000)] {
        let mut calls = sample(probe.clone());
        assert_eq!(marked(&mut calls), &probe);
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
    assert_eq!(marked(&mut thin), &probe);
    let mut few = sample(call((6, 6), 15, 90_000)).split_off(3);
    let probe = few[3].clone();
    assert_eq!(marked(&mut few), &probe);
    let mut short = sample(call((6, 6), 15, 90_000));
    for c in &mut short {
        c.read_tech = TechMode::ShortRead;
    }
    let probe = short[6].clone();
    assert_eq!(marked(&mut short), &probe);
    let mut x = sample(call((6, 6), 15, 90_000));
    let mut auto = vec![true; x.len()];
    auto[6] = false;
    let probe = x[6].clone();
    mark_hemizygous(&mut x, &auto, &HemizygousParams::DEFAULT);
    assert_eq!(x[6], probe);
}
