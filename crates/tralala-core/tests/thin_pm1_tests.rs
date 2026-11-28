//! ws-9d: a short-read het one unit apart whose minor allele has few enclosing fragments
//! reports `GQ` at most the `PASS` floor (`STR_FLAGS=THIN_PM1`); `FILTER` is unchanged.

use tralala_core::genotype::pass_gq::{PassGqParams, THIN_PM1_FLAG};
use tralala_core::genotype::{CalledAllele, EvidenceCounts, LocusCall, TechMode};
use tralala_core::repeat_mut::RepeatMutReport;
use tralala_core::vcf::write_vcf_filtered;

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn allele(repcn: u32) -> CalledAllele {
    CalledAllele {
        repcn,
        ci_lo: repcn,
        ci_hi: repcn,
        allele_bp: 3 * repcn,
        motif_counts: vec![repcn],
        branch_id: "default".to_owned(),
        alt_seq: None,
        class_resolved: false,
        purity: Some(1.0),
        somatic_sd: None,
        cpg_meth: None,
        spread: None,
        km_sized: false,
    }
}

fn het(a: u32, b: u32) -> LocusCall {
    LocusCall {
        locus_id: "L".to_owned(),
        read_tech: TechMode::ShortRead,
        chrom: "chr1".to_owned(),
        pos_1based: 1_000,
        end_1based: 1_030,
        ref_bases: b"ACAGCAGCAG".to_vec(),
        has_pad_base: true,
        motifs_ref: vec![b"CAG".to_vec()],
        struc: "(CAG)n".to_owned(),
        ploidy: 2,
        alleles: vec![allele(a), allele(b)],
        gq: 60,
        biallelic_ridge: false,
        sum_repcn_ci: None,
        both_alleles_ge: None,
        capture_lower_bound: false,
        lower_bound_bp: None,
        frameshift: None,
        repeat_mut: RepeatMutReport::default(),
        read_counts: EvidenceCounts {
            enclosing: 20,
            ..EvidenceCounts::default()
        },
        pack_gene: None,
        str_band: Vec::new(),
        str_zyg: None,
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

/// 17 enclosing fragments at 10 units, `minor` at `minor_units`.
fn units(minor_units: u32, minor: usize) -> Vec<u32> {
    let mut v = vec![10; 17];
    v.extend(std::iter::repeat_n(minor_units, minor));
    v
}

fn vcf(calls: &[LocusCall], pg: PassGqParams) -> Result<String, Box<dyn std::error::Error>> {
    let mut buf = Vec::new();
    let contigs = [("chr1".to_owned(), 250_000_000)];
    write_vcf_filtered(&mut buf, ("S", &[]), &contigs, calls, pg)?;
    Ok(String::from_utf8(buf)?)
}

fn row(vcf: &str) -> Vec<String> {
    let line = vcf.lines().find(|l| !l.starts_with('#')).unwrap_or("");
    line.split('\t').map(str::to_owned).collect()
}

#[test]
fn thin_pm1_het_is_capped_flagged_and_stays_pass() -> TestResult {
    let pg = PassGqParams::DEFAULT;
    let mut call = het(10, 11);
    pg.cap_thin_pm1(&mut call, &units(11, 3));
    assert_eq!(call.gq, pg.low_gq_below_short);
    assert_eq!(call.str_flags, vec![THIN_PM1_FLAG.to_owned()]);
    let out = vcf(&[call], pg)?;
    let r = row(&out);
    assert_eq!(r[6], "PASS");
    assert!(r[7].contains("STR_FLAGS=THIN_PM1"), "{}", r[7]);
    assert!(out.contains("##tralala_str_flag=<ID=THIN_PM1,"));
    Ok(())
}

#[test]
fn well_supported_or_two_unit_het_is_untouched() -> TestResult {
    let pg = PassGqParams::DEFAULT;
    let mut supported = het(10, 11);
    pg.cap_thin_pm1(&mut supported, &units(11, 4));
    let mut two = het(10, 12);
    pg.cap_thin_pm1(&mut two, &units(12, 2));
    let mut hom = het(10, 10);
    pg.cap_thin_pm1(&mut hom, &units(10, 0));
    for c in [&supported, &two, &hom] {
        assert_eq!((c.gq, c.str_flags.len()), (60, 0), "{:?}", c.alleles);
    }
    assert!(!vcf(&[supported], pg)?.contains("THIN_PM1"));
    Ok(())
}

#[test]
fn zero_max_minor_fragments_turns_it_off() {
    let pg = PassGqParams {
        thin_pm1_max_minor_fragments: 0,
        ..PassGqParams::DEFAULT
    };
    let mut call = het(10, 11);
    pg.cap_thin_pm1(&mut call, &units(11, 0));
    assert_eq!((call.gq, call.str_flags.len()), (60, 0));
}

#[test]
fn low_gq_thin_het_keeps_its_gq() {
    let pg = PassGqParams::DEFAULT;
    let mut call = het(11, 10);
    call.gq = 7;
    pg.cap_thin_pm1(&mut call, &units(11, 1));
    assert_eq!(call.gq, 7);
}
