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

/// Enclosing reads' tract bp: `n_a` at `a` units, `n_b` at `b` (`het`'s 3 bp unit, #111).
fn reads(a: u32, n_a: usize, b: u32, n_b: usize) -> Vec<u32> {
    let mut v = vec![3 * a; n_a];
    v.extend(std::iter::repeat_n(3 * b, n_b));
    v
}

/// `partials` in units, as overhang bp.
fn thin_het(call: (u32, u32), enclosing: &[u32], partials: &[u32]) -> bool {
    let mut c = het(call.0, call.1);
    let bp: Vec<u32> = partials.iter().map(|u| 3 * u).collect();
    PassGqParams::DEFAULT.flag_thin_het(&mut c, enclosing, &bp);
    c.low_support
}

/// #111: a read is the allele nearer in bp, not the one of its unit count. HG002
/// `chr12:55768112` 14,18 bp (`GQ` 99): its 18 bp allele reads as 8 units, not 9.
#[test]
fn reads_count_for_the_allele_nearer_in_bp() {
    let mut enclosing = vec![21; 14];
    enclosing.extend([26; 10]);
    assert!(!thin_het((7, 9), &enclosing, &[]));
}

/// #111 B: HG002 `chr1:229925051` 12/14 from 12:14, 14:2 (`GQ` 22) and `chr18:24819909` 9/28
/// from 9:9, 28:1 plus one partial past 9 units were `PASS`.
#[test]
fn two_read_second_allele_is_low_support() {
    assert!(thin_het((12, 14), &reads(12, 14, 14, 2), &[3, 9, 12]));
    assert!(thin_het((9, 28), &reads(9, 9, 28, 1), &[3, 6, 6, 12]));
}

#[test]
fn true_hets_are_not_thin() {
    // Balanced (14:12), a three-read minor, two reads plus a partial past the other allele,
    // a two-read minor above the share limit (2 of 8), and a hom.
    assert!(!thin_het((11, 12), &reads(11, 14, 12, 12), &[]));
    assert!(!thin_het((12, 14), &reads(12, 14, 14, 3), &[]));
    assert!(!thin_het((14, 16), &reads(14, 12, 16, 2), &[17]));
    assert!(!thin_het((24, 25), &reads(25, 6, 24, 2), &[]));
    assert!(!thin_het((9, 9), &reads(9, 27, 11, 2), &[]));
}

#[test]
fn thin_depth_or_zero_share_is_not_thin() {
    assert!(!thin_het((12, 14), &reads(12, 8, 14, 1), &[]));
    let off = PassGqParams {
        thin_het_max_minor_share: 0.0,
        ..PassGqParams::DEFAULT
    };
    let mut c = het(12, 14);
    off.flag_thin_het(&mut c, &reads(12, 14, 14, 2), &[]);
    assert!(!c.low_support);
}

#[test]
fn thin_het_is_low_support_and_keeps_its_genotype() -> TestResult {
    let mut c = het(12, 14);
    c.gq = 22;
    PassGqParams::DEFAULT.flag_thin_het(&mut c, &reads(12, 14, 14, 2), &[]);
    let r = row(&vcf(&[c], PassGqParams::DEFAULT)?);
    assert_eq!(r[6], "LowSupport");
    assert!(r[9].contains(":22:"), "GQ and GT unchanged: {}", r[9]);
    Ok(())
}
