//! A locus with no informative reads is a missing call (`./.`, `FILTER=NoReads`, no clinical
//! status), never a confident reference genotype (#45); a short-read locus needs two own reads (ws-7y).

use tralala_core::catalog::{Karyotype, parse_trgt_catalog};
use tralala_core::clinical::{Band, ClinicalSpec};
use tralala_core::genotype::{GenotypeConfig, LocusCall, RawReadRecord, TechMode, genotype_locus};
use tralala_core::vcf::{write_json_report, write_vcf};

#[path = "long_common.rs"]
mod long_common;
use long_common::*;

fn banded() -> ClinicalSpec {
    let band = |label: &str, min, max| Band {
        label: label.to_owned(),
        min,
        max,
    };
    ClinicalSpec {
        bands: vec![band("normal", 0, Some(30)), band("pathogenic", 31, None)],
        zygosity_rule: Some("monoallelic".to_owned()),
        ..ClinicalSpec::default()
    }
}

fn window(chrom: &str) -> TestResult<SynthLongWindow> {
    let bed = format!("{chrom}\t3000\t3018\tID=NR1;MOTIFS=CAG;STRUC=(CAG)n\n");
    let mut locus = parse_trgt_catalog(&bed)?.remove(0);
    locus.clinical = Some(banded());
    build_long_window(locus, &b"CAG".repeat(6), 4_545)
}

fn call(
    win: &SynthLongWindow,
    tech: TechMode,
    sex: Karyotype,
    reads: &[RawReadRecord],
) -> LocusCall {
    let cfg = GenotypeConfig {
        tech,
        sex,
        ..GenotypeConfig::default()
    };
    genotype_locus(&win.locus, &win.ref_ctx, reads, &cfg, None)
}

/// `(VCF record, JSON locus)` for one call.
fn render(call: &LocusCall) -> TestResult<(String, serde_json::Value)> {
    let calls = std::slice::from_ref(call);
    let mut vcf = Vec::new();
    write_vcf(&mut vcf, "S", &[], calls)?;
    let vcf = String::from_utf8(vcf)?;
    assert!(
        vcf.contains("##FILTER=<ID=NoReads,Description=\"No informative reads at the locus\">"),
        "header"
    );
    assert!(vcf.contains("##FILTER=<ID=NotAssessable,"), "header");
    assert!(vcf.contains("THIN_EVIDENCE: ") && vcf.contains("CAPTURE_POOL_EMPTY: "));
    let row = vcf
        .lines()
        .find(|l| !l.starts_with('#'))
        .ok_or("no record")?
        .to_owned();
    let mut json = Vec::new();
    write_json_report(&mut json, "S", calls)?;
    let v: serde_json::Value = serde_json::from_slice(&json)?;
    Ok((row, v["loci"][0].clone()))
}

fn assert_no_reads(call: &LocusCall, gt: &str) -> TestResult {
    let (row, loc) = render(call)?;
    let cols: Vec<&str> = row.split('\t').collect();
    assert_eq!(cols[4], ".", "ALT {row}");
    assert_eq!(cols[6], "NoReads", "FILTER {row}");
    assert!(
        !cols[7].contains("STR_ZYG") && !cols[7].contains("STR_BAND"),
        "{row}"
    );
    assert_eq!(cols[9].split(':').next(), Some(gt), "GT {row}");
    assert_eq!(loc["no_reads"], true, "{loc}");
    // Case A (ws-48): no read at all, no `STR_FLAGS` reason.
    assert_eq!(loc["no_call_reason"], "no_reads", "{loc}");
    assert!(!cols[7].contains("STR_FLAGS"), "{row}");
    assert_eq!(loc["alleles"].as_array().map(Vec::len), Some(0), "{loc}");
    assert!(loc["str_zyg"].is_null(), "{loc}");
    Ok(())
}

#[test]
fn long_locus_without_reads_is_a_missing_call() -> TestResult {
    let win = window("chr4")?;
    assert_no_reads(&call(&win, TechMode::HiFi, Karyotype::Xx, &[]), "./.")
}

#[test]
fn short_locus_without_reads_is_a_missing_call() -> TestResult {
    let win = window("chr4")?;
    assert_no_reads(&call(&win, TechMode::ShortRead, Karyotype::Xx, &[]), "./.")
}

#[test]
fn haploid_locus_without_reads_has_one_missing_allele() -> TestResult {
    let win = window("chrX")?;
    assert_no_reads(&call(&win, TechMode::HiFi, Karyotype::Xy, &[]), ".")
}

#[test]
fn one_spanning_long_read_still_calls() -> TestResult {
    let win = window("chr4")?;
    let read = make_spanning_long_read(b"r1", &win, &b"CAG".repeat(6), None, (1.0, 35));
    let c = call(&win, TechMode::HiFi, Karyotype::Xx, &[read]);
    let (row, loc) = render(&c)?;
    assert_eq!(c.alleles.len(), 2, "{row}");
    assert!(
        !row.contains("NoReads") && row.split('\t').nth(9).is_some_and(|s| s.starts_with("0/0")),
        "{row}"
    );
    assert!(loc["no_reads"].is_null(), "{loc}");
    Ok(())
}

/// A 150 bp read enclosing the 6-unit repeat, starting `lead` bp into the left flank.
fn enclosing_read(win: &SynthLongWindow, lead: usize, qname: &str) -> RawReadRecord {
    let seq = [
        &win.left_flank[3_000 - lead..],
        &b"CAG".repeat(6)[..],
        &win.right_flank[..132 - lead],
    ]
    .concat();
    let pos0 = i64::try_from(3_000 - lead).unwrap_or(0);
    RawReadRecord {
        qname: qname.as_bytes().to_vec(),
        qual: vec![37; seq.len()],
        ref_id: 0,
        pos0,
        end0: pos0 + 150,
        mapq: 60,
        cigar_ops: vec![150 << 4],
        seq,
        ..RawReadRecord::default()
    }
}

/// ws-7y: one own read sizes no locus (`no_reads.min_own_reads` 2); two enclosing reads call.
/// The one-read no-call has reads: `NotAssessable`, `THIN_EVIDENCE` (ws-48 case B).
#[test]
fn one_enclosing_short_read_is_thin_evidence_two_call() -> TestResult {
    let win = window("chr4")?;
    let one = [enclosing_read(&win, 60, "s1")];
    let c = call(&win, TechMode::ShortRead, Karyotype::Xx, &one);
    let (row, loc) = render(&c)?;
    assert_eq!(c.read_counts.enclosing, 1, "{row}");
    assert!(c.alleles.is_empty(), "{row}");
    assert_eq!(row.split('\t').nth(6), Some("NotAssessable"), "{row}");
    assert!(row.contains("STR_FLAGS=THIN_EVIDENCE"), "{row}");
    assert_eq!(loc["no_reads"], true, "{loc}");
    assert_eq!(loc["no_call_reason"], "thin_evidence", "{loc}");
    let two = [one[0].clone(), enclosing_read(&win, 63, "s2")];
    let c = call(&win, TechMode::ShortRead, Karyotype::Xx, &two);
    let (row, _) = render(&c)?;
    assert_eq!(c.read_counts.enclosing, 2, "{row}");
    assert_eq!(c.alleles.len(), 2, "{row}");
    assert!(!row.contains("NoReads"), "{row}");
    Ok(())
}
