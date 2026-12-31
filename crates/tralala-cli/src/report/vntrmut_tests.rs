//! Clinical completeness tests for `<VNTRMUT>`, mosaic fraction, somatic spread, `CpG`
//! methylation, and post-pass repeat architecture rendering in `tralala report`.

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

use tralala_core::catalog::{Karyotype, load_pack_json};
use tralala_core::genotype::pass_gq::PassGqParams;
use tralala_core::genotype::{
    AssayMode, GenotypeConfig, LocusRefContext, PcrMode, RawReadRecord, TechMode, genotype_locus,
};
use tralala_core::seq::revcomp_bytes;
use tralala_core::vcf::{CALL_JSON_SCHEMA, write_json_report_filtered};

use super::clarity_tests::{render_one, section};
use super::tests::{args, stamp, tmp_dir};
use super::*;

const MUC1_MOTIF: &str = "ACCCCACCCCACCCCACCCCACCCCACCCCACCCCACCCCACCCCACCCCACCCCACCCC";

fn sr_muc1_body(repeat_mut_json: &str) -> String {
    format!(
        r#""pack_gene": "MUC1", "motifs": ["{MUC1_MOTIF}"],
        "alleles": [{{"repcn": 3, "ci_lo": 3, "ci_hi": null, "allele_bp": 180}},
                    {{"repcn": 3, "ci_lo": 3, "ci_hi": null, "allele_bp": 180}}],
        "read_counts": {{"enclosing": 0, "spanning_pairs": 0, "flanking_partial": 10, "anchored_irr": 40, "paired_irr": 0, "censored_long": 0}},
        "str_zyg": null, "str_band": [], "str_flags": [],
        "repeat_mut": {repeat_mut_json}"#
    )
}

#[test]
fn sr_muc1_detected_overrides_not_assessable_into_findings() {
    let rm = r#"{
        "status": "detected",
        "filters": [],
        "hap_depth": 18.0,
        "wt_depth": 36,
        "spanning_reads": 0,
        "minor_hap_reads": null,
        "calls": [{
            "canonical_name": "X:59dupC",
            "catalog_id": "dupC",
            "tier": "catalog",
            "copy_state": 1,
            "mut_count": 14,
            "wt_count": 36,
            "phred_qual": 99,
            "is_pathogenic": true
        }]
    }"#;
    let page = render_one(&sr_muc1_body(rm), 16);
    let f = section(&page, "findings-h");
    assert!(
        f.contains("Pathogenic VNTR mutation (dupC)") && f.contains("#A3261B"),
        "{f}"
    );
    assert!(f.contains("confirm by orthogonal assay"), "{f}");
    assert!(
        !page.contains("id=\"notes-h\""),
        "must not be buried in Notes"
    );
    assert!(
        !page.contains("id=\"normal-h\""),
        "must not collapse as normal"
    );
    let calls = section(&page, "calls-h");
    assert!(calls.contains("VNTRMUT") && !calls.contains(">Not assessable<"));
}

#[test]
fn filtered_and_novel_detected_never_say_pathogenic() {
    let filtered = r#"{
        "status": "detected",
        "filters": ["StrandBias", "LowDepth"],
        "hap_depth": 4.0,
        "wt_depth": 8,
        "spanning_reads": 0,
        "calls": [{
            "canonical_name": "X:59dupC",
            "catalog_id": "dupC",
            "tier": "catalog",
            "copy_state": 1,
            "mut_count": 4,
            "wt_count": 8,
            "phred_qual": 30,
            "is_pathogenic": true
        }]
    }"#;
    let novel = r#"{
        "status": "detected",
        "filters": [],
        "hap_depth": 18.0,
        "wt_depth": 36,
        "spanning_reads": 0,
        "calls": [{
            "canonical_name": "B:58_59insG",
            "catalog_id": null,
            "tier": "novel",
            "copy_state": 1,
            "mut_count": 12,
            "wt_count": 36,
            "phred_qual": 65,
            "is_pathogenic": true
        }]
    }"#;
    for (label, rm) in [("filtered", filtered), ("novel", novel)] {
        let page = render_one(&sr_muc1_body(rm), 16);
        let f = section(&page, "findings-h");
        assert!(
            f.contains("Review / filtered") && f.contains("#8A4A00"),
            "{label}: {f}"
        );
        assert!(
            !f.to_lowercase().contains("pathogenic"),
            "{label} findings must never say Pathogenic: {f}"
        );
        let calls = section(&page, "calls-h");
        assert!(calls.contains("VNTRMUT_REVIEW"), "{label}: {calls}");
        assert!(
            !calls.to_lowercase().contains("pathogenic"),
            "{label} calls table must never say Pathogenic: {calls}"
        );
        let flags = section(&page, "flags-h");
        assert!(
            !flags.to_lowercase().contains("pathogenic"),
            "{label} flags glossary must never say Pathogenic: {flags}"
        );
    }
}

#[test]
fn sr_muc1_pass_not_detected_and_inconclusive_render_accurately() {
    let not_det = r#"{
        "status": "not_detected",
        "filters": [],
        "hap_depth": 20.0,
        "wt_depth": 40,
        "spanning_reads": 0,
        "calls": []
    }"#;
    let page = render_one(&sr_muc1_body(not_det), 16);
    let f = section(&page, "findings-h");
    assert!(f.contains("No findings; see the notes below."), "{f}");
    let n = section(&page, "notes-h");
    assert!(
        n.contains(
            "No dupC-class mutation detected at sufficient interior depth (length not sized on short reads)"
        ),
        "{n}"
    );
    assert!(!page.contains("VNTRMUT"));

    let inconc = r#"{
        "status": "inconclusive",
        "filters": ["LowDepth"],
        "hap_depth": 1.0,
        "wt_depth": 0,
        "spanning_reads": 0,
        "calls": []
    }"#;
    let page_inc = render_one(&sr_muc1_body(inconc), 16);
    let n_inc = section(&page_inc, "notes-h");
    assert!(
        !n_inc.contains("No dupC-class mutation detected"),
        "inconclusive must never claim NotDetected: {n_inc}"
    );
    assert!(n_inc.contains("inconclusive (LowDepth)"), "{n_inc}");
}

#[test]
fn legacy_call_json_and_not_evaluated_match_golden_html_byte_for_byte()
-> Result<(), Box<dyn std::error::Error>> {
    let legacy = format!(
        r#"{{
  "schema": "{CALL_JSON_SCHEMA}",
  "version": "0.7.0",
  "sample": "S_LEGACY",
  "loci": [
    {{
      "locus_id": "HD_HTT",
      "chrom": "chr4",
      "pos_1based": 3074876,
      "end_1based": 3074966,
      "motifs": ["CAG", "CCG"],
      "gq": 60,
      "filter": "PASS",
      "alleles": [
        {{"repcn": 17, "ci_lo": 17, "ci_hi": 17, "allele_bp": 84, "branch_id": "default"}},
        {{"repcn": 42, "ci_lo": 41, "ci_hi": 43, "allele_bp": 159, "branch_id": "default"}}
      ],
      "frameshift": {{"variant_name": "legacy_ignored", "copy_state": 1}},
      "read_counts": {{"enclosing": 25, "spanning_pairs": 0, "flanking_partial": 0, "anchored_irr": 0, "paired_irr": 0, "censored_long": 0}},
      "pack_gene": "HTT",
      "str_band": ["normal", "pathogenic"],
      "str_zyg": "affected",
      "str_flags": [],
      "biallelic_ridge": false,
      "both_alleles_ge": null,
      "capture_lower_bound": false,
      "low_support": false
    }}
  ]
}}"#
    );
    let with_not_eval = legacy.replace(
        r#""frameshift": {"variant_name": "legacy_ignored", "copy_state": 1},"#,
        r#""repeat_mut": {"status": "not_evaluated", "filters": [], "hap_depth": 0.0, "wt_depth": 0, "spanning_reads": 0, "minor_hap_reads": null, "calls": []},"#,
    );

    let call_legacy = input::parse_call(&legacy)?;
    let call_ne = input::parse_call(&with_not_eval)?;
    let dir = tmp_dir("vntrmut-legacy");
    let html_legacy = html::render(&call_legacy, &BTreeMap::new(), &args(&dir, 16), &stamp());
    let html_ne = html::render(&call_ne, &BTreeMap::new(), &args(&dir, 16), &stamp());
    fs::remove_dir_all(&dir)?;
    assert_eq!(html_legacy, html_ne);
    assert!(!html_legacy.contains("legacy_ignored"));
    assert!(!html_legacy.contains("VNTRMUT"));
    Ok(())
}

#[test]
fn mosaic_spread_somatic_sd_architecture_and_cpg_meth_render_compactly() {
    let body = r#""pack_gene": "ATXN1", "motifs": ["CTG", "ATG"],
        "alleles": [
            {
                "repcn": 29, "ci_lo": 29, "ci_hi": 29, "allele_bp": 87, "branch_id": "default",
                "somatic_sd": 4.2,
                "spread": {"min": 27, "q1": 28, "q3": 30, "max": 33, "support": 22},
                "cpg_meth": 0.85,
                "structure": "(CAG){12}(CAT){1}(CAG){1}(CAT){1}(CAG){14}",
                "longest_pure_run": 14,
                "structure_strand": "gene_5to3"
            },
            {
                "repcn": 44, "ci_lo": 43, "ci_hi": 45, "allele_bp": 132, "branch_id": "pure",
                "structure": "(CTG){44}",
                "longest_pure_run": 44,
                "structure_strand": "ref_plus"
            }
        ],
        "str_zyg": "affected", "str_band": ["normal", "pathogenic"],
        "str_flags": ["MOSAIC_PREMUTATION"],
        "mosaic_repcn": [65],
        "mosaic_frac": [0.12]"#;
    let page = render_one(body, 16);
    assert!(page.contains("share ~12%, estimated"), "{page}");
    assert!(!page.contains("estimated share ~12%, estimated"), "{page}");
    assert!(page.contains("somatic SD 4.2u"), "{page}");
    assert!(page.contains("spread 27–33u (IQR 28–30u, n=22)"), "{page}");
    assert!(
        page.contains("CpG meth 85% (measured, not interpreted)"),
        "{page}"
    );
    assert!(
        page.contains(
            "(CAG){12}(CAT){1}(CAG){1}(CAT){1}(CAG){14}</span> (5'→3' gene) (longest pure run 14u)"
        ),
        "{page}"
    );
    assert!(
        page.contains("(CTG){44}</span> (ref +) (longest pure run 44u)"),
        "{page}"
    );
}

#[test]
fn architecture_ribbon_enforces_fmr1_agg_two_percent_floor_and_ref_plus_label() {
    let body = r#""pack_gene": "FMR1", "motifs": ["CGG", "AGG"],
        "alleles": [{
            "repcn": 100, "ci_lo": 99, "ci_hi": 101, "allele_bp": 300, "branch_id": "default",
            "structure": "(CGG){90}(AGG){1}(CGG){9}",
            "longest_pure_run": 90,
            "structure_strand": "ref_plus"
        }],
        "str_zyg": "at_risk", "str_band": ["premutation"], "str_flags": []"#;
    let page = render_one(body, 16);
    assert!(
        page.contains("class=\"arch-ribbon\"") && page.contains("height=\"14\""),
        "{page}"
    );
    assert!(page.contains("(ref +)"), "{page}");
    // AGG is motifs[1] -> PAL[1] = #D07A2A, 1/100 = 1% raw -> floored to >= 2.00%
    assert!(
        page.contains(
            "width=\"2.00%\" height=\"14\" fill=\"#D07A2A\"><title>AGG × 1 (3 bp)</title>"
        ),
        "{page}"
    );
    assert!(
        page.contains("fill=\"#2F5FB3\"><title>CGG × 90 (270 bp)</title>"),
        "{page}"
    );
}

#[test]
fn architecture_ribbon_minus_strand_atxn1_uses_revcomp_palette_parity() {
    let body = r#""pack_gene": "ATXN1", "motifs": ["CTG", "ATG"],
        "alleles": [{
            "repcn": 29, "ci_lo": 29, "ci_hi": 29, "allele_bp": 87, "branch_id": "default",
            "structure": "(CAG){12}(CAT){1}(CAG){1}(CAT){1}(CAG){14}",
            "longest_pure_run": 14,
            "structure_strand": "gene_5to3"
        }],
        "str_zyg": "unaffected", "str_band": ["normal"], "str_flags": []"#;
    let page = render_one(body, 16);
    assert!(page.contains("class=\"arch-ribbon\""), "{page}");
    // revcomp(CAG) = CTG = motifs[0] -> PAL[0] (#2F5FB3); revcomp(CAT) = ATG = motifs[1] -> PAL[1] (#D07A2A)
    assert!(
        page.contains("fill=\"#2F5FB3\"><title>CAG × 12 (36 bp)</title>"),
        "{page}"
    );
    assert!(
        page.contains("fill=\"#D07A2A\"><title>CAT × 1 (3 bp)</title>"),
        "{page}"
    );
    assert!(page.contains("(5'→3' gene)"), "{page}");
}

#[test]
fn architecture_ribbon_falls_back_safely_on_injection_malformed_and_oversized() {
    let cases = [
        r#"<script>alert("xss")</script>"#,
        "(CAG){0}",
        "(CAG){10",
        &"(CAG){1}".repeat(200),
    ];
    for bad in cases {
        let body = format!(
            r#""pack_gene": "FMR1", "motifs": ["CGG"],
            "alleles": [{{"repcn": 10, "ci_lo": 10, "ci_hi": 10, "allele_bp": 30,
                "structure": {}, "structure_strand": "ref_plus"}}],
            "str_zyg": "unaffected", "str_band": ["normal"], "str_flags": []"#,
            serde_json::to_string(bad).unwrap()
        );
        let page = render_one(&body, 16);
        assert!(
            !page.contains("class=\"arch-ribbon\""),
            "malformed/oversized/injection must not emit ribbon: {bad}"
        );
        assert!(!page.contains("<script>alert"), "must escape script tag");
    }
    let xss_body = r#""pack_gene": "FMR1", "motifs": ["CGG"],
        "alleles": [{"repcn": 10, "ci_lo": 10, "ci_hi": 10, "allele_bp": 30,
            "structure": "<script>alert(1)</script>", "structure_strand": "ref_plus"}],
        "str_zyg": "unaffected", "str_band": ["normal"], "str_flags": []"#;
    let xss_page = render_one(xss_body, 16);
    assert!(
        xss_page.contains("&lt;script&gt;alert(1)&lt;/script&gt;"),
        "{xss_page}"
    );
}

#[test]
fn vntrmut_review_on_unaffected_locus_goes_to_findings_not_normal() {
    let body = r#""pack_gene": "MUC1", "motifs": ["CAG"],
        "alleles": [{"repcn": 10, "ci_lo": 10, "ci_hi": 10, "allele_bp": 30}],
        "str_zyg": "unaffected", "str_band": ["normal"], "str_flags": [], "filter": "PASS",
        "repeat_mut": {
            "status": "detected",
            "filters": ["LowDepth"],
            "hap_depth": 4.0,
            "wt_depth": 8,
            "spanning_reads": 0,
            "calls": [{
                "canonical_name": "X:59dupC",
                "catalog_id": "dupC",
                "tier": "catalog",
                "copy_state": 1,
                "mut_count": 4,
                "wt_count": 8,
                "phred_qual": 30,
                "is_pathogenic": true
            }]
        }"#;
    let page = render_one(body, 16);
    assert!(!page.contains("id=\"normal-h\""));
    assert!(!page.contains("id=\"notes-h\""));
    assert!(page.contains("<tr class=\"call\" data-f=\"1\""));
    let f = section(&page, "findings-h");
    assert!(
        f.contains("Review / filtered") && f.contains("#8A4A00"),
        "{f}"
    );
}

fn muc1_array_ref(
    pack_val: &serde_json::Value,
    n_middle: usize,
    mut dup_c_at: Option<usize>,
) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let units = &pack_val["units"];
    let middle = ["X", "A", "B", "X", "D", "E", "C", "X"].into_iter().cycle();
    let head = ["1", "2", "3", "4", "5", "C"].into_iter();
    let order = head
        .chain(middle.take(n_middle))
        .chain(["6p", "7", "8", "9"]);
    let mut coding = String::new();
    for (i, sym) in order.enumerate() {
        let u = units[sym].as_str().ok_or("missing MUC1 unit")?;
        if sym == "X" && dup_c_at.is_some_and(|at| i >= at) {
            coding.push_str(&u.replacen("CCCCCCCA", "CCCCCCCCA", 1));
            dup_c_at = None;
        } else {
            coding.push_str(u);
        }
    }
    Ok(revcomp_bytes(coding.as_bytes()))
}

fn make_hifi_reads(
    flank_l: &[u8],
    flank_r: &[u8],
    haps: &[(&[u8], usize, u8)],
    pos0: i64,
    ref_len: i64,
) -> Vec<RawReadRecord> {
    let mut reads = Vec::new();
    let mut idx = 0_u32;
    for &(body, count, hp) in haps {
        let mut seq = Vec::with_capacity(flank_l.len() + body.len() + flank_r.len());
        seq.extend_from_slice(flank_l);
        seq.extend_from_slice(body);
        seq.extend_from_slice(flank_r);
        let qlen = u32::try_from(seq.len()).unwrap_or(0);
        for k in 0..count {
            idx += 1;
            let flag = if k % 2 == 0 { 0 } else { 0x10 };
            reads.push(RawReadRecord {
                qname: format!("r{idx}").into_bytes(),
                seq: seq.clone(),
                qual: vec![40_u8; seq.len()],
                ref_id: 0,
                pos0,
                end0: pos0 + ref_len,
                mapq: 60,
                flag,
                next_ref_id: -1,
                next_pos0: -1,
                tlen: 0,
                hp: Some(hp),
                rq: Some(0.999),
                cpg_meth: None,
                has_sa: false,
                lead_soft_clip: 0,
                trail_soft_clip: 0,
                cigar_ops: vec![qlen << 4],
                off_target: false,
            });
        }
    }
    reads
}

fn pseudo_flank(seed: u64, len: usize) -> Vec<u8> {
    const BASES: [u8; 4] = *b"ACGT";
    let mut x = seed;
    (0..len)
        .map(|_| {
            x = x.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            BASES[((x >> 32) as usize) & 3]
        })
        .collect()
}

fn call_muc1_to_html(
    spec: &tralala_core::catalog::LocusSpec,
    ref_ctx: &LocusRefContext,
    flanks: (&[u8], &[u8]),
    haps: &[(&[u8], usize, u8)],
    sample: &str,
) -> Result<String, Box<dyn std::error::Error>> {
    let ref_len = i64::try_from(ref_ctx.ref_window.len())?;
    let reads = make_hifi_reads(flanks.0, flanks.1, haps, 0, ref_len);
    let cfg = GenotypeConfig {
        tech: TechMode::HiFi,
        assay: AssayMode::Wgs,
        pcr: PcrMode::PcrFree,
        sex: Karyotype::Xx,
        ..GenotypeConfig::default()
    };
    let calls = vec![genotype_locus(spec, ref_ctx, &reads, &cfg, None)];
    let contigs = vec![(spec.chrom.clone(), u64::try_from(ref_ctx.ref_window.len())?)];
    let mut json_buf = Vec::new();
    let head: tralala_core::vcf::JsonHead<'_, ()> = (sample, None, None, None);
    write_json_report_filtered(&mut json_buf, head, &contigs, &calls, PassGqParams::DEFAULT)?;
    let json_str = String::from_utf8(json_buf)?;
    let parsed_val: serde_json::Value = serde_json::from_str(&json_str)?;
    assert!(
        parsed_val["loci"][0]["alleles"]
            .as_array()
            .is_some_and(|arr| arr.iter().all(|a| a.get("structure").is_none())),
        "ADTKD_MUC1 coding VNTR must omit STR architecture in post-pass JSON"
    );
    let parsed = input::parse_call(&json_str)?;
    let dir = tmp_dir(sample);
    let page = html::render(&parsed, &BTreeMap::new(), &args(&dir, 16), &stamp());
    fs::remove_dir_all(&dir)?;
    Ok(page)
}

#[test]
fn e2e_muc1_call_json_to_report_shows_dupc_and_zero_false_wt_cards()
-> Result<(), Box<dyn std::error::Error>> {
    let pack_path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../packs/ADTKD_MUC1/pack.json");
    let raw_pack = fs::read_to_string(&pack_path)?;
    let pack_val: serde_json::Value = serde_json::from_str(&raw_pack)?;
    let mut spec = load_pack_json(&raw_pack, "hg38")?;

    let flank_l = pseudo_flank(0x1111_2222_3333_4444, 600);
    let flank_r = pseudo_flank(0x9999_8888_7777_6666, 600);
    let ref_body = muc1_array_ref(&pack_val, 10, None)?;
    let short_hap = muc1_array_ref(&pack_val, 12, None)?;
    let wt_hap = muc1_array_ref(&pack_val, 16, None)?;
    let mut_hap = muc1_array_ref(&pack_val, 16, Some(14))?;

    spec.start0 = 600;
    spec.end = 600 + u64::try_from(ref_body.len())?;
    let ref_window = [flank_l.as_slice(), ref_body.as_slice(), flank_r.as_slice()].concat();
    let ref_ctx = LocusRefContext::from_window(&spec, 0, &ref_window)?;
    let flanks = (flank_l.as_slice(), flank_r.as_slice());

    let mut_page = call_muc1_to_html(
        &spec,
        &ref_ctx,
        flanks,
        &[(&short_hap, 16, 1), (&mut_hap, 16, 2)],
        "muc1-pos",
    )?;
    let mut_findings = section(&mut_page, "findings-h");
    assert!(
        mut_findings.contains("Pathogenic VNTR mutation (dupC)")
            && mut_findings.contains("confirm by orthogonal assay"),
        "{mut_findings}"
    );
    assert!(section(&mut_page, "calls-h").contains("VNTRMUT"));

    let wt_page = call_muc1_to_html(
        &spec,
        &ref_ctx,
        flanks,
        &[(&short_hap, 16, 1), (&wt_hap, 16, 2)],
        "muc1-wt",
    )?;
    let wt_findings = section(&wt_page, "findings-h");
    assert!(!wt_findings.contains("VNTRMUT") && !wt_findings.contains("dupC"));
    assert!(!wt_page.contains("VNTRMUT"));
    Ok(())
}

/// A mutation detected where the size is a no-call (no read of the flanks) is still a finding.
#[test]
fn detected_mutation_at_a_size_no_call_is_a_finding() {
    let page = render_one(
        r#""pack_gene": "MUC1", "motifs": ["ACC"], "alleles": [], "no_reads": true, "no_call_reason": "thin_evidence",
        "read_counts": {"enclosing": 0, "spanning_pairs": 0, "flanking_partial": 3, "anchored_irr": 0, "paired_irr": 0, "censored_long": 0},
        "str_zyg": null, "str_band": [], "str_flags": ["THIN_EVIDENCE"],
        "repeat_mut": {"status": "detected", "filters": [], "hap_depth": 18.0, "wt_depth": 36, "spanning_reads": 0, "minor_hap_reads": null,
          "calls": [{"canonical_name": "X:59dupC", "catalog_id": "dupC", "tier": "catalog", "copy_state": 1, "mut_count": 14, "wt_count": 36, "phred_qual": 99, "is_pathogenic": true}]}"#,
        16,
    );
    assert!(section(&page, "findings-h").contains("dupC"));
    assert!(!page.contains("No locus could be assessed"));
    assert!(!page.contains("not assessable"));
}
