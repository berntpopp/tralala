//! Clarity review (ws-22f): findings first, plain classification and flag wording, collapsed
//! normal loci, abbreviated motifs, methods and limits.

use std::collections::BTreeMap;
use std::fs;

use super::tests::{CALL, PROV, args, render_fixture, render_locus, render_with, stamp, tmp_dir};
use super::*;

/// One locus with the `JSON` fields `body` (`motifs`, `str_zyg` and the rest), no packs.
pub(super) fn render_one(body: &str, max_reads: usize) -> String {
    let json = format!(
        r#"{{"version": "0.3.0", "sample": "s", "loci": [{{"locus_id": "L", "chrom": "chr1", "pos_1based": 1,
        "end_1based": 9, "gq": 9, {body}}}]}}"#
    );
    let call: model::CallJson = serde_json::from_str(&json).unwrap();
    let dir = tmp_dir("one");
    let page = html::render(&call, &BTreeMap::new(), &args(&dir, max_reads), &stamp());
    fs::remove_dir_all(&dir).unwrap();
    page
}

/// The `<section>` whose heading has id `h`.
pub(super) fn section<'a>(page: &'a str, h: &str) -> &'a str {
    let at = page
        .find(&format!("id=\"{h}\""))
        .unwrap_or_else(|| panic!("no #{h}"));
    let start = page[..at].rfind("<section").unwrap();
    let end = at + page[at..].find("</section>").unwrap();
    &page[start..end]
}

#[test]
fn findings_come_first_and_list_only_loci_that_are_not_plainly_normal() {
    let page = render_fixture(16);
    let f = section(&page, "findings-h");
    assert!(page.find("findings-h") < page.find("calls-h"));
    assert!(f.contains("C9orf72") && f.contains("5 / ≥220"));
    assert!(f.contains("Pathogenic range (heterozygous)"));
    assert!(f.contains("No read spans the expanded allele; the size shown is a lower bound."));
    assert!(!f.contains("DMPK"), "DMPK is plainly normal");
}

#[test]
fn no_findings_says_how_many_loci_are_normal() {
    let normal = CALL
        .replace("\"str_zyg\": \"affected\"", "\"str_zyg\": \"unaffected\"")
        .replace("[\"LOWER_BOUND_SIZE\"]", "[]");
    let page = render_with(&normal);
    let f = section(&page, "findings-h");
    assert!(f.contains("No findings: all 2 assessed loci are in the normal range."));
}

#[test]
fn classification_wording_replaces_affected_and_unaffected() {
    let page = render_fixture(16);
    let calls = section(&page, "calls-h");
    assert!(calls.contains(">Classification<"));
    assert!(calls.contains(">Pathogenic range (heterozygous)<") && calls.contains(">Normal<"));
    assert!(!page.contains(">Affected<") && !page.contains(">Unaffected<"));
    let both = render_locus(
        r#""alleles": [{"repcn": 90, "ci_lo": 80, "ci_hi": 99}, {"repcn": 95, "ci_lo": 90, "ci_hi": 99}],
        "str_band": ["pathogenic", "pathogenic"], "str_flags": []"#,
        16,
    );
    assert!(both.contains("Pathogenic range (biallelic)"));
    assert!(both.contains("both alleles in the pathogenic range"));
    let one = render_locus(
        r#""alleles": [{"repcn": 9, "ci_lo": 9, "ci_hi": 9}, {"repcn": 95, "ci_lo": 90, "ci_hi": 99}],
        "str_band": ["normal", "pathogenic"], "str_flags": []"#,
        16,
    );
    assert!(one.contains("· allele 2 in the pathogenic range</li>"));
    for (zyg, want) in [
        (Some("at_risk"), "Reduced-penetrance / risk range"),
        (Some("carrier"), "Carrier"),
        (Some("unaffected"), "Normal"),
        (Some("inconclusive"), "Inconclusive"),
        (None, "Not classified"),
    ] {
        let l = model::Locus {
            str_zyg: zyg.map(str::to_owned),
            ..model::Locus::default()
        };
        assert_eq!(findings::classification(&l).0, want);
    }
}

#[test]
fn long_or_many_motifs_are_abbreviated_with_the_full_list_kept() {
    let vntr: Vec<String> = (0..36).map(|i| format!("{i:0>60}")).collect();
    let (short, full) = findings::motif_label(&vntr);
    assert_eq!(short, "VNTR, 60-bp unit (36 variants)");
    assert!(full.contains(&vntr[35]));
    let many: Vec<String> = ["GCG", "GCA", "GCC", "GCT", "GGC"]
        .map(str::to_owned)
        .to_vec();
    assert_eq!(findings::motif_label(&many).0, "GCG + 4 more");
    let two: Vec<String> = ["CAG", "CTG"].map(str::to_owned).to_vec();
    assert_eq!(findings::motif_label(&two).0, "CAG, CTG");
    let page = render_one(&format!(r#""motifs": {vntr:?}, "alleles": []"#), 16);
    assert!(page.contains("VNTR, 60-bp unit (36 variants)"));
    assert!(page.contains(&format!("title=\"{}", vntr[0])));
}

#[test]
fn the_calls_table_fits_without_scrolling_and_keeps_ids_in_titles() {
    let page = render_fixture(16);
    let calls = section(&page, "calls-h");
    assert!(!calls.contains("min-width:900px"));
    assert!(calls.contains("title=\"FTDALS1_C9orf72\""));
    assert!(!calls.contains("FTDALS1_C9orf72</span>"));
    assert!(calls.contains("Reads (spanning / in repeat)"));
    assert!(calls.contains(">normal<"), "one shared band shown once");
    assert!(!calls.contains("normal / normal"));
}

#[test]
fn every_known_flag_has_a_sentence_and_a_follow_up() {
    for f in [
        "POOL_ONLY",
        "LOWER_BOUND_SIZE",
        "MOSAIC_NORMAL",
        "MOSAIC_PREMUTATION",
        "CLASS_UNRESOLVED",
        "LowSupport",
        "BIALLELIC_RIDGE",
        "BOTH_GE≥40",
        "CAPTURE_LB",
        "LowerBound",
        "THIN_PM1",
        "SINGLE_READ_ALLELE",
        "EXPANSION_EVIDENCE",
        "WideCI",
        "POOL_SHARED",
        "SATELLITE_FLANK",
        "LongGqHomLean",
        "LongGqSomaticSe",
        "LongGqMixedMotif",
        "PARTIAL_CLASS_PURE",
    ] {
        let (what, next) = findings::flag_text(f).unwrap_or_else(|| panic!("{f}"));
        assert!(what.ends_with('.') && !next.is_empty(), "{f}");
    }
    assert!(findings::flag_text("MOSAIC_PREMUTATION").is_some_and(|t| t.0.contains("premutation")));
    assert!(findings::flag_text("BOTH_GE≥40").is_some_and(|t| t.0.contains("40")));
    assert!(findings::flag_text("NOT_A_FLAG").is_none());
    let pool = findings::flag_text("POOL_ONLY").unwrap();
    assert!(
        pool.0
            .starts_with("Expansion beyond read length suggested only by in-repeat")
    );
    assert!(pool.1.contains("RP-PCR or long-read sequencing"));
}

#[test]
fn flags_are_explained_under_the_locus_and_in_a_glossary_of_those_present() {
    let page = render_fixture(16);
    let c9 = &page[page.find("<section id=\"FTDALS1_C9orf72\"").unwrap()..];
    let c9 = &c9[..c9.find("</section>").unwrap()];
    assert!(c9.contains("No read spans the expanded allele; the size shown is a lower bound."));
    let g = section(&page, "flags-h");
    assert!(g.contains("Flags in this report") && g.contains("LOWER_BOUND_SIZE"));
    assert!(!g.contains("POOL_ONLY"));
    assert!(page.find("flags-h") < page.find("prov-h"));
}

#[test]
fn plainly_normal_loci_collapse_and_embed_only_the_shown_reads() {
    let page = render_fixture(16);
    let normal = section(&page, "normal-h");
    assert!(normal.contains("Normal loci (1)") && normal.contains("id=\"DM1_DMPK\""));
    assert!(page.find("normal-h") > page.find("<section id=\"FTDALS1_C9orf72\""));
    let at = page.find("id=\"DM1_DMPK\"").unwrap();
    let open = page[..at].rfind("<details").unwrap();
    assert!(!page[open..at].contains(" open"), "closed");
    assert!(page[at..].contains("<summary"));
    assert!(
        page[at..page[at..].find("</summary>").unwrap() + at]
            .contains("DMPK</i> · 12 / ≥14 · normal")
    );
    assert!(!page[..page.find("<section id=\"FTDALS1_C9orf72\"").unwrap()].ends_with("<summary"));
    let reads = r#""read_evidence": [
        {"kind": "spanning", "allele": 0, "units": 5, "flank_l": 9, "flank_r": 9, "strand": "+", "segs": [[0, 15]]},
        {"kind": "spanning", "allele": 0, "units": 5, "flank_l": 9, "flank_r": 9, "strand": "+", "segs": [[0, 15]]},
        {"kind": "spanning", "allele": 0, "units": 5, "flank_l": 9, "flank_r": 9, "strand": "+", "segs": [[0, 15]]}]"#;
    let locus = |zyg: &str| {
        format!(
            r#""motifs": ["CAG"], "alleles": [{{"repcn": 5, "ci_lo": 5, "ci_hi": 5}}], "str_band": ["normal"], "str_zyg": "{zyg}", {reads}"#
        )
    };
    let shut = render_one(&locus("unaffected"), 2);
    assert!(!shut.contains("class=\"rd x\"") && !shut.contains("data-act=\"all\""));
    let open = render_one(&locus("carrier"), 2);
    assert!(open.contains("class=\"rd x\"") && open.contains("Show all 3 reads"));
}

#[test]
fn the_header_labels_sample_read_group_assay_and_reference() {
    let prov = PROV
        .replace("--json c.json", "--tech ont --assay amplicon --json c.json")
        .replace(
            "\"inputs\": [",
            "\"inputs\": [{\"role\": \"reference_fai\", \"path\": \"/ref/hg38.fa.fai\", \"size_bytes\": 1},",
        );
    let page = render_with(&CALL.replacen("{\n", &format!("{{\n{prov}"), 1));
    let head = &page[..page.find("</header>").unwrap()];
    assert!(head.contains(">Sample<"), "{head}");
    assert!(head.contains("(read group SM S1)"));
    assert!(head.contains("Oxford Nanopore (long reads)") && head.contains(">Amplicon<"));
    assert!(head.contains("hg38.fa.fai"));
}

#[test]
fn population_line_names_each_allele_and_its_share() {
    let page = render_fixture(16);
    assert!(
        page.contains("gnomAD v3.1: allele 1 (5 units): 50.0% of alleles ≥ 5; allele 2 (≥220) exceeds the largest listed size (8)."),
        "{page}"
    );
}

#[test]
fn pileup_axes_are_labelled_and_extrapolated_upper_ends_are_noted() {
    let page = render_fixture(16);
    let c9 = &page[page.find("<section id=\"FTDALS1_C9orf72\"").unwrap()..];
    let pile = &c9[c9.find("class=\"pile\"").unwrap()..];
    assert!(pile.contains(">repeat units</text>"));
    assert!(c9.contains("upper CI end extrapolated from reads ending in the repeat"));
    assert_eq!(
        c9.matches("upper CI end extrapolated").count(),
        1,
        "only allele 2 (CI 202–601 against 220)"
    );
}

#[test]
fn methods_and_limits_come_before_provenance() {
    let page = render_fixture(16);
    let m = section(&page, "methods-h");
    assert!(page.find("methods-h") < page.find("prov-h"));
    for want in [
        "Spanning",
        "In repeat",
        "Pooled",
        "DNA methylation",
        "measured, not interpreted",
        "VNTR repeat lengths (e.g. MUC1) on short reads",
        "dupC-class",
        "mosaic",
        "locus packs",
        "gnomAD v3.1",
        "Research use only",
    ] {
        assert!(m.contains(want), "{want}");
    }
}

#[test]
fn zero_not_assessed_loci_are_not_mentioned() {
    let call: model::CallJson = serde_json::from_str(CALL).unwrap();
    let assessed = model::CallJson {
        loci: call
            .loci
            .into_iter()
            .filter(|l| l.no_reads != Some(true))
            .collect(),
        ..model::CallJson::default()
    };
    let dir = tmp_dir("zero-na");
    let page = html::render(&assessed, &BTreeMap::new(), &args(&dir, 16), &stamp());
    fs::remove_dir_all(&dir).unwrap();
    assert!(!page.contains("loci not assessed"));
}

#[test]
fn capture_and_read_length_lower_bounds_are_flags() {
    let l: model::Locus = serde_json::from_str(
        r#"{"alleles": [{"repcn": 20, "ci_lo": 20, "ci_hi": 20, "allele_bp": 60},
                       {"repcn": 90, "ci_lo": 90, "ci_hi": null, "allele_bp": 270}],
            "lower_bound_bp": 150, "capture_lower_bound": true, "str_zyg": "unaffected"}"#,
    )
    .unwrap();
    assert_eq!(l.flags(), ["CAPTURE_LB", "LowerBound"]);
    assert!(!findings::plainly_normal(&l));
    let fits = model::Locus {
        lower_bound_bp: Some(300),
        capture_lower_bound: false,
        ..l
    };
    assert_eq!(fits.flags(), Vec::<String>::new());
}

#[test]
fn read_markers_reference_shared_shapes_and_collapsed_loci_thin_their_dots() {
    let page = render_fixture(16);
    assert!(
        page.contains("<polygon id=\"ar\"") && page.contains("<use class=\"arw\" href=\"#ar\"")
    );
    assert!(!page.contains("<polygon class=\"arw\""));
    assert!(
        page.contains("<rect x=\"0%\" width=\""),
        "compact read rows"
    );
    assert!(!page.contains("y=\"0\" width") && !page.contains(".000%"));
    let reads: String = (0..40)
        .map(|k| format!(r#"{{"kind": "spanning", "allele": 0, "units": {k}, "flank_l": 9, "flank_r": 9, "strand": "+", "segs": [[0, 15]]}}"#))
        .collect::<Vec<_>>()
        .join(",");
    let locus = |zyg: &str| {
        format!(
            r#""motifs": ["CAG"], "alleles": [{{"repcn": 5, "ci_lo": 5, "ci_hi": 5}}], "str_band": ["normal"], "str_zyg": "{zyg}", "read_evidence": [{reads}]"#
        )
    };
    assert_eq!(
        render_one(&locus("unaffected"), 4)
            .matches("<circle data-r")
            .count(),
        4
    );
    assert_eq!(
        render_one(&locus("carrier"), 4)
            .matches("<circle data-r")
            .count(),
        16
    );
}

/// The advisory `PARTIAL_CLASS_<CLASS>` names the class as the pack writes it (`zero_AGG`), the
/// flag token itself staying upper case (ws-28).
#[test]
fn partial_class_flag_names_the_pack_class() {
    let locus: model::Locus = serde_json::from_value(serde_json::json!({
        "locus_id": "FXS_FMR1",
        "str_zyg": "inconclusive",
        "str_flags": ["PARTIAL_CLASS_ZERO_AGG"]
    }))
    .unwrap();
    let pack = model::Pack {
        classes: vec!["default".to_owned(), "zero_AGG".to_owned()],
        ..model::Pack::default()
    };
    let named = findings::locus_flags(&locus, Some(&pack));
    assert!(
        named.contains("PARTIAL_CLASS_ZERO_AGG") && named.contains("suggest zero_AGG"),
        "{named}"
    );
    let bare = findings::locus_flags(&locus, None);
    assert!(bare.contains("suggest ZERO_AGG"), "{bare}");
}
