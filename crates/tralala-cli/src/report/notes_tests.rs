//! Second clarity pass (ws-22g): findings by severity, notes, flag sentences that never
//! contradict the classification, folded implied flags, short-read VNTRs.

use super::clarity_tests::{render_one, section};
use super::*;

/// A locus `id` with `zyg` (`null` for none), its `str_flags` and extra `JSON` fields.
/// One `9`-unit allele unless `extra` brings its own `alleles`.
fn locus(id: &str, zyg: &str, flags: &str, extra: &str) -> String {
    let alleles = if extra.contains("\"alleles\"") {
        ""
    } else {
        r#", "alleles": [{"repcn": 9, "ci_lo": 9, "ci_hi": 9}]"#
    };
    format!(
        r#"{{"locus_id": "{id}", "chrom": "chr1", "pos_1based": 1, "end_1based": 9, "motifs": ["CAG"],
        "gq": 9, "str_band": ["normal"], "str_zyg": {zyg}, "str_flags": [{flags}] {alleles} {extra}}}"#
    )
}

/// A short-read `VNTR` whose alleles are both lower bounds (open CIs).
const VNTR: &str = r#", "motifs": ["ACCCCACCCCACCCCACCCCACCCCACCCCACCCCACCCCACCCCACCCCACCCCACCCC"],
    "alleles": [{"repcn": 3, "ci_lo": 3, "ci_hi": null}, {"repcn": 3, "ci_lo": 3, "ci_hi": null}]"#;

fn page(loci: &[String]) -> String {
    let json = format!(
        r#"{{"version": "0.3.0", "sample": "s", "loci": [{}]}}"#,
        loci.join(",")
    );
    let call: model::CallJson = serde_json::from_str(&json).unwrap();
    let dir = tests::tmp_dir("notes");
    let page = html::render(
        &call,
        &std::collections::BTreeMap::new(),
        &tests::args(&dir, 16),
        &tests::stamp(),
    );
    fs::remove_dir_all(&dir).unwrap();
    page
}

/// Positions of `#id` links in `text`, in `ids` order.
fn order(text: &str, ids: &[&str]) -> Vec<usize> {
    ids.iter()
        .map(|id| {
            text.find(&format!("href=\"#{id}\""))
                .unwrap_or_else(|| panic!("{id}"))
        })
        .collect()
}

#[test]
fn findings_go_by_severity_and_flag_only_normals_are_notes() {
    let loci = [
        locus("MOS", "\"unaffected\"", "\"MOSAIC_NORMAL\"", ""),
        locus("INC", "\"inconclusive\"", "", ""),
        locus("NONE", "null", "", ""),
        locus("CAR", "\"carrier\"", "", ""),
        locus("PAT", "\"affected\"", "", ""),
        locus("RISK", "\"at_risk\"", "", ""),
        format!(
            r#"{{"locus_id": "MUC", "chrom": "chr1", "pos_1based": 1, "end_1based": 9, "gq": 0,
            "str_zyg": "unaffected", "str_band": ["normal", "normal"] {VNTR}}}"#
        ),
    ];
    let p = page(&loci);
    let f = section(&p, "findings-h");
    let o = order(f, &["PAT", "RISK", "CAR", "INC", "NONE"]);
    assert!(o.windows(2).all(|w| w[0] < w[1]), "{o:?}");
    assert!(!f.contains("#MOS\"") && !f.contains("#MUC\""));
    let n = section(&p, "notes-h");
    assert!(n.contains(">Notes<"));
    let o = order(n, &["MUC", "MOS"]);
    assert!(o[0] < o[1]);
    assert!(n.contains(
        "Not assessable with short reads: VNTR longer than the fragments; use a dedicated assay (e.g. long-read sequencing)"
    ));
}

#[test]
fn a_short_read_vntr_with_lower_bound_alleles_is_not_assessable() {
    let body = format!(r#""str_zyg": "unaffected", "str_band": ["normal", "normal"] {VNTR}"#);
    let p = render_one(&body, 16);
    assert!(p.contains(">Not assessable<"), "table classification");
    assert!(!p.contains(">Normal<"));
    let long = format!(r#""read_counts": {{"censored_long": 3}}, {body}"#);
    assert!(
        !render_one(&long, 16).contains(">Not assessable<"),
        "long reads size it"
    );
    let short_motif = body.replace(
        "ACCCCACCCCACCCCACCCCACCCCACCCCACCCCACCCCACCCCACCCCACCCCACCCC",
        "ACCCCACCCC",
    );
    assert!(!render_one(&short_motif, 16).contains(">Not assessable<"));
}

#[test]
fn flag_sentences_never_contradict_the_classification() {
    let all = r#""POOL_ONLY", "LOWER_BOUND_SIZE", "MOSAIC_NORMAL", "CLASS_UNRESOLVED", "THIN_PM1",
        "SINGLE_READ_ALLELE", "EXPANSION_EVIDENCE", "POOL_SHARED", "SATELLITE_FLANK""#;
    for zyg in [
        "\"unaffected\"",
        "\"affected\"",
        "\"carrier\"",
        "\"at_risk\"",
        "null",
    ] {
        let p = page(&[locus(
            "L",
            zyg,
            all,
            r#", "low_support": true, "biallelic_ridge": true"#,
        )]);
        for bad in [
            "held at Inconclusive",
            "classification is Inconclusive",
            "is Inconclusive",
        ] {
            assert!(!p.contains(bad), "{zyg}: {bad}");
        }
    }
    assert_eq!(
        findings::flag_text("CLASS_UNRESOLVED").unwrap().0,
        "No read shows which motif class the allele carries; the worst plausible class was used for classification."
    );
}

#[test]
fn implied_flags_fold_into_the_specific_one_but_stay_listed() {
    let pool = locus(
        "C9",
        "\"inconclusive\"",
        "\"POOL_ONLY\"",
        r#", "lower_bound_bp": 150, "alleles": [{"repcn": 90, "ci_lo": 90, "ci_hi": null, "allele_bp": 540}]"#,
    );
    let p = page(&[pool]);
    let f = section(&p, "findings-h");
    assert!(f.contains("Expansion beyond read length suggested only"));
    assert!(
        !f.contains("GC content"),
        "LowerBound folded into POOL_ONLY"
    );
    let sec = &p[p.find("<section id=\"C9\"").unwrap()..];
    let sec = &sec[..sec.find("</section>").unwrap()];
    assert!(!sec.contains("GC content") && sec.contains("POOL_ONLY</b>"));
    assert!(section(&p, "calls-h").contains("POOL_ONLY, LowerBound"));
    assert!(
        section(&p, "flags-h").contains("GC content"),
        "glossary keeps every flag"
    );

    let ridge = locus(
        "R",
        "\"inconclusive\"",
        "",
        r#", "biallelic_ridge": true, "both_alleles_ge": 40"#,
    );
    let p = page(&[ridge]);
    let sec = &p[p.find("<section id=\"R\"").unwrap()..];
    let sec = &sec[..sec.find("</section>").unwrap()];
    assert_eq!(sec.matches("<li>").count(), 1, "one explanation: the ridge");
    assert!(sec.contains("BIALLELIC_RIDGE</b>") && sec.contains("at least 40 units"));
    assert!(section(&p, "flags-h").contains("BOTH_GE≥40"));
}
