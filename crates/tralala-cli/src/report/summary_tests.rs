//! What was analysed (ws-22h): the "Analysis" card under the title and the "Loci analysed" table.

use super::clarity_tests::{render_one, section};
use super::tests::{CALL, PACK, PROV, render_fixture, render_with};
use super::*;

/// [`PROV`] with platform, assay, build, reference and read statistics recorded.
fn full_prov() -> String {
    PROV.replace(
        "--json c.json",
        "--tech ont --assay capture -b hg38 --json c.json",
    )
    .replace(
        "\"inputs\": [",
        "\"inputs\": [{\"role\": \"reference_fai\", \"path\": \"/ref/hg38.fa.fai\", \"size_bytes\": 1, \"sha256\": \"dddddddddddd1111\"},",
    )
    .replace(
        "\"sample\": \"S1\"",
        "\"reads\": {\"read_length_median\": 150, \"read_length_mean\": 148.24, \"insert_size_median\": 350}, \"sample\": \"S1\"",
    )
}

/// The `Analysis` card.
fn card(page: &str) -> &str {
    let at = page.find("id=\"analysis\"").expect("an Analysis card");
    let end = at + page[at..].find("</dl>").unwrap();
    &page[at..end]
}

#[test]
fn the_analysis_card_says_what_was_analysed_before_the_findings() {
    let page = render_with(&CALL.replacen("{\n", &format!("{{\n{}", full_prov()), 1));
    assert!(page.find("id=\"analysis\"") < page.find("findings-h"));
    let c = card(&page);
    for want in [
        ">Sample<",
        "Oxford Nanopore (long reads)",
        "median 150 bp, mean 148 bp (at the loci, not library-wide); locus insert median 350 bp",
        "Targeted capture (exome/panel)",
        "Targeted genotyping of 3 known disease-associated repeat loci (tralala locus packs, pack set cccccccccccc). Not a genome-wide repeat-expansion scan.",
        "2 assessed, 1 without reads (outside the sequenced regions)",
        "hg38 (GRCh38)",
        "hg38.fa.fai",
        "dddddddddddd",
        "tralala 0.3.0 · commit abc1234",
        "2026-11-20T16:05:12Z",
    ] {
        assert!(c.contains(want), "{want}: {c}");
    }
    assert!(
        c.matches("<dt title=\"").count() >= 9,
        "every field explains itself"
    );
    assert!(!c.contains("small-caps") && !c.contains("text-transform"));
}

#[test]
fn the_card_without_provenance_says_what_is_not_recorded() {
    let page = render_fixture(16);
    let c = card(&page);
    assert!(c.contains("Targeted genotyping of 3 known disease-associated repeat loci (tralala locus packs). Not a genome-wide repeat-expansion scan."));
    assert!(c.contains("not recorded"));
    assert!(c.contains("2 assessed, 1 without reads"));
}

#[test]
fn platform_and_assay_read_as_words() {
    assert_eq!(summary::platform("sr"), "Illumina-type short reads");
    assert_eq!(summary::platform("hifi"), "PacBio HiFi (long reads)");
    assert_eq!(summary::platform("ont"), "Oxford Nanopore (long reads)");
    assert_eq!(summary::assay("wgs"), "Whole genome");
    assert_eq!(summary::assay("amplicon"), "Amplicon");
    assert_eq!(summary::assay("capture"), "Targeted capture (exome/panel)");
    assert_eq!(
        summary::build_name("tralala call -b hg19 -r x"),
        "hg19 (GRCh37)"
    );
    assert_eq!(summary::build_name("tralala call -r x"), "hg38 (GRCh38)");
}

#[test]
fn loci_analysed_lists_every_catalogue_locus_with_pack_ranges_and_status() {
    let page = render_fixture(16);
    let s = section(&page, "loci-h");
    assert!(s.contains("Loci analysed (3)"));
    assert!(s.contains("<details") && !s.contains("<details open"));
    for id in ["FTDALS1_C9orf72", "DM1_DMPK", "HMNR7_VWA1"] {
        assert!(s.contains(&format!(">{id}<")), "{id}");
    }
    let c9 = &s[s.find(">FTDALS1_C9orf72<").unwrap()..];
    let c9 = &c9[..c9.find("</tr>").unwrap()];
    assert!(c9.contains("Frontotemporal dementia and/or ALS") && c9.contains(">AD<"));
    assert!(c9.contains(">1–24<") && c9.contains(">≥61<") && c9.contains(">assessed<"));
    let vwa1 = &s[s.find(">HMNR7_VWA1<").unwrap()..];
    assert!(vwa1[..vwa1.find("</tr>").unwrap()].contains(">no reads<"));
    assert!(page.find("loci-h") < page.find("methods-h"));
    let _ = PACK;
    let vntr = render_one(
        r#""motifs": ["ACCCCACCCCACCCCACCCCACCCC"], "str_zyg": "unaffected",
        "alleles": [{"repcn": 3, "ci_lo": 3, "ci_hi": null}, {"repcn": 3, "ci_lo": 3, "ci_hi": null}]"#,
        16,
    );
    assert!(section(&vntr, "loci-h").contains(">not assessable<"));
}

/// ws-48: a no-call with reads is not "no reads": capture (case C) and thin evidence (case B)
/// each get a plain sentence with the locus's read count; only a locus without reads is listed
/// as one.
#[test]
fn no_calls_with_reads_say_why_instead_of_no_reads() {
    let vwa1 = r#""alleles": [], "read_counts": {}, "pack_gene": "VWA1",
   "str_band": [], "str_zyg": null, "str_flags": [], "no_reads": true}"#;
    let with = |reason: &str, flag: &str| {
        let l = format!(
            r#""alleles": [], "read_counts": {{"enclosing": 8, "flanking_partial": 4, "paired_irr": 1}}, "pack_gene": "VWA1",
   "str_band": [], "str_zyg": null, "str_flags": ["{flag}"], "no_reads": true, "no_call_reason": "{reason}"}}"#
        );
        render_with(&CALL.replace(vwa1, &l))
    };
    let page = with("capture_pool_empty", "CAPTURE_POOL_EMPTY");
    assert!(page.contains("Locus covered (12 reads), but an expansion cannot be assessed with this capture assay; confirm with RP-PCR or long-read sequencing."), "{page}");
    assert!(!page.contains("not assessed (no reads)"));
    assert!(card(&page).contains("2 assessed, 0 without reads (outside the sequenced regions), 1 with reads but not assessable"));
    let page = with("thin_evidence", "THIN_EVIDENCE");
    assert!(page.contains("Too few reads (12) to genotype the locus; insufficient evidence for a call. Repeat at higher depth or confirm by an orthogonal method."), "{page}");
    assert!(!page.contains("not assessed (no reads)"));
    assert!(render_fixture(16).contains("1 of 3 loci not assessed (no reads)"));
}
