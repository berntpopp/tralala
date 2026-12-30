use std::collections::BTreeMap;
use std::ffi::OsString;
use std::fs;
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};

use super::*;

pub(super) const CALL: &str = r#"{
 "version": "0.3.0",
 "sample": "<script>alert(\"x\")</script>&",
 "loci": [
  {"locus_id": "FTDALS1_C9orf72", "chrom": "chr9", "pos_1based": 27573529, "end_1based": 27573546,
   "motifs": ["GGCCCC"], "gq": 7,
   "alleles": [{"repcn": 5, "ci_lo": 5, "ci_hi": 5, "branch_id": "default"},
               {"repcn": 220, "ci_lo": 202, "ci_hi": 601, "branch_id": "default"}],
   "read_counts": {"enclosing": 3, "spanning_pairs": 0, "flanking_partial": 0, "anchored_irr": 0, "paired_irr": 0, "censored_long": 2},
   "pack_gene": "C9orf72", "str_band": ["normal", "pathogenic"], "str_zyg": "affected",
   "str_flags": ["LOWER_BOUND_SIZE"],
   "read_evidence": [
    {"kind": "spanning", "allele": 0, "units": 5, "flank_l": 60, "flank_r": 60, "strand": "+", "segs": [[0, 30]]},
    {"kind": "spanning", "allele": 0, "units": 5, "flank_l": 60, "flank_r": 60, "strand": "-", "segs": [[-1, 6], [0, 24]]},
    {"kind": "spanning", "allele": 0, "units": 4, "flank_l": 40, "flank_r": 60, "strand": "+", "segs": [[0, 24]]},
    {"kind": "in_repeat", "allele": 1, "units": 133, "flank_l": 60, "flank_r": 0, "strand": "+", "segs": [[0, 798]]},
    {"kind": "in_repeat", "allele": 1, "units": 185, "flank_l": 60, "flank_r": 0, "strand": "-", "segs": [[0, 1110]]},
    {"kind": "irr", "allele": null, "units": 25, "flank_l": 0, "flank_r": 0, "strand": "+", "segs": [[0, 150]]}
   ]},
  {"locus_id": "DM1_DMPK", "chrom": "chr19", "pos_1based": 45770205, "end_1based": 45770264,
   "motifs": ["CAG", "CTG"], "gq": 40,
   "alleles": [{"repcn": 12, "ci_lo": 12, "ci_hi": 12, "branch_id": "default"},
               {"repcn": 14, "ci_lo": 13, "ci_hi": null, "branch_id": "default"}],
   "read_counts": {"enclosing": 20, "spanning_pairs": 1, "flanking_partial": 2, "anchored_irr": 0, "paired_irr": 0, "censored_long": 0},
   "pack_gene": "DMPK", "str_band": ["normal", "normal"], "str_zyg": "unaffected", "str_flags": []},
  {"locus_id": "HMNR7_VWA1", "chrom": "chr1", "pos_1based": 1435798, "end_1based": 1435818,
   "motifs": ["GGCGCGGAGC"], "gq": 0, "alleles": [], "read_counts": {}, "pack_gene": "VWA1",
   "str_band": [], "str_zyg": null, "str_flags": [], "no_reads": true}
 ]
}"#;

pub(super) const PACK: &str = r#"{
 "identity": {"gene": "C9orf72"},
 "diseases": [{"name": "Frontotemporal dementia and/or ALS", "inheritance": "AD"}],
 "ranges": {"bands": [{"label": "normal", "min": 1, "max": 24}, {"label": "intermediate", "min": 25, "max": 60},
                      {"label": "pathogenic", "min": 61, "max": null}]},
 "segments": [{"length": {"kind": "empirical", "pmf": {"2": 0.5, "5": 0.25, "8": 0.25}}}],
 "provenance": {"/segments/0/length": [{"dataset": "gnomad_r3 STR (v3.1; Someone et al.)"}]}
}"#;

pub(super) fn tmp_dir(tag: &str) -> PathBuf {
    static N: AtomicUsize = AtomicUsize::new(0);
    let n = N.fetch_add(1, Ordering::Relaxed);
    let d = std::env::temp_dir().join(format!("tralala-report-{tag}-{}-{n}", std::process::id()));
    fs::create_dir_all(d.join("FTDALS1_C9orf72")).unwrap();
    fs::write(d.join("FTDALS1_C9orf72/pack.json"), PACK).unwrap();
    d
}

pub(super) fn args(dir: &std::path::Path, max_reads: usize) -> ReportArgs {
    ReportArgs {
        json: dir.join("call.json"),
        packs: dir.to_path_buf(),
        out: dir.join("out.html"),
        title: None,
        date: None,
        max_reads,
        redact: false,
    }
}

pub(super) fn stamp() -> html::Stamp {
    html::Stamp {
        generated: "2026-11-20T17:00:00Z".to_owned(),
        json_sha256: "f".repeat(64),
    }
}

pub(super) fn render_fixture(max_reads: usize) -> String {
    let call: model::CallJson = serde_json::from_str(CALL).unwrap();
    let dir = tmp_dir(&format!("r{max_reads}"));
    let packs = model::load_packs(&dir, &call.loci).unwrap();
    let page = html::render(&call, &packs, &args(&dir, max_reads), &stamp());
    fs::remove_dir_all(&dir).unwrap();
    page
}

#[test]
fn calls_table_has_one_row_per_assessed_locus() {
    let page = render_fixture(16);
    assert_eq!(page.matches("<tr class=\"call\"").count(), 2);
    assert!(page.contains("href=\"#FTDALS1_C9orf72\""));
    assert!(page.contains("href=\"#DM1_DMPK\""));
    assert!(!page.contains("id=\"HMNR7_VWA1\""));
    assert!(page.contains("5 / ≥220"), "lower-bound allele carries ≥");
    assert!(
        page.contains("12 / ≥14"),
        "open CI upper bound is a lower bound"
    );
    assert!(page.contains("12–12 / ≥13"));
    assert!(page.contains("3 / 2"), "spanning / in repeat");
    assert!(
        page.contains("<td class=\"r\" data-v=\"7\">7</td>")
            && page.contains("<td class=\"r\" data-v=\"40\">40</td>"),
        "GQ cells carry numeric data-v for sorting"
    );
    assert!(page.contains(">Pathogenic range (heterozygous)<") && page.contains(">Normal<"));
}

#[test]
fn no_reads_loci_are_counted_and_listed() {
    let page = render_fixture(16);
    assert!(page.contains("1 of 3 loci not assessed (no reads)"));
    assert!(page.contains("VWA1"));
}

#[test]
fn input_strings_are_escaped_and_output_is_offline_and_deterministic() {
    let page = render_fixture(16);
    assert!(page.contains("&lt;script&gt;alert(&quot;x&quot;)&lt;/script&gt;&amp;"));
    assert!(!page.contains("<script>alert"));
    assert_eq!(
        page.matches("<script>").count(),
        1,
        "one inline script, ours"
    );
    assert!(!page.contains("http"));
    assert_eq!(page, render_fixture(16));
}

#[test]
fn population_line_reports_the_share_at_or_above_each_allele() {
    let page = render_fixture(16);
    assert!(page.contains("allele 1 (5 units): 50.0% of alleles ≥ 5"));
    assert!(page.contains("allele 2 (≥220) exceeds the largest listed size (8)"));
    assert!(page.contains("No population size distribution in this pack."));
}

#[test]
fn pileups_render_with_evidence_and_a_note_without() {
    let page = render_fixture(16);
    assert_eq!(
        page.matches("class=\"pile\"").count(),
        3,
        "one pileup per C9orf72 allele, one for its unassigned read"
    );
    assert!(page.contains("Allele 2: ≥220 units"));
    assert!(page.contains("run call with --read-evidence for read plots"));
    assert!(render_fixture(2).contains("3 reads (2 shown)"));
}

#[test]
fn report_subcommand_writes_the_page_and_reports_bad_packs() {
    let dir = tmp_dir("cli");
    fs::write(dir.join("call.json"), CALL).unwrap();
    let a = args(&dir, 16);
    let argv = [
        "report",
        "--json",
        "call.json",
        "-p",
        ".",
        "-o",
        "out.html",
        "--date",
        "1 Jan 2026",
    ];
    let argv = argv.map(|s| match s {
        "call.json" => a.json.clone().into_os_string(),
        "." => a.packs.clone().into_os_string(),
        "out.html" => a.out.clone().into_os_string(),
        s => OsString::from(s),
    });
    crate::run_args(argv.clone(), &mut Vec::new()).unwrap();
    let page = fs::read_to_string(&a.out).unwrap();
    assert!(page.starts_with("<!doctype html>") && page.contains("1 Jan 2026"));

    fs::write(dir.join("FTDALS1_C9orf72/pack.json"), "{not json").unwrap();
    let err = crate::run_args(argv, &mut Vec::new()).unwrap_err();
    assert!(
        err.contains("invalid pack") && err.contains("FTDALS1_C9orf72"),
        "{err}"
    );
    fs::remove_dir_all(&dir).unwrap();

    let mut help = Vec::new();
    crate::run_args(
        [OsString::from("report"), OsString::from("--help")],
        &mut help,
    )
    .unwrap();
    assert!(
        String::from_utf8(help)
            .unwrap()
            .contains("--max-reads-per-allele")
    );
    assert!(crate::run_args([OsString::from("report")], &mut Vec::new()).is_err());
}

#[test]
fn population_label_comes_from_the_pack_provenance() {
    let label = |v: &str| model::population_label(&serde_json::from_str(v).unwrap());
    let ds =
        |d: &str| format!(r#"{{"provenance": {{"/segments/0/length": [{{"dataset": "{d}"}}]}}}}"#);
    assert_eq!(
        label(&ds("gnomad_r3 STR (v3.1; Rajan-Babu et al.)")),
        "gnomAD v3.1"
    );
    assert_eq!(label(&ds("1000G HGSVC")), "1000G");
    assert_eq!(label("{}"), "population (pack)");
}

#[test]
fn short_unlabelled_runs_are_absorbed_for_display() {
    let tidy = |segs: &[(i64, u32)]| pile::absorb_short_interruptions(segs, 3);
    // A 1 bp error joins the run before it and the neighbours of one motif merge.
    assert_eq!(tidy(&[(0, 30), (-1, 1), (0, 12)]), [(0, 43)]);
    // At the start it joins the following label; a run of two units or more stays an interruption.
    assert_eq!(
        tidy(&[(-1, 2), (1, 9), (-1, 6), (0, 3)]),
        [(1, 11), (-1, 6), (0, 3)]
    );
    // Only short runs: nothing to join, kept as an interruption.
    assert_eq!(tidy(&[(-1, 2)]), [(-1, 2)]);
}

#[test]
fn a_locus_without_allele_assignments_gets_one_all_reads_pileup() {
    let mut call: model::CallJson = serde_json::from_str(CALL).unwrap();
    for r in call.loci[0].read_evidence.iter_mut().flatten() {
        r.allele = None;
    }
    let dir = tmp_dir("all");
    let page = html::render(
        &call,
        &model::load_packs(&dir, &call.loci).unwrap(),
        &args(&dir, 16),
        &stamp(),
    );
    fs::remove_dir_all(&dir).unwrap();
    assert_eq!(page.matches("class=\"pile\"").count(), 1);
    assert!(
        page.contains("All reads</span><span style=\"color:#4E5563\">6 reads"),
        "{page}"
    );
}

/// Renders a one-locus call `JSON` built from `locus` (a `JSON` object body) without packs.
pub(super) fn render_locus(locus: &str, max_reads: usize) -> String {
    let json = format!(
        r#"{{"version": "0.3.0", "sample": "s", "loci": [{{"locus_id": "L", "chrom": "chr1", "pos_1based": 1,
        "end_1based": 9, "motifs": ["CAG"], "gq": 9, "str_zyg": "affected", {locus}}}]}}"#
    );
    let call: model::CallJson = serde_json::from_str(&json).unwrap();
    let dir = tmp_dir("locus");
    let page = html::render(&call, &BTreeMap::new(), &args(&dir, max_reads), &stamp());
    fs::remove_dir_all(&dir).unwrap();
    page
}

#[test]
fn call_level_lower_bounds_and_flags_are_shown() {
    let page = render_locus(
        r#""alleles": [{"repcn": 40, "ci_lo": 40, "ci_hi": 40}, {"repcn": 52, "ci_lo": 50, "ci_hi": 55}],
        "both_alleles_ge": 40, "biallelic_ridge": true, "low_support": true, "str_flags": ["X"]"#,
        16,
    );
    assert!(page.contains("≥40 / ≥52"), "{page}");
    assert_eq!(
        page.matches("X, BIALLELIC_RIDGE, BOTH_GE≥40, LowSupport")
            .count(),
        1,
        "table"
    );
    assert!(page.contains("BOTH_GE≥40</b>: Both alleles are at least 40 units long"));
    let page = render_locus(
        r#""alleles": [{"repcn": 30, "ci_lo": 30, "ci_hi": 30}], "capture_lower_bound": true"#,
        16,
    );
    assert!(page.contains(">≥30<"), "{page}");
}

#[test]
fn a_lower_bound_allele_shows_its_deciding_hpd() {
    // ws-39 (user decision 2026-11-21): `FILTER=LowerBound` marks the size, the CI stays the HPD.
    let page = render_locus(
        r#""alleles": [{"repcn": 13, "ci_lo": 13, "ci_hi": 13, "allele_bp": 78},
                       {"repcn": 199, "ci_lo": 120, "ci_hi": 300, "allele_bp": 1194}],
        "lower_bound_bp": 150"#,
        16,
    );
    assert!(page.contains("13 / ≥50 (199)"), "{page}");
    assert!(page.contains("120–300"), "{page}");
    assert!(page.contains("LowerBound"), "{page}");
}

#[test]
fn a_homozygous_lower_bound_marks_both_alleles() {
    let page = render_locus(
        r#""alleles": [{"repcn": 220, "ci_lo": 200, "ci_hi": 300}, {"repcn": 220, "ci_lo": 200, "ci_hi": 300}],
        "str_flags": ["LOWER_BOUND_SIZE"],
        "read_evidence": [{"kind": "in_repeat", "allele": 0, "units": 210, "flank_l": 60, "flank_r": 0, "segs": [[0, 630]]}]"#,
        16,
    );
    assert!(page.contains("≥220 / ≥220"));
    assert!(page.contains("≥220 (both)"));
    assert!(page.contains("Both alleles: ≥220 units"));
}

#[test]
fn a_json_without_loci_is_not_a_call_report() {
    assert!(serde_json::from_str::<model::CallJson>(r#"{"version": "1", "foo": 1}"#).is_err());
    let dir = tmp_dir("notcall");
    fs::write(dir.join("call.json"), r#"{"foo": 1}"#).unwrap();
    let a = args(&dir, 16);
    let argv = ["report", "--json"]
        .map(OsString::from)
        .into_iter()
        .chain([a.json.into_os_string()]);
    let argv = argv.chain([
        OsString::from("-p"),
        a.packs.into_os_string(),
        OsString::from("-o"),
        a.out.into_os_string(),
    ]);
    let err = crate::run_args(argv, &mut Vec::new()).unwrap_err();
    fs::remove_dir_all(&dir).unwrap();
    assert!(err.contains("invalid call JSON"), "{err}");
}

#[test]
fn locus_ids_cannot_reach_packs_outside_the_pack_dir() {
    let base = tmp_dir("trav");
    fs::create_dir_all(base.join("packs/ok")).unwrap();
    fs::create_dir_all(base.join("x")).unwrap();
    fs::write(base.join("x/pack.json"), PACK).unwrap();
    fs::write(base.join("packs/ok/pack.json"), PACK).unwrap();
    let loci: Vec<model::Locus> = ["../x", "ok/../../x", "/abs", "ok", "."]
        .iter()
        .map(|id| serde_json::from_str(&format!(r#"{{"locus_id": "{id}"}}"#)).unwrap())
        .collect();
    let packs = model::load_packs(&base.join("packs"), &loci).unwrap();
    fs::remove_dir_all(&base).unwrap();
    assert_eq!(packs.keys().collect::<Vec<_>>(), ["ok"]);
}

#[test]
fn an_open_ci_bar_runs_to_the_right_edge() {
    let page = render_fixture(16);
    let lo = 13f64.log10() / 2000f64.log10() * 100.0;
    let bar = format!("<rect x=\"{lo:.2}%\" y=\"16\" width=\"{:.2}%\"", 100.0 - lo);
    assert!(page.contains(&bar), "{bar}");
}

#[test]
fn a_zero_pmf_counts_as_no_distribution() {
    let call: model::CallJson = serde_json::from_str(CALL).unwrap();
    let dir = tmp_dir("zero");
    let zero = PACK.replace(
        r#"{"2": 0.5, "5": 0.25, "8": 0.25}"#,
        r#"{"2": 0, "5": 0.0}"#,
    );
    fs::write(dir.join("FTDALS1_C9orf72/pack.json"), zero).unwrap();
    let page = html::render(
        &call,
        &model::load_packs(&dir, &call.loci).unwrap(),
        &args(&dir, 16),
        &stamp(),
    );
    fs::remove_dir_all(&dir).unwrap();
    assert!(!page.contains("NaN"));
    assert_eq!(
        page.matches("No population size distribution in this pack.")
            .count(),
        2
    );
}

#[test]
fn context_dots_are_thinned_to_four_times_the_pileup_cap() {
    assert_eq!(render_fixture(1).matches("<circle").count(), 4);
    assert_eq!(render_fixture(16).matches("<circle").count(), 6);
}

#[test]
fn empty_read_evidence_is_no_reads_and_absent_is_the_opt_in_note() {
    let al = r#""alleles": [{"repcn": 30, "ci_lo": 30, "ci_hi": 30}]"#;
    let page = render_locus(&format!(r#"{al}, "read_evidence": []"#), 16);
    assert!(page.contains("No reads to plot.") && !page.contains("class=\"pile\""));
    assert!(render_locus(al, 16).contains("run call with --read-evidence for read plots"));
}

#[test]
fn reads_dots_bars_and_alleles_carry_native_tooltips() {
    let page = render_fixture(16);
    assert!(
        page.contains("<title>spanning · allele 1 · 5 units · + strand · GGCCCC 5u</title>"),
        "{page}"
    );
    assert!(
        page.contains("<title>in_repeat · allele 2 · 133 units · + strand · GGCCCC 133u</title>")
    );
    assert!(page.contains("<title>gnomAD v3.1: 5 units, 25.0%</title>"));
    assert!(page.contains("<title>allele 2 ≥220 (CI 202–601), pathogenic</title>"));
    let page = render_locus(
        r#""alleles": [{"repcn": 30, "ci_lo": 30, "ci_hi": 30}], "str_band": ["<x>"],
        "read_evidence": [{"kind": "spanning", "allele": 0, "units": 30, "flank_l": 9, "flank_r": 9, "strand": "+<",
        "segs": [[0, 60], [-1, 9], [0, 21]]}]"#,
        16,
    );
    assert!(
        page.contains("<title>allele 1 30 (CI 30–30), &lt;x&gt;</title>"),
        "{page}"
    );
    assert!(
        page.contains("· +&lt; strand · CAG 20u, interruption 3u, CAG 7u</title>"),
        "{page}"
    );
}

#[test]
fn dots_and_rows_share_a_read_id_and_every_read_stays_in_the_markup() {
    let page = render_fixture(1);
    assert!(page.contains("<circle data-r=\"3\""), "{page}");
    assert!(page.contains("<g class=\"rd\" data-r=\"3\""));
    assert_eq!(
        page.matches("<g class=\"rd").count(),
        6,
        "every read: both alleles and the unassigned one"
    );
    assert_eq!(
        page.matches("<g class=\"rd x\"").count(),
        3,
        "beyond the cap: hidden, not dropped"
    );
    assert!(page.contains(">Show all 3 reads</button>"));
    assert_eq!(
        page.matches("class=\"arw\"").count(),
        6,
        "a strand arrowhead per read"
    );
    assert!(
        page.contains("aria-label=\"Zoom in\"") && page.contains("aria-label=\"Fit to width\"")
    );
}

#[test]
fn the_calls_table_is_sortable_and_filterable_with_script_on() {
    let page = render_fixture(16);
    assert!(
        page.contains("<tr class=\"call\" data-f=\"1\""),
        "affected or flagged rows are marked"
    );
    assert_eq!(page.matches("<tr class=\"call\" data-f").count(), 1);
    assert!(page.contains("<input type=\"checkbox\" id=\"flagged\"> hide normal</label>"));
    assert!(
        page.contains("data-v=\"220\""),
        "numeric sort key: the longest allele"
    );
}

#[test]
fn the_script_is_small_offline_and_inline() {
    let js = html::SCRIPT;
    for bad in ["http", "fetch", "eval", "XMLHttpRequest", "import("] {
        assert!(!js.contains(bad), "{bad}");
    }
    assert!(js.len() < 6 * 1024, "{} bytes", js.len());
    assert!(render_fixture(16).contains(js));
}

#[test]
fn pool_evidence_is_counted_in_the_metrics_chart_and_table() {
    let locus = |flags: &str| {
        format!(
            r#""alleles": [{{"repcn": 60, "ci_lo": 60, "ci_hi": null}}], "str_flags": [{flags}],
            "read_counts": {{"enclosing": 0, "paired_irr": 2}},
            "pool_evidence": {{"pairs": 7, "motif": "CAG<", "min_units": 25}},
            "read_evidence": [{{"kind": "irr", "allele": null, "units": 50, "flank_l": 0, "flank_r": 0, "strand": "+", "segs": [[0, 150]]}}]"#
        )
    };
    let text = "7 pooled in-repeat pairs (motif CAG&lt;), each ≥25 units";
    let page = render_locus(&locus(r#""POOL_ONLY""#), 16);
    assert!(page.contains(&format!(" · POOL_ONLY: {text}")), "{page}");
    assert!(
        page.contains(&format!("<title>POOL_ONLY: {text}</title>")),
        "hatched band in the in-repeat lane"
    );
    assert!(page.contains("fill=\"url(#hatch)\""));
    assert!(page.contains("pooled in-repeat pairs (count only, no per-read sizes)</span>"));
    assert!(page.contains(">0 / 2 +7 pooled</td>"));
    let page = render_locus(&locus(""), 16);
    assert!(page.contains(&format!(" · {text}")) && !page.contains("POOL_ONLY:"));
    assert!(
        !page.contains("pooled</title>") && !page.contains(" pool\""),
        "no per-read pooled rows"
    );
    let plain = render_fixture(16);
    assert!(!plain.contains("url(#hatch)") && !plain.contains(" pooled in-repeat"));
}

#[test]
fn each_plot_is_one_tab_stop_with_a_live_caption() {
    let page = render_fixture(16);
    // C9orf72: a context chart and three pileups; DMPK: a context chart, no evidence.
    assert_eq!(
        page.matches("tabindex=\"0\"").count(),
        5,
        "one per plot, none per read"
    );
    assert_eq!(
        page.matches("<p class=\"cap\" aria-live=\"polite\"></p>")
            .count(),
        5
    );
    assert!(page.contains("Arrow keys pick a read."));
}

#[test]
fn hide_unaffected_keeps_every_locus_not_plainly_unaffected() {
    let mut call: model::CallJson = serde_json::from_str(CALL).unwrap();
    let dir = tmp_dir("filter");
    let mut marked = |zyg: Option<&str>| {
        call.loci[1].str_zyg = zyg.map(str::to_owned);
        let page = html::render(&call, &BTreeMap::new(), &args(&dir, 16), &stamp());
        page.matches("<tr class=\"call\" data-f").count()
    };
    assert_eq!(marked(Some("unaffected")), 1, "only C9orf72");
    for zyg in [Some("carrier"), Some("at_risk"), Some("inconclusive"), None] {
        assert_eq!(marked(zyg), 2, "{zyg:?}");
    }
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn unassigned_reads_get_their_own_pileup_after_the_alleles() {
    let page = render_fixture(16);
    let a2 = page.find("Allele 2: ≥220 units").unwrap();
    let un = page.find("Unassigned reads</span>").unwrap();
    assert!(a2 < un, "after the allele pileups");
    assert!(page.contains("Unassigned reads</span><span style=\"color:#4E5563\">1 reads"));
    // An allele with no reads keeps its own "0 reads" panel; null reads never land there.
    let page = render_locus(
        r#""alleles": [{"repcn": 5, "ci_lo": 5, "ci_hi": 5}, {"repcn": 40, "ci_lo": 40, "ci_hi": null}],
        "read_evidence": [
         {"kind": "spanning", "allele": 0, "units": 5, "flank_l": 9, "flank_r": 9, "strand": "+", "segs": [[0, 15]]},
         {"kind": "irr", "allele": null, "units": 50, "flank_l": 0, "flank_r": 0, "strand": "-", "segs": [[0, 150]]},
         {"kind": "in_repeat", "allele": null, "units": 30, "flank_l": 9, "flank_r": 0, "strand": "+", "segs": [[0, 90]]}]"#,
        16,
    );
    assert!(
        page.contains(
            "Allele 2: ≥40 units</span><span style=\"color:#4E5563\">CI ≥40 · — · 0 reads"
        ),
        "{page}"
    );
    assert!(page.contains("Unassigned reads</span><span style=\"color:#4E5563\">2 reads"));
    let un = page.find("Unassigned reads").unwrap();
    assert!(
        page[un..].find("data-r=\"2\"") < page[un..].find("data-r=\"1\""),
        "in_repeat before irr"
    );
    assert!(!render_locus(r#""alleles": [{"repcn": 5, "ci_lo": 5, "ci_hi": 5}], "read_evidence": [
        {"kind": "spanning", "allele": 0, "units": 5, "flank_l": 9, "flank_r": 9, "strand": "+", "segs": [[0, 15]]}]"#, 16)
        .contains("Unassigned"));
}

pub(super) const PROV: &str = r#""provenance": {
  "tralala_version": "0.3.0", "git_commit": "abc1234",
  "command_line": "tralala call -r <x>.bam --json c.json",
  "run_start": "2026-11-20T16:05:12Z", "run_end": "2026-11-20T16:06:01Z",
  "sample": "S1", "read_group_sm": "S1",
  "inputs": [
    {"role": "reads", "path": "<x>.bam", "size_bytes": 1234567, "mtime": "2026-11-19T08:00:00Z",
     "header_sha256": "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef"},
    {"role": "pack", "id": "FTDALS1_C9orf72", "path": "packs/C9/pack.json", "size_bytes": 10,
     "sha256": "aaaaaaaaaaaabbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb"}
  ],
  "packs_sha256": "cccccccccccc0000000000000000000000000000000000000000000000000000"
},"#;

pub(super) fn render_with(call_json: &str) -> String {
    let call: model::CallJson = serde_json::from_str(call_json).unwrap();
    let dir = tmp_dir("prov");
    let page = html::render(&call, &BTreeMap::new(), &args(&dir, 16), &stamp());
    fs::remove_dir_all(&dir).unwrap();
    page
}

#[test]
fn provenance_section_lists_run_inputs_and_short_hashes_with_full_ones_folded() {
    let page = render_with(&CALL.replacen("{\n", &format!("{{\n{PROV}"), 1));
    let at = page.find("id=\"prov-h\"").expect("a Provenance section");
    assert!(
        page[..at].contains("2026-11-20T16:05:12Z (UTC)"),
        "header shows the run time"
    );
    let sec = &page[at..];
    assert!(sec.contains("2026-11-20T16:05:12Z → 2026-11-20T16:06:01Z"));
    assert!(sec.contains("tralala call -r &lt;x&gt;.bam --json c.json"));
    assert!(!sec.contains("<x>"), "escaped");
    assert!(sec.contains("abc1234") && sec.contains("1,234,567 bytes"));
    assert!(sec.contains("<summary class=\"mono\">0123456789ab…</summary>"));
    assert!(sec.contains(
        "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef</span></details>"
    ));
    assert!(sec.contains("<summary>1 pack file</summary>") && sec.contains("FTDALS1_C9orf72"));
    assert!(sec.contains("cccccccccccc…") && sec.contains("aaaaaaaaaaaa…"));
    assert!(sec.contains("2026-11-20T17:00:00Z") && sec.contains("ffffffffffff…"));
}

#[test]
fn a_call_json_without_provenance_still_renders_and_says_so() {
    let page = render_with(CALL);
    let at = page.find("id=\"prov-h\"").expect("a Provenance section");
    assert!(page[at..].contains("provenance not recorded"));
    assert!(
        page[at..].contains("2026-11-20T17:00:00Z"),
        "the report's own stamp"
    );
    assert!(!page[..at].contains(" · run "));
}

#[test]
fn print_media_restores_hidden_table_rows() {
    let page = render_fixture(16);
    let print_at = page.find("@media print{").expect("@media print block");
    let print_block = &page[print_at..];
    let print_end = print_block
        .find("}}</style>")
        .or_else(|| print_block.find("}\n</style>"))
        .unwrap_or(print_block.len());
    assert!(
        print_block[..print_end].contains("tr[hidden]{display:table-row!important}"),
        "printed reports must force hidden rows visible: {}",
        &print_block[..print_end]
    );
}

#[test]
fn low_gq_affected_and_vntrmut_review_unaffected_never_bucket_as_normal() {
    let low_gq_affected = render_locus(
        r#""filter": "LowGQ", "alleles": [{"repcn": 17, "ci_lo": 17, "ci_hi": 17},
           {"repcn": 45, "ci_lo": 43, "ci_hi": 47}], "str_band": ["normal", "pathogenic"]"#,
        16,
    );
    assert!(!low_gq_affected.contains("id=\"normal-h\""));
    assert!(!low_gq_affected.contains("id=\"notes-h\""));
    assert!(low_gq_affected.contains("<tr class=\"call\" data-f=\"1\""));
    let f = clarity_tests::section(&low_gq_affected, "findings-h");
    assert!(f.contains("Pathogenic range (heterozygous)"), "{f}");

    let vntr_review_flag = clarity_tests::render_one(
        r#""pack_gene": "MUC1", "motifs": ["CAG"], "filter": "PASS",
           "alleles": [{"repcn": 10, "ci_lo": 10, "ci_hi": 10}],
           "str_band": ["normal"], "str_zyg": "unaffected", "str_flags": ["VNTRMUT_REVIEW"]"#,
        16,
    );
    assert!(!vntr_review_flag.contains("id=\"normal-h\""));
    assert!(!vntr_review_flag.contains("id=\"notes-h\""));
    assert!(vntr_review_flag.contains("<tr class=\"call\" data-f=\"1\""));
    let f = clarity_tests::section(&vntr_review_flag, "findings-h");
    assert!(
        f.contains("Review / filtered") && !f.contains(">Normal<"),
        "{f}"
    );
}
