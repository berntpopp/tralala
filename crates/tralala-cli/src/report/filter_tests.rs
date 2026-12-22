//! What the page says about the `VCF` `FILTER`, unknown schemas, plain catalogues, packs that are
//! not the run's, and redaction.

use std::collections::BTreeMap;

use tralala_core::flags::{STR_FLAGS, TR_FILTERS};

use super::clarity_tests::section;
use super::tests::{CALL, PACK, PROV, args, render_with, stamp, tmp_dir};
use super::*;

/// [`CALL`] with `filter` on every locus.
fn with_filter(filter: &str) -> String {
    CALL.replace("\"gq\":", &format!("\"filter\": \"{filter}\", \"gq\":"))
}

/// The page of `json` rendered with the packs `packs`.
fn render_packs(json: &str, packs: &BTreeMap<String, model::Pack>) -> String {
    let call = input::parse_call(json).unwrap();
    html::render(&call, packs, &args(std::path::Path::new("x"), 16), &stamp())
}

#[test]
fn a_normal_locus_that_fails_a_filter_is_a_note_not_a_normal_locus() {
    let pass = render_with(&with_filter("PASS"));
    assert!(section(&pass, "normal-h").contains("DMPK"));
    assert!(section(&pass, "normal-h").contains("no flags and FILTER PASS"));
    assert!(!pass.contains("Filters not recorded") && !pass.contains("(filtered)"));

    let low = render_with(&with_filter("LowGQ;WideCI"));
    assert!(
        !low.contains("id=\"normal-h\""),
        "nothing is plainly normal"
    );
    let notes = section(&low, "notes-h");
    assert!(notes.contains("DMPK") && notes.contains("Normal (filtered)"));
    assert!(notes.contains("quality is below the floor") && notes.contains("6 or more"));
    assert!(section(&low, "calls-h").contains("LowGQ, WideCI"));
    // A finding keeps what was found beside why the call is unsure.
    let found = section(&low, "findings-h");
    assert!(
        found.contains("allele 2 in the pathogenic range.") && found.contains("below the floor"),
        "{found}"
    );
}

#[test]
fn a_json_without_filters_says_so() {
    let page = render_with(CALL);
    assert!(page.contains("<p role=\"note\""), "{page}");
    assert!(page.contains("Filters not recorded"));
    assert!(section(&page, "normal-h").contains("(filters not recorded)"));
}

/// Every name the caller can write has a meaning and a follow-up on the page.
#[test]
fn every_flag_and_filter_of_the_caller_is_explained() {
    for name in STR_FLAGS.iter().chain(&TR_FILTERS) {
        let name = if name.ends_with('_') {
            format!("{name}PATHOGENIC")
        } else {
            (*name).to_owned()
        };
        let text = findings::flag_text(&name);
        let explained = text.is_some_and(|(what, next)| what.len() > 20 && !next.is_empty());
        assert!(explained, "{name}");
    }
}

#[test]
fn a_schema_is_checked_and_an_incomplete_document_is_an_error() {
    let with_schema = |s: &str| CALL.replacen('{', &format!("{{\"schema\": \"{s}\","), 1);
    let err = input::parse_call(&with_schema("tralala-call/9")).unwrap_err();
    assert!(
        err.contains("tralala-call/9") && err.contains("tralala-call/1"),
        "{err}"
    );
    // The fixture lacks fields that every document of the schema has.
    let err = input::parse_call(&with_schema("tralala-call/1")).unwrap_err();
    assert!(err.contains("missing field"), "{err}");
    input::parse_call(CALL).unwrap();
}

#[test]
fn a_plain_catalogue_is_neither_disease_associated_nor_a_list_of_findings() {
    let locus = |id: &str| {
        format!(
            r#"{{"locus_id": "{id}", "chrom": "chr1", "motifs": ["CAG"], "gq": 40, "filter": "PASS",
            "alleles": [{{"repcn": 5, "ci_lo": 5, "ci_hi": 5}}]}}"#
        )
    };
    let json = format!(
        r#"{{"sample": "S", "loci": [{}, {}]}}"#,
        locus("A"),
        locus("B")
    );
    let page = render_packs(&json, &BTreeMap::new());
    let found = section(&page, "findings-h");
    assert!(
        !found.contains("<li>") && !found.contains("normal range"),
        "{found}"
    );
    assert!(
        found.contains("2 catalogue loci without a locus pack"),
        "{found}"
    );
    let card = &page[page.find("id=\"analysis\"").unwrap()..page.find("findings-h").unwrap()];
    assert!(
        card.contains("2 repeat loci of the catalogue given, not classified"),
        "{card}"
    );
    assert!(!page.contains("disease-associated") && !page.contains("From the tralala locus packs"));
}

#[test]
fn run_settings_come_from_the_provenance_and_from_the_command_line_only_before_it_had_them() {
    use crate::provenance::Provenance;
    let old = |cmd: &str| {
        input::RunInfo::of(Some(&Provenance {
            command_line: cmd.to_owned(),
            ..Provenance::default()
        }))
    };
    for (cmd, build) in [
        ("tralala call --build=hg19 -r x", "hg19"),
        ("tralala call -bhg19 -r x", "hg19"),
        ("tralala call -r x --build t2t", "t2t"),
        ("tralala call -r x", "hg38"),
    ] {
        assert_eq!(old(cmd).build.as_deref(), Some(build), "{cmd}");
    }
    assert_eq!(old("tralala call --tech=ont").tech.as_deref(), Some("ont"));
    let new = input::RunInfo::of(Some(&Provenance {
        command_line: "tralala call -r '/data/x -b hg19/s.bam' --tech auto".to_owned(),
        build: Some("t2t".to_owned()),
        tech: Some("hifi".to_owned()),
        tech_source: Some("header".to_owned()),
        assay: Some("auto".to_owned()),
        ..Provenance::default()
    }));
    assert_eq!(new.build.as_deref(), Some("t2t"));
    assert_eq!((new.tech.as_deref(), new.assay), (Some("hifi"), None));
    // A catalogue-only run on an unknown reference claims no build.
    let none = input::RunInfo::of(Some(&Provenance {
        assay: Some("auto".to_owned()),
        ..Provenance::default()
    }));
    assert_eq!(none.build, None);
}

/// [`CALL`] made with a `C9orf72` pack of digest `sha`.
fn call_with_pack(sha: &str) -> String {
    let old = "aaaaaaaaaaaabbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb";
    let prov = PROV
        .replace(old, sha)
        .replace("packs/C9/pack.json", "/home/someone/p.json");
    CALL.replacen("{\n", &format!("{{\n{prov}"), 1)
}

#[test]
fn an_assay_left_to_the_caller_is_not_called_unrecorded() {
    let prov = PROV.replacen('{', "{\"assay\": \"auto\",", 1);
    let page = render_with(&CALL.replacen("{\n", &format!("{{\n{prov}"), 1));
    assert!(page.contains(">Detected per locus<"), "{page}");
    assert!(render_with(CALL).contains("not recorded (detected per locus)"));
}

#[test]
fn packs_other_than_the_runs_are_noted() {
    let dir = tmp_dir("drift");
    let same = crate::provenance::sha256_hex(PACK.as_bytes());
    let notes = |sha: &str, packs: &std::path::Path| {
        let call = input::parse_call(&call_with_pack(sha)).unwrap();
        let packs = model::load_packs(packs, &call.loci).unwrap();
        input::notes(&call, &packs).join("\n")
    };
    assert!(!notes(&same, &dir).contains("FTDALS1_C9orf72"));
    let changed = notes(&"0".repeat(64), &dir);
    assert!(changed.contains("differ") && changed.contains("FTDALS1_C9orf72"));
    let empty = dir.join("none");
    fs::create_dir_all(&empty).unwrap();
    assert!(notes(&same, &empty).contains("not given to the report"));
    let loci = input::parse_call(CALL).unwrap().loci;
    let err = model::load_packs(&dir.join("typo"), &loci).unwrap_err();
    assert!(err.contains("does not exist"), "{err}");
    // One pack file, as `call -p` takes it.
    let file = dir.join("one.json");
    fs::write(&file, PACK.replacen('{', "{\"id\": \"DM1_DMPK\",", 1)).unwrap();
    let packs = model::load_packs(&file, &loci).unwrap();
    assert_eq!(packs.keys().collect::<Vec<_>>(), ["DM1_DMPK"]);
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn redaction_leaves_no_path_command_or_read_group_name() {
    let mut call = input::parse_call(&call_with_pack("ab")).unwrap();
    let p = call.provenance.as_mut().unwrap();
    p.read_group_sm = Some("REAL_NAME".to_owned());
    p.command_line = "tralala call -r /home/someone/REAL_NAME.bam".to_owned();
    input::redact(p);
    let page = html::render(
        &call,
        &BTreeMap::new(),
        &args(std::path::Path::new("x"), 16),
        &stamp(),
    );
    for private in ["REAL_NAME", "/home/", "someone"] {
        assert!(!page.contains(private), "{private}");
    }
    assert!(page.contains("p.json") && page.contains("(redacted)"));
}

/// Pack and reference index names stay, unless they repeat a name of the reads; a run record that
/// does not say where the sample name came from keeps none.
#[test]
fn redaction_also_covers_shared_file_names_and_older_run_records() {
    let json = call_with_pack("ab")
        .replace("<x>.bam", "/data/Mueller.sorted.bam")
        .replace("/home/someone/p.json", "/data/Mueller_pack.json");
    let mut call = input::parse_call(&json).unwrap();
    assert!(input::redact_call(&mut call), "no sample_source");
    assert_eq!(call.sample, "(redacted)");
    let p = call.provenance.unwrap();
    assert_eq!(p.sample, "(redacted)");
    assert!(p.inputs.iter().all(|f| f.path == "(redacted)"));
}

/// Names are compared in any letter case, and with the tags of every pooled input.
#[test]
fn redaction_finds_names_in_any_letter_case() {
    let json = call_with_pack("ab").replace("/home/someone/p.json", "/data/HTT_mueller.json");
    let mut call = input::parse_call(&json).unwrap();
    let p = call.provenance.as_mut().unwrap();
    p.sample_source = Some("user".to_owned());
    p.read_group_samples = ["OTHER", "Mueller"].map(str::to_owned).to_vec();
    for (sample, redacted) in [("CASE_17", false), ("other", true), ("MUELLER", true)] {
        let mut call = input::parse_call(
            &serde_json::json!({
                "sample": sample, "loci": [], "provenance": call.provenance,
            })
            .to_string(),
        )
        .unwrap();
        assert_eq!(input::redact_call(&mut call), redacted, "{sample}");
        let p = call.provenance.unwrap();
        assert_eq!(p.read_group_samples, [""; 0]);
        assert!(p.inputs.iter().all(|f| f.path == "(redacted)"), "{sample}");
    }
}

/// A page of `n` loci like the fixture's first, the first `called` of them assessed.
fn page_of(called: usize, n: usize) -> String {
    let loci: Vec<String> = (0..n)
        .map(|i| {
            let state = if i < called {
                r#""str_zyg": "unaffected", "str_band": ["normal"], "filter": "PASS",
                "alleles": [{"repcn": 5, "ci_lo": 5, "ci_hi": 5}]"#
            } else {
                r#""no_reads": true, "filter": "NoReads", "alleles": []"#
            };
            format!(r#"{{"locus_id": "L{i}", "pack_gene": "G{i}", "motifs": ["CAG"], {state}}}"#)
        })
        .collect();
    let json = format!(r#"{{"sample": "S", "loci": [{}]}}"#, loci.join(","));
    render_packs(&json, &BTreeMap::new())
}

#[test]
fn loci_that_could_not_be_assessed_are_never_part_of_a_normal_result() {
    let none = page_of(0, 3);
    let none = section(&none, "findings-h");
    assert!(
        none.contains("No locus could be assessed") && !none.contains("normal range"),
        "{none}"
    );
    let some = page_of(1, 3);
    let some = section(&some, "findings-h");
    assert!(
        some.contains("all 1 assessed loci are in the normal range.")
            && some.contains("2 of 3 loci could not be assessed."),
        "{some}"
    );
    let all = page_of(3, 3);
    assert!(!section(&all, "findings-h").contains("could not"));
}
