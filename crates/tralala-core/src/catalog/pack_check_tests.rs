use std::error::Error;
use std::path::{Path, PathBuf};

use serde_json::{Value, json};

use super::*;
use crate::catalog::load_pack_json;

fn packs() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../packs")
}

fn htt() -> Result<Value, Box<dyn Error>> {
    let text = std::fs::read_to_string(packs().join("HD_HTT/pack.json"))?;
    Ok(serde_json::from_str(&text)?)
}

#[test]
fn every_shipped_pack_passes_on_every_build_it_declares() -> Result<(), Box<dyn Error>> {
    let mut n = 0;
    for entry in std::fs::read_dir(packs())? {
        let file = entry?.path().join("pack.json");
        if !file.is_file() {
            continue;
        }
        let text = std::fs::read_to_string(&file)?;
        let pack: Value = serde_json::from_str(&text)?;
        for build in pack["builds"].as_object().ok_or("builds")?.keys() {
            load_pack_json(&text, build).map_err(|e| format!("{}: {e}", file.display()))?;
        }
        n += 1;
    }
    assert_eq!(n, 78);
    Ok(())
}

/// Sets each JSON pointer of the `HTT` pack to its value: the load fails, naming the pack and
/// the field. Every one of these loaded before, and called the locus by the wrong rule.
fn refused(cases: &[(&str, Value, &str)]) -> Result<(), Box<dyn Error>> {
    for (at, value, want) in cases {
        let mut pack = htt()?;
        let (parent, key) = at.rsplit_once('/').ok_or("path")?;
        pack.pointer_mut(parent).ok_or("parent")?[key] = value.clone();
        let err = load_pack_json(&pack.to_string(), "hg38");
        let msg = err.map_or_else(|e| e.to_string(), |_| "loaded".to_owned());
        assert!(
            msg.contains("pack 'HD_HTT'") && msg.contains(want),
            "{at}: {msg}"
        );
    }
    Ok(())
}

#[test]
fn a_word_outside_the_vocabulary_is_refused() -> Result<(), Box<dyn Error>> {
    let label = "/ranges/bands/3/label";
    let chrom = "chrom_class 'X' contradicts builds.";
    refused(&[
        (
            label,
            json!("Pathogenic"),
            "ranges.bands[3].label 'Pathogenic' is not one of normal,",
        ),
        (
            label,
            json!("full_penetrance"),
            "ranges.bands[3].label 'full_penetrance'",
        ),
        (
            "/ranges/zygosity_rule",
            json!("Biallelic"),
            "ranges.zygosity_rule 'Biallelic' is not",
        ),
        (
            "/ranges/risk_zygosity_rule",
            json!("any"),
            "ranges.risk_zygosity_rule 'any'",
        ),
        ("/chrom_class", json!("X"), chrom),
    ])
}

#[test]
fn bands_and_segment_names_that_do_not_add_up_are_refused() -> Result<(), Box<dyn Error>> {
    let inverted = "ranges.bands[3] ('pathogenic') has min 40 above max 10";
    let counted = "ranges.counted_segments 'CAG_typo' names no segment";
    let rule = json!([{"id": "r", "segment": "no", "class": "pathogenic"}]);
    refused(&[
        // Overlapping, inverted, and open-ended before the last.
        ("/ranges/bands/0/max", json!(60), "ranges.bands[1]"),
        ("/ranges/bands/3/max", json!(10), inverted),
        ("/ranges/bands/1/max", Value::Null, "ranges.bands[2]"),
        ("/ranges/counted_segments", json!(["CAG_typo"]), counted),
        ("/variant_rules", rule, "variant_rules segment 'no'"),
    ])
}

#[test]
fn a_misspelt_key_is_refused() -> Result<(), Box<dyn Error>> {
    refused(&[
        ("/range", json!({}), "unknown field `range`"),
        (
            "/ranges/zygosity_rul",
            json!("biallelic"),
            "unknown field `zygosity_rul`",
        ),
        ("/ranges/bands/0/mx", json!(3), "unknown field `mx`"),
        ("/segments/0/uint_bp", json!(3), "unknown field `uint_bp`"),
    ])
}

#[test]
fn class_labels_bands_and_ids_are_checked_too() -> Result<(), Box<dyn Error>> {
    let class = |extra: Value| {
        let mut c = json!({"id": "c1", "weight": 0.1, "segments": []});
        for (k, v) in extra.as_object().into_iter().flatten() {
            c[k] = v.clone();
        }
        c
    };
    let mosaic = json!([{"label": "normal", "min": 3, "max": 2}]);
    for (classes, want) in [
        (
            json!([class(json!({"label": "Pathogenic"}))]),
            "allele_classes 'c1' label 'Pathogenic'",
        ),
        (
            json!([class(json!({"bands": mosaic}))]),
            "allele_classes 'c1' bands[0]",
        ),
        (
            json!([class(json!({})), class(json!({}))]),
            "allele_classes id 'c1' is used twice",
        ),
        (
            json!([class(json!({"id": "default"}))]),
            "allele_classes id 'default'",
        ),
    ] {
        let mut pack = htt()?;
        pack["allele_classes"] = classes;
        let err = load_pack_json(&pack.to_string(), "hg38");
        let msg = err.map_or_else(|e| e.to_string(), |_| "loaded".to_owned());
        assert!(msg.contains(want), "{want}: {msg}");
    }
    Ok(())
}

/// What the schema allows stays allowed: metadata, a band's phenotype, gaps between bands.
#[test]
fn schema_metadata_and_band_gaps_load() -> Result<(), Box<dyn Error>> {
    let mut pack = htt()?;
    pack["modules"] = json!({"m": {"module": "orf-motif-score/0", "params": {}}});
    pack["identity"]["curator_note"] = json!("free text");
    pack["ranges"]["note"] = json!("free text");
    pack["ranges"]["bands"][0]["phenotype"] = json!("none");
    pack["ranges"]["bands"][3]["min"] = json!(45);
    load_pack_json(&pack.to_string(), "hg38")?;
    Ok(())
}

#[test]
fn a_missing_build_is_its_own_error() -> Result<(), Box<dyn Error>> {
    let err = load_pack_json(&htt()?.to_string(), "hg17");
    let want = CoreError::MissingBuild {
        pack: "HD_HTT".to_owned(),
        build: "hg17".to_owned(),
    };
    assert_eq!(err.err(), Some(want));
    Ok(())
}
