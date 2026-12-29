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

/// Dummy JSON value matching a JSON Schema property node (for schema-key coverage checks).
fn dummy_for_schema(root: &Value, node: &Value) -> Value {
    if let Some(c) = node.get("const") {
        return c.clone();
    }
    if let Some(first) = node
        .get("enum")
        .and_then(Value::as_array)
        .and_then(|a| a.first())
    {
        return first.clone();
    }
    if let Some(target) = node
        .get("$ref")
        .and_then(Value::as_str)
        .and_then(|r| r.strip_prefix('#'))
        && let Some(resolved) = root.pointer(target)
    {
        return dummy_for_schema(root, resolved);
    }
    let ty = match node.get("type") {
        Some(Value::String(s)) => Some(s.as_str()),
        Some(Value::Array(a)) => a.iter().find_map(Value::as_str),
        _ => None,
    };
    match ty {
        Some("string") => json!("A"),
        Some("integer") => json!(1),
        Some("number") => json!(0.5),
        Some("boolean") => json!(true),
        Some("array") => json!([]),
        Some("object") => json!({}),
        _ => Value::Null,
    }
}

/// Injects every property from `schema.pointer(ptr)` into `base` and deserializes as `T`.
/// Any new schema key missing from `pack_raw.rs` fails `#[serde(deny_unknown_fields)]`.
fn check_schema_keys<T: serde::de::DeserializeOwned>(
    schema: &Value,
    ptr: &str,
    mut base: Value,
) -> Result<(), Box<dyn Error>> {
    let props = schema
        .pointer(ptr)
        .and_then(Value::as_object)
        .ok_or_else(|| format!("schema pointer '{ptr}' has no properties object"))?;
    let obj = base.as_object_mut().ok_or("base must be a JSON object")?;
    for (k, prop_schema) in props {
        obj.entry(k.clone())
            .or_insert_with(|| dummy_for_schema(schema, prop_schema));
    }
    serde_json::from_value::<T>(base).map_err(|e| format!("{ptr}: {e}"))?;
    Ok(())
}

fn check_segment_schema_keys(schema: &Value) -> Result<(), Box<dyn Error>> {
    use crate::catalog::pack_raw::{RawChain, RawChoiceOption, RawRefInterval, RawSegment};
    let cases = [
        (
            "/$defs/segment/oneOf/0/properties",
            json!({"id":"s","kind":"fixed","sequence":"A"}),
        ),
        (
            "/$defs/segment/oneOf/1/properties",
            json!({"id":"s","kind":"choice","options":[]}),
        ),
        (
            "/$defs/segment/oneOf/2/properties",
            json!({"id":"s","kind":"repeat","chain":{"start":{},"transitions":{}},"length":{"kind":"fixed","value":1}}),
        ),
        (
            "/$defs/segment/oneOf/3/properties",
            json!({"id":"s","kind":"array","units":[]}),
        ),
        (
            "/$defs/segment/oneOf/4/properties",
            json!({"id":"s","kind":"reference","builds":{}}),
        ),
    ];
    for (ptr, base) in cases {
        check_schema_keys::<RawSegment>(schema, ptr, base)?;
    }
    check_schema_keys::<RawChoiceOption>(
        schema,
        "/$defs/segment/oneOf/1/properties/options/items/properties",
        json!({"sequence":"A","weight":1.0}),
    )?;
    check_schema_keys::<RawChain>(
        schema,
        "/$defs/segment/oneOf/2/properties/chain/properties",
        json!({"start":{},"transitions":{}}),
    )?;
    check_schema_keys::<RawRefInterval>(
        schema,
        "/$defs/segment/oneOf/4/properties/builds/additionalProperties/properties",
        json!({"start0":0,"end":1}),
    )
}

fn check_length_and_variant_schema_keys(schema: &Value) -> Result<(), Box<dyn Error>> {
    use crate::catalog::pack_raw::{RawEdit, RawLength, RawVariant, RawVariantRule};
    for (ptr, base) in [
        (
            "/$defs/length/oneOf/0/properties",
            json!({"kind":"fixed","value":1}),
        ),
        (
            "/$defs/length/oneOf/1/properties",
            json!({"kind":"uniform","min":1,"max":2}),
        ),
        (
            "/$defs/length/oneOf/2/properties",
            json!({"kind":"truncated_normal","mean":1.0,"sd":1.0,"min":1,"max":2}),
        ),
        (
            "/$defs/length/oneOf/3/properties",
            json!({"kind":"empirical","pmf":{"1":1.0}}),
        ),
    ] {
        check_schema_keys::<RawLength>(schema, ptr, base)?;
    }
    check_schema_keys::<RawVariant>(
        schema,
        "/properties/variants/additionalProperties/properties",
        json!({"segment":"s","allowed_units":["A"],"edits":[],"kind":"real","strict":true}),
    )?;
    check_schema_keys::<RawEdit>(
        schema,
        "/properties/variants/additionalProperties/properties/edits/items/properties",
        json!({"start":1,"del_len":0,"ins":""}),
    )?;
    check_schema_keys::<RawVariantRule>(
        schema,
        "/properties/variant_rules/items/properties",
        json!({"id":"r","segment":"s","class":"pathogenic"}),
    )
}

/// Cross-repo contract (M3): every property and `oneOf` variant in the vendored
/// `schemas/locus-pack.schema.json` is handled by `pack_raw.rs`.
#[test]
fn vendored_schema_keys_are_all_handled_by_raw_pack() -> Result<(), Box<dyn Error>> {
    use crate::catalog::pack_raw::{
        RawAlleleClass, RawBand, RawBuild, RawDuplicate, RawPack, RawParalog, RawPatch, RawRanges,
    };
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../schemas/locus-pack.schema.json");
    let schema: Value = serde_json::from_str(&std::fs::read_to_string(path)?)?;
    assert_eq!(
        schema
            .pointer("/$defs/segment/oneOf")
            .and_then(Value::as_array)
            .map(Vec::len),
        Some(5)
    );
    assert_eq!(
        schema
            .pointer("/$defs/length/oneOf")
            .and_then(Value::as_array)
            .map(Vec::len),
        Some(4)
    );
    check_schema_keys::<RawPack>(&schema, "/properties", htt()?)?;
    check_schema_keys::<RawBuild>(
        &schema,
        "/$defs/build/properties",
        json!({"chrom":"chr1","start0":0,"end":10}),
    )?;
    check_schema_keys::<RawPatch>(
        &schema,
        "/$defs/build/properties/patches/items/properties",
        json!({"start0":0,"end":1,"sequence":"A"}),
    )?;
    check_schema_keys::<RawParalog>(
        &schema,
        "/properties/paralogs/items/properties",
        json!({"build":"hg38","chrom":"chr1","start0":0,"end":1}),
    )?;
    check_schema_keys::<RawRanges>(&schema, "/properties/ranges/properties", json!({}))?;
    check_schema_keys::<RawBand>(
        &schema,
        "/$defs/bands/items/properties",
        json!({"label":"normal","min":0,"max":10}),
    )?;
    check_schema_keys::<RawAlleleClass>(
        &schema,
        "/properties/allele_classes/items/properties",
        json!({"id":"c","weight":0.1,"segments":[],"duplicate":{"segment":"s","start":1,"end":1,"copies":1}}),
    )?;
    check_schema_keys::<RawDuplicate>(
        &schema,
        "/properties/allele_classes/items/properties/duplicate/properties",
        json!({"segment":"s","start":1,"end":1,"copies":1}),
    )?;
    check_segment_schema_keys(&schema)?;
    check_length_and_variant_schema_keys(&schema)
}
