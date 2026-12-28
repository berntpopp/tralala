//! Regression tests for pack clinical segment merging (#3c) and weight/interval validation (#11b).

use std::error::Error;
use std::fs;
use std::path::PathBuf;

use tralala_core::catalog::{CompiledSegment, load_pack_json};

type TestResult = Result<(), Box<dyn Error>>;

fn packs_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../packs")
}

/// Regression (#3c): partial-override `allele_classes` must merge base segments before computing
/// `ClassClinical::min_units` and `motif_ranges` (e.g. `RCPS_EIF4A3` 14 vs 11).
#[test]
fn partial_override_allele_class_merges_base_segments_for_clinical_spec() -> TestResult {
    let json = fs::read_to_string(packs_dir().join("RCPS_EIF4A3/pack.json"))?;
    let spec = load_pack_json(&json, "hg38")?;
    let clinical = spec.clinical.ok_or("RCPS_EIF4A3 missing clinical spec")?;
    assert_ne!(clinical.classes.len(), 0);
    for cls in &clinical.classes {
        let br = spec
            .branches
            .iter()
            .find(|b| b.id == cls.id || b.merged_ids.iter().any(|m| m == &cls.id))
            .ok_or("missing branch")?;
        let want_min: u32 = br
            .segments
            .iter()
            .zip(&br.counted_mask)
            .filter_map(|(s, &c)| match s {
                CompiledSegment::Repeat { length_prior, .. } if c => Some(length_prior.bounds().0),
                _ => None,
            })
            .sum();
        assert_eq!(cls.min_units, Some(want_min), "class {}", cls.id);
        assert_ne!(cls.motif_ranges.len(), 0, "class {}", cls.id);
    }
    Ok(())
}

/// Regression (#11b): negative transition/choice weights and inverted patch/paralog coordinates
/// must be rejected at pack load time.
#[test]
fn pack_rejects_negative_weights_and_inverted_patch_or_paralog() -> TestResult {
    let base = fs::read_to_string(packs_dir().join("SCA1_ATXN1/pack.json"))?;
    let mut v: serde_json::Value = serde_json::from_str(&base)?;
    let mut bad_trans = v.clone();
    bad_trans["segments"][0]["chain"]["transitions"]["CAG"]["CAG"] = serde_json::json!(-0.5);
    assert!(load_pack_json(&bad_trans.to_string(), "hg38").is_err());

    let mut bad_choice = v.clone();
    bad_choice["segments"]
        .as_array_mut()
        .ok_or("segments")?
        .push(serde_json::json!({
            "id": "opt",
            "kind": "choice",
            "options": [
                {"sequence": "A", "weight": -1.0},
                {"sequence": "C", "weight": 2.0}
            ]
        }));
    assert!(load_pack_json(&bad_choice.to_string(), "hg38").is_err());

    let mut bad_patch = v.clone();
    bad_patch["builds"]["hg38"]["patches"] = serde_json::json!([
        {"start0": 200, "end": 100, "sequence": "ACGT", "reason": "bad"}
    ]);
    assert!(load_pack_json(&bad_patch.to_string(), "hg38").is_err());

    v["paralogs"] = serde_json::json!([
        {"build": "hg38", "chrom": "chr1", "start0": 500, "end": 400, "note": "bad"}
    ]);
    assert!(load_pack_json(&v.to_string(), "hg38").is_err());
    Ok(())
}
