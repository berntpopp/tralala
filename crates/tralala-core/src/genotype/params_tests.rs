//! Unit tests for `ShortModelParams` defaults, JSON overrides and validation.

use super::ShortModelParams;

#[test]
fn defaults_round_trip_through_json() -> Result<(), String> {
    let def = ShortModelParams::default();
    let json = serde_json::to_string(&def).map_err(|e| e.to_string())?;
    assert_eq!(ShortModelParams::from_json(&json)?, def);
    assert_eq!(ShortModelParams::from_json("{}")?, def);
    Ok(())
}

#[test]
fn partial_override_keeps_other_defaults() -> Result<(), String> {
    let p = ShortModelParams::from_json(r#"{"short_floor_eps": 0.2}"#)?;
    let expect = ShortModelParams {
        short_floor_eps: 0.2,
        ..ShortModelParams::default()
    };
    assert_eq!(p, expect);
    Ok(())
}

#[test]
fn unusable_values_are_rejected() {
    let bad = |j: &str| ShortModelParams::from_json(j).err().unwrap_or_default();
    assert!(bad(r#"{"short_floor_eps": 1.5}"#).contains("short_floor_eps"));
    assert!(
        bad(r#"{"stutter_min_slip": 0.5, "stutter_max_slip": 0.1}"#).contains("stutter_min_slip")
    );
    assert!(bad(r#"{"gq_size_tolerance_frac": 1.1}"#).contains("gq_size_tolerance_frac"));
    assert!(bad(r#"{"triploid_top_k": 0}"#).contains("triploid_top_k"));
    assert!(bad(r#"{"seed_anchor_bp": 0}"#).contains("seed_anchor_bp"));
    assert!(
        bad(r#"{"flank_reprobe_offsets_bp": [0, 64, 192]}"#).contains("flank_reprobe_offsets_bp")
    );
    assert!(
        bad(r#"{"flank_reprobe_offsets_bp": [128, 64, 192]}"#).contains("flank_reprobe_offsets_bp")
    );
    assert!(bad(r#"{"default_max_insert_bp": 6000}"#).contains("default_max_insert_bp"));
    assert!(bad(r#"{"shared_pool_max_iters": 0}"#).contains("shared_pool_max_iters"));
    assert!(
        bad(r#"{"single_read_allele_min_ratio": 0.5}"#).contains("single_read_allele_min_ratio")
    );
    assert!(bad(r#"{"single_read_allele_min_bp": 10}"#).contains("single_read_allele_min_bp"));
    assert!(bad(r#"{"long_min_allele_reads": 0}"#).contains("long_min_allele_reads"));
    assert!(ShortModelParams::default().validate().is_ok());
}

#[test]
fn quality_knobs_out_of_range_are_rejected() {
    let bad = |j: &str| ShortModelParams::from_json(j).err().unwrap_or_default();
    assert!(bad(r#"{"low_qual_mean_q": -1.0}"#).contains("low_qual_mean_q in"));
    assert!(bad(r#"{"long_low_qual_mean_q": 61.0}"#).contains("long_low_qual_mean_q"));
    assert!(bad(r#"{"weak_anchor_max_base_err": 0.005}"#).contains("weak_anchor_max_base_err"));
    assert!(bad(r#"{"edge_insert_key_bp": 0}"#).contains("edge_insert_key_bp"));
    assert!(bad(r#"{"edge_insert_min_reads": 1}"#).contains("edge_insert_min_reads"));
    assert!(bad(r#"{"markdup_copy_max_mismatch": 10}"#).contains("markdup_copy_max_mismatch"));
    assert!(bad(r#"{"markdup_copy_min_base_q": 94}"#).contains("markdup_copy_min_base_q"));
    let stutter = bad(r#"{"markdup_copy_max_stutter_units": 4}"#);
    assert!(stutter.contains("markdup_copy_max_stutter_units"));
    assert!(bad(r#"{"edge_chance_phase_switch_llr": -1.0}"#).contains("phase_switch"));
    assert!(bad(r#"{"far_flank_indel_llr": -1.0}"#).contains("far_flank_indel_llr"));
}

#[test]
fn long_reads_keep_their_own_low_quality_gate() {
    let p = ShortModelParams {
        low_qual_mean_q: 7.0,
        long_low_qual_mean_q: 21.0,
        ..ShortModelParams::default()
    };
    assert_eq!(p.for_read_tech(false), p);
    let long = p.for_read_tech(true);
    assert!((long.low_qual_mean_q - 21.0).abs() < 1e-12);
    assert_eq!(
        ShortModelParams {
            low_qual_mean_q: 7.0,
            ..long
        },
        p
    );
}

#[test]
fn unknown_key_is_rejected() {
    let err = ShortModelParams::from_json(r#"{"short_floor_epsilon": 0.2}"#).err();
    assert!(err.is_some_and(|e| e.contains("unknown field `short_floor_epsilon`")));
}

#[test]
fn sex_section_overrides_inference_thresholds() -> Result<(), String> {
    let p = ShortModelParams::from_json(r#"{"sex": {"max_autosome_density_ratio": 1.1}}"#)?;
    let expect = crate::catalog::SexInferenceParams {
        max_autosome_density_ratio: 1.1,
        ..crate::catalog::SexInferenceParams::default()
    };
    assert_eq!(p.sex, expect);
    assert_eq!(
        ShortModelParams::default().sex,
        crate::catalog::SexInferenceParams::default()
    );
    let err = ShortModelParams::from_json(r#"{"sex": {"max_ratio": 1.1}}"#).err();
    assert!(err.is_some_and(|e| e.contains("unknown field `max_ratio`")));
    Ok(())
}

#[test]
fn swapped_sex_thresholds_are_rejected() {
    let swapped = r#"{"sex": {"y_present_copies": 2.0, "y_gain_copies": 1.0}}"#;
    let err = ShortModelParams::from_json(swapped).err();
    assert!(err.is_some_and(|e| e.contains("y_present_copies")));
    assert!(ShortModelParams::from_json(r#"{"sex": {"y_present_copies": 0.0}}"#).is_err());
}
