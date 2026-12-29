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

/// Review short#6: negative or zero rates reached the likelihood as `NaN` or an empty grid.
#[test]
fn rates_and_scales_the_model_cannot_use_are_rejected() {
    for (json, rule) in [
        (r#"{"irr_background_mean": -1.0}"#, "irr_background_mean"),
        (r#"{"branch_prior_weight": -5.0}"#, "branch_prior_weight"),
        (r#"{"insert_pmf_floor": 0.0}"#, "insert_pmf_floor"),
        (
            r#"{"pass_gq": {"thin_het_max_minor_share": 7.0}}"#,
            "thin_het_max_minor_share",
        ),
        (r#"{"grid_irr_len_factor": -1.0}"#, "grid_irr_len_factor"),
        (r#"{"mismap_rate_scale": -1.0}"#, "mismap_rate_scale"),
        (
            r#"{"enclosing_mismap_scale": -1.0}"#,
            "enclosing_mismap_scale",
        ),
        (
            r#"{"over_read_enclosing_weight": 2.0}"#,
            "over_read_enclosing_weight",
        ),
        (r#"{"stutter_tail_decay": -1.0}"#, "stutter_tail_decay"),
        (r#"{"mut_short_min_depth": -1.0}"#, "mut_short_min_depth"),
    ] {
        let err = ShortModelParams::from_json(json).err().unwrap_or_default();
        assert!(err.contains(rule), "{json}: {err}");
    }
    // Defined settings stay: 0 (or less, for `n0`) switches these off.
    for json in [
        r#"{"depth_temper": {"n0": 0.0}}"#,
        r#"{"depth_temper": {"n0": -1.0}}"#,
        r#"{"mismap_rate_scale": 0.0}"#,
        r#"{"enclosing_mismap_scale": 0.0}"#,
        r#"{"irr_background_mean": 0.0}"#,
        r#"{"insert_window": {"flank_bp": 0}}"#,
        r#"{"pass_gq": {"thin_het_max_minor_share": 0.0}}"#,
        r#"{"short_floor_eps": 0.1, "stutter_theta_pcr": 0.005}"#,
        r#"{"sex": {"max_autosome_density_ratio": 2.5}}"#,
    ] {
        assert!(ShortModelParams::from_json(json).is_ok(), "{json}");
    }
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

/// Regression (#17): validation covers `DepthTemperParams`, `NoReadsParams`, `PoolOnlyParams`,
/// `PoolSharedParams`, `SatelliteFlankParams`, and `ReadEvidenceParams`.
#[test]
fn remaining_nested_param_sections_are_validated() {
    let mut nan_dt = ShortModelParams::default();
    nan_dt.depth_temper.n0 = f64::NAN;
    assert!(nan_dt.validate().is_err());

    for (json, rule) in [
        (
            r#"{"sink_gate": {"no_reads": {"slid_anchor_max_tract_frac": 1.5}}}"#,
            "slid_anchor_max_tract_frac",
        ),
        (
            r#"{"sink_gate": {"no_reads": {"unenclosed_allele_min_expected": -1.0}}}"#,
            "unenclosed_allele_min_expected",
        ),
        (
            r#"{"sink_gate": {"pool_only": {"min_anchored_frac": 1.5}}}"#,
            "min_anchored_frac",
        ),
        (
            r#"{"sink_gate": {"pool_only": {"capture_background": -1.0}}}"#,
            "capture_background",
        ),
        (
            r#"{"sink_gate": {"pool_shared": {"min_label_frac": 1.5}}}"#,
            "min_label_frac",
        ),
        (
            r#"{"sink_gate": {"satellite_flank": {"anchor_slack_bp": -5}}}"#,
            "anchor_slack_bp",
        ),
        (
            r#"{"sink_gate": {"satellite_flank": {"irr_excess_purity": 2.0}}}"#,
            "irr_excess_purity",
        ),
        (
            r#"{"read_evidence": {"censored_slack_units": -1.0}}"#,
            "censored_slack_units",
        ),
        (
            r#"{"read_evidence": {"censored_slack_frac": 1.5}}"#,
            "censored_slack_frac",
        ),
    ] {
        let err = ShortModelParams::from_json(json).err().unwrap_or_default();
        assert!(err.contains(rule), "{json}: {err}");
    }
}

/// Ratchet (M4): new `ShortModelParams` fields must live in nested `*Params` sub-structs with
/// `#[serde(deny_unknown_fields)]`, not as new flat top-level keys.
#[test]
fn flat_top_level_param_keys_do_not_grow() -> Result<(), String> {
    let val = serde_json::to_value(ShortModelParams::default()).map_err(|e| e.to_string())?;
    let map = val
        .as_object()
        .ok_or_else(|| "ShortModelParams did not serialize to a JSON object".to_owned())?;
    let flat_keys = map.values().filter(|v| !v.is_object()).count();
    assert!(
        flat_keys <= 179,
        "ShortModelParams has {flat_keys} flat top-level keys (limit: 179); add new fields in a nested `*Params` sub-struct"
    );
    Ok(())
}
