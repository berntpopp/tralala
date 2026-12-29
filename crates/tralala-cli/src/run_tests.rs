use super::{load_model_params, usable_threads};

#[test]
fn threads_are_cut_only_far_above_the_cores() {
    assert_eq!(usable_threads(1, 4), 1);
    assert_eq!(
        usable_threads(64, 4),
        64,
        "moderate oversubscription is kept"
    );
    assert_eq!(usable_threads(1_000, 4), 64);
    assert_eq!(usable_threads(128, 128), 128);
    assert_eq!(usable_threads(100_000, 128), 128);
    assert_eq!(usable_threads(0, 4), 1);
}

#[test]
fn model_params_must_be_a_json_object() {
    let f = std::env::temp_dir().join(format!("tralala_mp_{}.json", std::process::id()));
    let load = |text: &str| {
        std::fs::write(&f, text).unwrap();
        load_model_params(Some(&f)).map(|m| m.overrides.unwrap())
    };
    assert_eq!(
        load(r#"{ "mosaic_min_reads": 2 }"#).unwrap(),
        r#"{"mosaic_min_reads":2}"#
    );
    for bad in ["[0.9]", "3", "null", "[]"] {
        let err = load(bad).unwrap_err();
        assert!(err.contains("JSON object"), "{bad}: {err}");
    }
    assert!(load(r#"{"no_such_key": 1}"#).is_err());
    let _ = std::fs::remove_file(&f);
}
