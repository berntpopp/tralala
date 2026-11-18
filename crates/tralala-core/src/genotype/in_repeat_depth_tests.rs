use std::collections::BTreeMap;

use super::*;
use crate::genotype::ShortModelParams;

const ON: InRepeatDepthParams = InRepeatDepthParams {
    mode: InRepeatDepthMode::GcBins,
    ..InRepeatDepthParams::DEFAULT
};

/// Distinct per-bin values, to see which bin a motif lands in.
const BINS: InRepeatDepthParams = InRepeatDepthParams {
    eta_per_bin: [1.35, 0.93, 1.0, 0.95],
    ..ON
};

#[test]
fn defaults_off_and_json_turns_gc_bins_on() {
    let d = ShortModelParams::default().sink_gate.in_repeat_depth;
    assert_eq!(d, InRepeatDepthParams::DEFAULT);
    assert_eq!(d.mode, InRepeatDepthMode::Off);
    assert_eq!(d.eta_per_bin, [1.35, 1.0, 1.0, 1.0]);
    let j = r#"{"sink_gate":{"in_repeat_depth":{"mode":"gc_bins","eta_per_bin":[2,1,1,1]}}}"#;
    let d = ShortModelParams::from_json(j)
        .unwrap()
        .sink_gate
        .in_repeat_depth;
    assert_eq!(d.mode, InRepeatDepthMode::GcBins);
    assert!((d.eta_per_bin[0] - 2.0).abs() < 1e-12);
}

#[test]
fn at_unit_gets_1_35_and_others_1_by_default() {
    let none = BTreeMap::new();
    assert!((locus_eta(&ON, &[b"AAG".to_vec()], &none) - 1.35).abs() < 1e-12);
    assert!((locus_eta(&ON, &[b"AGC".to_vec()], &none) - 1.0).abs() < 1e-12);
    assert!((locus_eta(&ON, &[b"CCG".to_vec()], &none) - 1.0).abs() < 1e-12);
}

#[test]
fn bins_are_lower_inclusive() {
    let none = BTreeMap::new();
    assert!((locus_eta(&BINS, &[b"AAG".to_vec()], &none) - 1.35).abs() < 1e-12);
    assert!((locus_eta(&BINS, &[b"CCG".to_vec()], &none) - 0.95).abs() < 1e-12);
    // Edges are lower-inclusive: GC 0.5 is the 0.50-0.70 bin, 0.75 the 0.70-0.85 bin.
    assert!((locus_eta(&BINS, &[b"AC".to_vec()], &none) - 0.93).abs() < 1e-12);
    assert!((locus_eta(&BINS, &[b"ACCC".to_vec()], &none) - 1.0).abs() < 1e-12);
}

#[test]
fn off_is_one() {
    let p = InRepeatDepthParams::DEFAULT;
    assert!((locus_eta(&p, &[b"AAG".to_vec()], &BTreeMap::new()) - 1.0).abs() < 1e-12);
}

#[test]
fn locus_eta_uses_main_pooled_motif_else_first_canonical() {
    let sca8 = [b"ACT".to_vec(), b"AGC".to_vec()];
    let none = BTreeMap::new();
    assert!((locus_eta(&BINS, &sca8, &none) - 1.35).abs() < 1e-12);
    let pooled = BTreeMap::from([(b"ACT".to_vec(), 3), (b"AGC".to_vec(), 70)]);
    assert!((locus_eta(&BINS, &sca8, &pooled) - 0.93).abs() < 1e-12);
    assert!((locus_eta(&BINS, &[], &none) - 1.0).abs() < 1e-12);
}

fn canon(ms: &[&[u8]]) -> Vec<Vec<u8>> {
    ms.iter().map(|m| crate::seq::canonical_motif(m)).collect()
}

#[test]
fn htt_expanding_cag_gets_mid_bin_not_its_ccg_segment() {
    let htt = canon(&[b"CAG", b"CCG"]);
    let pooled = BTreeMap::from([(htt[0].clone(), 40)]);
    assert!((locus_eta(&BINS, &htt, &pooled) - 0.93).abs() < 1e-12);
    assert!((locus_eta(&ON, &htt, &pooled) - 1.0).abs() < 1e-12);
    assert!((locus_eta(&BINS, &htt, &BTreeMap::new()) - 0.93).abs() < 1e-12);
}

#[test]
fn sca8_ctg_expansion_gets_its_own_bin_not_cta() {
    let sca8 = canon(&[b"CTA", b"CTG"]);
    let pooled = BTreeMap::from([(sca8[0].clone(), 2), (sca8[1].clone(), 60)]);
    assert!((locus_eta(&BINS, &sca8, &pooled) - 0.93).abs() < 1e-12);
}

#[test]
fn fmr1_cgg_with_agg_interruptions_lands_in_top_bin() {
    // The catalogue's AGG-interrupted reference allele is not the unit: the CGG motif is.
    let fmr1 = canon(&[b"CGG", b"AGG"]);
    let pooled = BTreeMap::from([(fmr1[0].clone(), 80)]);
    assert!((locus_eta(&BINS, &fmr1, &pooled) - 0.95).abs() < 1e-12);
    assert!((locus_eta(&ON, &fmr1, &pooled) - 1.0).abs() < 1e-12);
    assert!((locus_eta(&BINS, &fmr1, &BTreeMap::new()) - 0.95).abs() < 1e-12);
}
