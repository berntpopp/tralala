use std::collections::BTreeMap;

use super::*;
use crate::genotype::ShortModelParams;

fn tally(
    tracts: u64,
    in_starts: u64,
    flank_starts: u64,
    tract_bp: u64,
    flank_bp: u64,
) -> StartTally {
    StartTally {
        tracts,
        in_starts,
        flank_starts,
        tract_bp,
        flank_bp,
    }
}

#[test]
fn defaults_off_and_json_turns_per_sample_on() {
    let d = ShortModelParams::default().sink_gate.in_repeat_depth;
    assert_eq!(d, InRepeatDepthParams::DEFAULT);
    assert_eq!(d.mode, InRepeatDepthMode::Off);
    let j = r#"{"sink_gate":{"in_repeat_depth":{"mode":"per_sample","prior_starts":10}}}"#;
    let d = ShortModelParams::from_json(j)
        .unwrap()
        .sink_gate
        .in_repeat_depth;
    assert_eq!(d.mode, InRepeatDepthMode::PerSample);
    assert!((d.prior_starts - 10.0).abs() < 1e-12);
}

#[test]
fn rich_evidence_gives_raw_ratio_and_thin_evidence_shrinks_to_one() {
    let p = InRepeatDepthParams::DEFAULT;
    // GAA: 0.2 starts/bp in flanks, 0.3 in tracts, 100 kb of tract: eta ~1.5.
    let rich = BTreeMap::from([(
        b"AAG".to_vec(),
        tally(500, 30_000, 40_000, 100_000, 200_000),
    )]);
    let (etas, rows) = estimate_eta(&rich, &p);
    let eta = etas[b"AAG".as_slice()];
    assert!((eta - 1.5).abs() < 0.01, "{eta}");
    assert_eq!(rows.len(), 2);
    assert_eq!(rows[0].class, "gc:0.00-0.50");
    assert_eq!(rows[1].class, "motif:AAG");
    assert!((rows[1].eta_raw.unwrap() - 1.5).abs() < 1e-12);
    // Same ratio from 2 expected starts: barely moves off 1.
    let thin = BTreeMap::from([(b"AAG".to_vec(), tally(1, 3, 4, 100, 200))]);
    let eta = estimate_eta(&thin, &p).0[b"AAG".as_slice()];
    assert!((eta - 1.0).abs() < 0.02, "{eta}");
}

#[test]
fn thin_motif_follows_its_gc_bin_and_eta_is_clamped() {
    let p = InRepeatDepthParams::DEFAULT;
    let m = BTreeMap::from([
        (
            b"AAG".to_vec(),
            tally(500, 30_000, 40_000, 100_000, 200_000),
        ),
        (b"AAT".to_vec(), tally(0, 0, 0, 0, 0)),
        (
            b"CCG".to_vec(),
            tally(500, 100_000, 10_000, 100_000, 200_000),
        ),
    ]);
    let (etas, _) = estimate_eta(&m, &p);
    let (gaa, aat) = (etas[b"AAG".as_slice()], etas[b"AAT".as_slice()]);
    assert!((aat - gaa).abs() < 0.01, "{aat} vs {gaa}");
    assert!((etas[b"CCG".as_slice()] - p.max_eta).abs() < 1e-12);
}

#[test]
fn locus_eta_uses_main_pooled_motif_else_first_canonical_else_one() {
    let etas = BTreeMap::from([(b"AGC".to_vec(), 1.3), (b"ACT".to_vec(), 0.8)]);
    let none = BTreeMap::new();
    let sca8 = [b"ACT".to_vec(), b"AGC".to_vec()];
    assert!((locus_eta(&etas, &sca8, &none) - 0.8).abs() < 1e-12);
    let pooled = BTreeMap::from([(b"ACT".to_vec(), 3), (b"AGC".to_vec(), 70)]);
    assert!((locus_eta(&etas, &sca8, &pooled) - 1.3).abs() < 1e-12);
    let unknown = BTreeMap::from([(b"AAG".to_vec(), 9)]);
    assert!((locus_eta(&etas, &sca8, &unknown) - 1.0).abs() < 1e-12);
    assert!((locus_eta(&etas, &[], &none) - 1.0).abs() < 1e-12);
}
