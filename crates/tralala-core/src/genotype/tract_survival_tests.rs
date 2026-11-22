use super::{FragGcTally, FragWindow, SampleTractParams, tally};
use crate::genotype::gc_dropout::GcDropoutParams;

/// 600 bp of `AT`-rich, 400 bp of `GC`, 600 bp of `AT`-rich sequence with a 30 bp tract at 1500.
fn window() -> FragWindow {
    let mut seq = b"ACGTAT".repeat(100);
    seq.extend_from_slice(&b"GGCCGC".repeat(67)[..400]);
    seq.extend(b"ATACGT".repeat(100));
    FragWindow {
        start0: 10_000,
        seq,
        tracts: vec![(11_500, 11_530)],
        frags: Vec::new(),
    }
}

/// A fragment at every `step`th start of each length, the high-`GC` ones kept by `keep(i)`.
fn fill(w: &mut FragWindow, lens: &[u32], step: usize, keep: impl Fn(usize) -> bool) {
    let n = w.seq.len();
    for &len in lens {
        let l = usize::try_from(len).unwrap_or(n);
        for i in (0..n.saturating_sub(l)).step_by(step) {
            let gc = w.seq[i..i + l]
                .iter()
                .filter(|&&b| b == b'G' || b == b'C')
                .count();
            if 100 * gc < 85 * l || keep(i) {
                w.frags.push((w.start0 + i as u64, len));
            }
        }
    }
}

/// A library keeping `survival(GC)` of each placement's fragments: a placement adds its
/// survival, a fragment is kept whenever the sum passes 1 (error diffusion, no RNG).
fn fill_curve(w: &mut FragWindow, survival: impl Fn(f64) -> f64) {
    let mut carry = 0.0;
    for len in [200_usize, 300] {
        for i in 0..w.seq.len().saturating_sub(len) {
            let gc = w.seq[i..i + len]
                .iter()
                .filter(|&&b| b == b'G' || b == b'C')
                .count();
            carry += survival(crate::num::usize_to_f64(gc) / crate::num::usize_to_f64(len));
            if carry >= 1.0 {
                carry -= 1.0;
                w.frags
                    .push((w.start0 + i as u64, u32::try_from(len).unwrap_or(0)));
            }
        }
    }
}

/// ws-36c: a library losing fragments from `GC` 0.6 on (the sim's real-survival curve
/// `[0.6, 1], [0.85, top]`) measures `top`: fragments at `low_gc`-`high_gc` are left out. With
/// them as the full-survival reference (`low_gc = high_gc`, ws-36b) the fit reads it high.
#[test]
fn survival_ignores_the_band_below_high_gc() {
    // A `CpG` island: 150 bp blocks ramping `GC` 0.5 -> 1.0 -> 0.5 in tenths.
    let island: Vec<u8> = [5_usize, 6, 7, 8, 9, 10, 10, 9, 8, 7, 6, 5]
        .iter()
        .flat_map(|&f| {
            [&b"GCGCGCGCGC"[..f], &b"ATATATATAT"[..10 - f]]
                .concat()
                .repeat(15)
        })
        .collect();
    let p = SampleTractParams::default();
    let split = SampleTractParams {
        low_gc: p.high_gc,
        ..p
    };
    for top in [0.6, 0.82] {
        let mut w = FragWindow {
            start0: 0,
            seq: island.clone(),
            ..FragWindow::default()
        };
        fill_curve(&mut w, |gc| {
            let ramp = ((gc - 0.6) / 0.25).clamp(0.0, 1.0);
            ramp.mul_add(top - 1.0, 1.0)
        });
        let t = tally(std::slice::from_ref(&w), &p);
        let s = t.mle(&p);
        let seen = (t.observed(), t.expected(), t.information());
        assert!((s - top).abs() < 0.02, "{top}: {s} {seen:?}");
        let old = tally(&[w], &split).mle(&split);
        assert!(old > top + 0.03, "{top}: the split reads it high: {old}");
    }
    assert_eq!(
        (p.gc_class(0.59), p.gc_class(0.6), p.gc_class(0.85)),
        (Some(false), None, Some(true))
    );
    assert!(split.rules().iter().all(|r| r.1));
    let bad = SampleTractParams { low_gc: 0.9, ..p };
    assert!(!bad.rules().iter().all(|r| r.1), "low_gc above high_gc");
}

/// A library keeping every fragment measures survival 1; one keeping every other high-`GC`
/// fragment measures ~0.5, shrunk toward the prior by `prior_fragments`.
#[test]
fn survival_tracks_kept_high_gc_fragments() {
    let p = SampleTractParams::default();
    let mut all = window();
    fill(&mut all, &[200, 300], 1, |_| true);
    let t = tally(&[all], &p);
    assert!(
        t.information() > 50.0,
        "{:?}",
        (t.observed(), t.expected(), t.information())
    );
    let s = t.survival(0.7, &p).unwrap_or(0.0);
    assert!(
        (s - 1.0).abs() < 0.05,
        "native: {s} {:?}",
        (t.observed(), t.expected(), t.information())
    );

    let mut half = window();
    fill(&mut half, &[200, 300], 1, |i| i % 2 == 0);
    let t = tally(&[half], &p);
    let raw = t.mle(&p);
    assert!(
        (raw - 0.5).abs() < 0.05,
        "raw {raw} {:?}",
        (t.observed(), t.expected(), t.information())
    );
    assert!(
        (t.survival(0.7, &p).unwrap_or(0.0) - raw).abs() < 1e-12,
        "no shrinkage by default"
    );
    let shrunk = SampleTractParams {
        prior_fragments: 50.0,
        ..p
    };
    let s = t.survival(0.7, &shrunk).unwrap_or(0.0);
    assert!(s > raw && s < 0.7, "shrunk toward the prior: {s}");
}

/// Fragments over a tract are not counted; a window without fragments adds no evidence.
#[test]
fn tracts_and_empty_windows_add_nothing() {
    let p = SampleTractParams::default();
    let mut w = window();
    w.frags = vec![(11_450, 200), (11_520, 200)];
    let t = tally(&[w, window()], &p);
    assert_eq!(
        (t.windows, t.fragments.len()),
        (0, 0),
        "{:?}",
        (t.observed(), t.expected(), t.information())
    );
    assert_eq!(t.survival(0.7, &p), None, "no evidence: the constant stays");
}

/// Survival 1 makes every knot 1; the default knot's survival leaves them; lower survival
/// scales each knot's loss.
#[test]
fn top_survival_rescales_the_knots() {
    let p = GcDropoutParams::default();
    let one = p.with_top_survival(1.0);
    assert!(
        one.tract_efficiency
            .iter()
            .all(|k| (k[1] - 1.0).abs() < 1e-12)
    );
    let same = p.with_top_survival(0.70);
    for (a, b) in same.tract_efficiency.iter().zip(&p.tract_efficiency) {
        assert!((a[1] - b[1]).abs() < 1e-12);
    }
    let low = p.with_top_survival(0.40);
    assert!((low.tract_efficiency[2][1] - 0.40).abs() < 1e-12);
    assert!((low.tract_efficiency[1][1] - 0.44).abs() < 1e-12);
    assert!((low.tract_efficiency[0][1] - 1.0).abs() < 1e-12);
    assert!((p.with_top_survival(0.0).tract_efficiency[2][1] - p.min_efficiency).abs() < 1e-12);
}

/// Reads covering only the `GC`-rich middle of a window (a simulated background of the tract
/// +-300 bp, or a capture bait) measure survival 1: placements span only the covered part.
#[test]
fn partial_coverage_does_not_bias_survival() {
    let p = SampleTractParams::default();
    let mut w = window();
    fill(&mut w, &[200, 300], 1, |_| true);
    w.frags
        .retain(|f| f.0 >= 10_450 && f.0 + u64::from(f.1) <= 11_150);
    let t = tally(&[w], &p);
    let raw = t.mle(&p);
    assert!(
        (raw - 1.0).abs() < 0.1,
        "covered span only: {raw} {:?}",
        (t.observed(), t.expected(), t.information())
    );
}

/// A few short low-`GC` fragments in a mostly high-`GC` window (a `CpG` island whose longer
/// fragments all cross the tract) say nothing about survival: each fragment is weighed against
/// placements of its own length, so lengths the window cannot hold do not inflate it.
#[test]
fn short_fragments_are_weighed_at_their_own_length() {
    let p = SampleTractParams::default();
    let mut gc = window();
    fill(&mut gc, &[200, 300], 1, |_| true);
    let mut island = FragWindow {
        start0: 50_000,
        seq: [b"AT".repeat(60), b"GGCGCC".repeat(100)].concat(),
        tracts: vec![(50_400, 50_430)],
        frags: vec![(50_000, 110), (50_002, 112), (50_150, 200), (50_160, 220)],
    };
    island.seq.truncate(720);
    let t = tally(&[gc, island], &p);
    let s = t.mle(&p);
    assert!(
        (s - 1.0).abs() < 0.1,
        "{s} {:?}",
        (t.observed(), t.expected(), t.information())
    );
}

/// The sample's survival rescales the knots at `WGS` loci only; capture and amplicon loci keep
/// the constant (user decision 2026-11-22), and without an estimate every assay does.
#[test]
fn sample_survival_applies_at_wgs_loci_only() {
    use crate::genotype::types::AssayMode;
    let p = GcDropoutParams {
        sample_survival: Some(1.0),
        ..GcDropoutParams::default()
    };
    let top = |q: GcDropoutParams| q.tract_efficiency[2][1];
    assert!((top(p.for_assay(AssayMode::Wgs)) - 1.0).abs() < 1e-12);
    for a in [
        AssayMode::Capture,
        AssayMode::Amplicon,
        AssayMode::Cas9,
        AssayMode::Auto,
    ] {
        assert!((top(p.for_assay(a)) - 0.70).abs() < 1e-12, "{a:?}");
    }
    let none = GcDropoutParams::default().for_assay(AssayMode::Wgs);
    assert!((top(none) - 0.70).abs() < 1e-12);
    assert!(SampleTractParams::default().enabled);
}

/// The fit's edges: no information gives no estimate even at `min_information` `0`; no kept
/// high-`GC` fragment floors the top knot at `min_efficiency`; only high-`GC` ones hit
/// `max_survival`.
#[test]
fn survival_edges_are_bounded() {
    let zero = SampleTractParams {
        min_information: 0.0,
        ..SampleTractParams::default()
    };
    assert_eq!(FragGcTally::default().survival(0.7, &zero), None);

    let p = SampleTractParams::default();
    let mut none = window();
    fill(&mut none, &[200, 300], 1, |_| false);
    let t = tally(&[none], &p);
    let s = t.survival(0.7, &p).unwrap_or(1.0);
    assert!(s < 1e-6, "no high-GC fragment kept: {s}");
    let g = GcDropoutParams::default();
    let top = g.with_top_survival(s).tract_efficiency[2][1];
    assert!((top - g.min_efficiency).abs() < 1e-12, "floored: {top}");

    let all_high = FragGcTally {
        windows: 1,
        fragments: vec![(true, 0.5); 100],
    };
    assert!((all_high.mle(&p) - p.max_survival).abs() < 1e-9);
}
