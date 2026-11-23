use super::{FragGcTally, FragWindow, GcFragment, SampleTractParams, tally};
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
    fill_gc(w, lens, step, |i, gc| gc < 0.85 || keep(i));
}

/// A fragment at every `step`th start of each length kept by `keep(start, GC)`.
fn fill_gc(w: &mut FragWindow, lens: &[u32], step: usize, keep: impl Fn(usize, f64) -> bool) {
    let n = w.seq.len();
    for &len in lens {
        let l = usize::try_from(len).unwrap_or(n);
        for i in (0..n.saturating_sub(l)).step_by(step) {
            let gc = w.seq[i..i + l]
                .iter()
                .filter(|&&b| b == b'G' || b == b'C')
                .count();
            if keep(i, crate::num::usize_to_f64(gc) / f64::from(len)) {
                w.frags.push((w.start0 + i as u64, len));
            }
        }
    }
}

/// A library keeping `survival(GC)` of each placement's fragments: a placement adds its
/// survival, a fragment is kept whenever the sum passes 1 (error diffusion, no RNG).
fn fill_curve(w: &mut FragWindow, survival: impl Fn(f64) -> f64) {
    let carry = std::cell::Cell::new(0.0);
    fill_gc(w, &[200, 300], 1, |_, gc| {
        let c = carry.get() + survival(gc);
        carry.set(c - f64::from(u8::from(c >= 1.0)));
        c >= 1.0
    });
}

/// A `CpG` island: 150 bp blocks ramping `GC` 0.5 -> 1.0 -> 0.5 in tenths.
fn island() -> FragWindow {
    let seq: Vec<u8> = [5_usize, 6, 7, 8, 9, 10, 10, 9, 8, 7, 6, 5]
        .iter()
        .flat_map(|&f| {
            [&b"GCGCGCGCGC"[..f], &b"ATATATATAT"[..10 - f]]
                .concat()
                .repeat(15)
        })
        .collect();
    FragWindow {
        seq,
        ..FragWindow::default()
    }
}

/// Survival 1 below `knee`, linear to `ramp` just below 0.85, `top` from 0.85.
fn curve(knee: f64, ramp: f64, top: f64) -> impl Fn(f64) -> f64 {
    let p = SampleTractParams::default();
    move |gc: f64| {
        let len = 1_000_u32;
        let gc_bases = crate::num::f64_to_u32_clamped((gc * f64::from(len)).round());
        let (a, h) = p.shares((gc_bases, len), knee);
        h.mul_add(top - 1.0, a.mul_add(ramp - 1.0, 1.0))
    }
}

/// ws-36c: a library losing fragments from a knee on (the sim's real-survival curve
/// `[0.6, 1], [0.85, 0.82]`, or a lower top above 0.85) gives back its knee, ramp end and top;
/// the former step fit (`knee_min_gc = high_gc`) reads the top high. A step library gives back
/// the step.
#[test]
fn fit_recovers_knee_and_top() {
    let p = SampleTractParams::default();
    let step = SampleTractParams {
        knee_min_gc: p.high_gc,
        ..p
    };
    assert_eq!(step.knees(), vec![p.high_gc]);
    assert_eq!(p.knees().len(), 10);
    for (knee, ramp, top) in [
        (0.6, 0.82, 0.82),
        (0.7, 0.6, 0.6),
        (0.6, 0.82, 0.6),
        (0.85, 1.0, 0.7),
    ] {
        let mut w = island();
        fill_curve(&mut w, curve(knee, ramp, top));
        let fit = tally(std::slice::from_ref(&w), &p).fit(&p);
        // A ramp ending at 1 is the step at any knee.
        let step_like = (fit.ramp - 1.0).abs() < 0.03 && knee >= p.high_gc;
        assert!(
            (fit.knee - knee).abs() < 1e-9 || step_like,
            "{knee} {top}: {fit:?}"
        );
        assert!((fit.top - top).abs() < 0.03, "{knee} {top}: {fit:?}");
        if knee < p.high_gc {
            assert!((fit.ramp - ramp).abs() < 0.03, "{knee} {ramp}: {fit:?}");
        }
        let old = tally(&[w], &step).fit(&step);
        if knee < p.high_gc && (ramp - top).abs() < 1e-9 {
            assert!(old.top > top + 0.03, "{knee} {top}: step {old:?}");
        }
    }
}

/// A library keeping every fragment measures survival 1; one keeping every other high-`GC`
/// fragment measures ~0.5, shrunk toward the prior by `prior_fragments`.
#[test]
fn survival_tracks_kept_high_gc_fragments() {
    let p = SampleTractParams::default();
    let mut all = window();
    fill(&mut all, &[200, 300], 1, |_| true);
    let fit = tally(&[all], &p).fit(&p);
    assert!(fit.information > 50.0, "{fit:?}");
    let s = FragGcTally::survival(&fit, 0.7, &p).unwrap_or(0.0);
    assert!((s - 1.0).abs() < 0.05, "native: {s} {fit:?}");

    let mut half = window();
    fill(&mut half, &[200, 300], 1, |i| i % 2 == 0);
    let fit = tally(&[half], &p).fit(&p);
    let raw = fit.top;
    assert!((raw - 0.5).abs() < 0.05, "raw {raw} {fit:?}");
    assert!(
        (FragGcTally::survival(&fit, 0.7, &p).unwrap_or(0.0) - raw).abs() < 1e-12,
        "no shrinkage by default"
    );
    let shrunk = SampleTractParams {
        prior_fragments: 50.0,
        ..p
    };
    let s = FragGcTally::survival(&fit, 0.7, &shrunk).unwrap_or(0.0);
    assert!(s > raw && s < 0.7, "shrunk toward the prior: {s}");
}

/// Fragments over a tract count by default (ws-36c r4) and are left out with
/// `skip_tract_fragments`; a window without fragments adds no evidence.
#[test]
fn tracts_and_empty_windows_add_nothing() {
    let p = SampleTractParams {
        skip_tract_fragments: true,
        ..SampleTractParams::default()
    };
    let mut rich = FragWindow {
        tracts: vec![(870, 930)],
        ..island()
    };
    fill(&mut rich, &[200, 300], 1, |_| true);
    let over = |f: &&(u64, u32)| f.0 < 930 && f.0 + u64::from(f.1) > 870;
    let n_over = rich.frags.iter().filter(over).count();
    let all = tally(std::slice::from_ref(&rich), &SampleTractParams::default());
    let skipped = tally(std::slice::from_ref(&rich), &p);
    let (all, skipped) = (all.fragments.len(), skipped.fragments.len());
    // Only the span-defining edge fragments may drop besides the tract's.
    assert!(
        n_over > 0 && all + 4 >= skipped + n_over,
        "{all} {skipped} {n_over}"
    );
    let mut w = window();
    w.frags = vec![(11_450, 200), (11_520, 200)];
    let t = tally(&[w, window()], &p);
    assert_eq!((t.windows, t.fragments.len()), (0, 0));
    let fit = t.fit(&p);
    assert_eq!(
        FragGcTally::survival(&fit, 0.7, &p),
        None,
        "no evidence: the constant stays"
    );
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
    let fit = tally(&[w], &p).fit(&p);
    assert!((fit.top - 1.0).abs() < 0.1, "covered span only: {fit:?}");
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
    let fit = tally(&[gc, island], &p).fit(&p);
    assert!((fit.top - 1.0).abs() < 0.1, "{fit:?}");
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

/// ws-36c r3: a locus's expected pairs scale with its own flank depth, so the sample's top
/// applies relative to the fitted survival at the flank's mean `GC` (CHM: knee 0.4, ramp 0.67,
/// top 0.65; a `GC` 0.6 flank keeps 0.85 of the low-`GC` baseline). Capture loci, a sample
/// without a curve or a locus without flank `GC` keep the former value.
#[test]
fn sample_top_is_relative_to_the_flank() {
    use crate::genotype::types::AssayMode;
    let base = GcDropoutParams {
        sample_survival: Some(0.65),
        ..GcDropoutParams::default()
    };
    let curved = GcDropoutParams {
        sample_curve: Some((0.4, 0.67)),
        ..base
    };
    let top = |q: GcDropoutParams| q.tract_efficiency[2][1];
    let flank = 1.0 + (0.2 / 0.45) * (0.67 - 1.0);
    let got = top(curved.for_locus(AssayMode::Wgs, Some(0.6)));
    assert!((got - 0.65 / flank).abs() < 1e-12, "{got}");
    assert!((top(curved.for_locus(AssayMode::Wgs, Some(0.35))) - 0.65).abs() < 1e-12);
    assert!((top(curved.for_locus(AssayMode::Wgs, None)) - 0.65).abs() < 1e-12);
    assert!((top(base.for_locus(AssayMode::Wgs, Some(0.6))) - 0.65).abs() < 1e-12);
    assert!((top(curved.for_locus(AssayMode::Capture, Some(0.6))) - 0.70).abs() < 1e-12);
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
    let empty = FragGcTally::default().fit(&zero);
    assert_eq!(FragGcTally::survival(&empty, 0.7, &zero), None);

    let p = SampleTractParams::default();
    let step = SampleTractParams {
        knee_min_gc: p.high_gc,
        ..p
    };
    let mut none = window();
    fill(&mut none, &[200, 300], 1, |_| false);
    let s = FragGcTally::survival(&tally(&[none], &step).fit(&step), 0.7, &step).unwrap_or(1.0);
    assert!(s < 1e-4, "no high-GC fragment kept: {s}");
    let g = GcDropoutParams::default();
    let top = g.with_top_survival(s).tract_efficiency[2][1];
    assert!((top - g.min_efficiency).abs() < 1e-12, "floored: {top}");

    let all_high = FragGcTally {
        windows: 1,
        knees: vec![p.high_gc],
        fragments: vec![
            GcFragment {
                gc_len: (90, 100),
                high: (0.5, 0.25),
                at: vec![(0.0, 0.0)],
            };
            100
        ],
    };
    assert!((all_high.fit(&p).top - p.max_survival).abs() < 1e-4);
}

/// ws-36c r5: past `top_slope_gc` a `WGS` locus's efficiency falls linearly from the top to
/// `top_slope_ratio` of it at `GC` 1.0; the default ratio 1 leaves the knots exactly, and
/// capture loci never slope.
#[test]
fn top_slope_tilts_the_efficiency_past_its_gc() {
    use crate::genotype::types::AssayMode;
    let base = GcDropoutParams {
        sample_survival: Some(0.7),
        ..GcDropoutParams::default()
    };
    let flat = base.for_assay(AssayMode::Wgs);
    let at = |q: &GcDropoutParams, gc: f64| q.tract_efficiency_at(gc);
    assert_eq!(
        at(&flat, 1.0).to_bits(),
        0.7_f64.to_bits(),
        "ratio 1: unchanged"
    );
    let mut tilted = base;
    tilted.sample_tract.top_slope_ratio = 0.8;
    let wgs = tilted.for_assay(AssayMode::Wgs);
    assert!((at(&wgs, 1.0) - 0.56).abs() < 1e-12, "{}", at(&wgs, 1.0));
    let mid = at(&flat, 0.9375) * 0.9;
    assert!((at(&wgs, 0.9375) - mid).abs() < 1e-12);
    assert!(
        (at(&wgs, 0.85) - at(&flat, 0.85)).abs() < 1e-12,
        "below the slope's GC"
    );
    let capture = tilted.for_assay(AssayMode::Capture);
    assert!(
        (at(&capture, 1.0) - 0.70).abs() < 1e-12,
        "capture keeps the constant"
    );
}
