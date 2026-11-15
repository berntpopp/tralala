use super::*;

fn p() -> ShortModelParams {
    ShortModelParams::default()
}

fn rep(m: &[u8]) -> SegShape {
    SegShape::Repeat(m.to_vec())
}

fn stutter(o: u32, t: u32) -> f64 {
    match o.abs_diff(t) {
        0 => 0.9,
        1 => 0.04,
        _ => 1e-4,
    }
}

fn partial(segments: Vec<u32>, anchored_left: bool) -> FlankingPartialFrag {
    FlankingPartialFrag {
        min_units: segments.iter().sum(),
        overhang_bp: 0,
        mapq: 60,
        branch_id: "b".to_owned(),
        segments,
        anchored_left,
    }
}

fn best_het(states: &[Vec<u32>], reads: &[Vec<u32>]) -> (Vec<u32>, Vec<u32>) {
    let mut best = (f64::NEG_INFINITY, 0, 0);
    for a in 0..states.len() {
        for b in a..states.len() {
            let ll: f64 = reads
                .iter()
                .map(|r| {
                    let fa = enclosing_state_factor(r, &states[a], &stutter);
                    let fb = enclosing_state_factor(r, &states[b], &stutter);
                    (0.5 * fa + 0.5 * fb).ln()
                })
                .sum();
            if ll > best.0 {
                best = (ll, a, b);
            }
        }
    }
    (states[best.1].clone(), states[best.2].clone())
}

#[test]
fn dm2_like_three_segment_het_is_exact() {
    let shapes = [rep(b"CAGG"), rep(b"CAGA"), rep(b"CCTG")];
    assert!(is_eligible(&shapes, true, &[1.0, 0.95, 0.9], &p()));
    let (h1, h2) = (vec![7, 3, 18], vec![8, 3, 26]);
    let mut reads = Vec::new();
    for i in 0..10 {
        reads.push(if i % 2 == 0 { h1.clone() } else { h2.clone() });
    }
    reads.push(vec![7, 3, 19]); // one stutter read
    let mut ev = SegmentEvidence::new(3);
    for r in &reads {
        ev.add_enclosing(r);
    }
    let states = candidate_states(&ev, &[(0, 40); 3], &p()).unwrap_or_default();
    assert!(states.contains(&h1) && states.contains(&h2));
    assert!(states.len() <= p().segment_state_cap);
    assert_eq!(best_het(&states, &reads), (h1, h2));
}

#[test]
fn partials_complete_only_their_closed_segments() {
    let mut ev = SegmentEvidence::new(3);
    ev.add_partial(&partial(vec![7, 3, 11], true));
    ev.add_partial(&partial(vec![0, 2, 26], false));
    assert_eq!(ev.complete[0].keys().copied().collect::<Vec<_>>(), [7]);
    assert_eq!(ev.complete[1].keys().copied().collect::<Vec<_>>(), [3]);
    assert_eq!(ev.complete[2].keys().copied().collect::<Vec<_>>(), [26]);
    let left = partial(vec![7, 3, 11], true);
    let f_fit = partial_state_factor(&left, &[7, 3, 18], &stutter, &p());
    let f_short = partial_state_factor(&left, &[7, 3, 5], &stutter, &p());
    assert!(f_fit > f_short);
}

#[test]
fn sca8_like_never_complete_segment_falls_back_to_1d() {
    let mut ev = SegmentEvidence::new(2);
    for _ in 0..6 {
        ev.add_partial(&partial(vec![0, 40], false));
        ev.add_partial(&partial(vec![2, 30], true));
    }
    assert!(ev.complete[1].is_empty());
    // The open segment keeps its whole 1-D range, which exceeds the state cap: the caller keeps
    // the 1-D grid, so the total equals the 1-D call.
    assert!(candidate_states(&ev, &[(0, 40), (0, 500)], &p()).is_none());
}

#[test]
fn fmr1_like_interrupted_repeat_is_excluded() {
    let shapes = [SegShape::Mixed, rep(b"CGG")];
    assert!(!is_eligible(&shapes, true, &[1.0, 1.0], &p()));
    let switch = [rep(b"CGG"), rep(b"AGG")];
    assert!(!is_eligible(&switch, true, &[0.5, 1.0], &p()));
    assert!(!is_eligible(&switch, false, &[1.0, 1.0], &p()));
    assert!(!is_eligible(
        &[rep(b"CAG"), SegShape::Literal(24), rep(b"CAA")],
        true,
        &[1.0; 3],
        &p()
    ));
    assert!(is_eligible(&switch, true, &[1.0, 1.0], &p()));
}

#[test]
fn shapes_map_fixed_literals() {
    let segs = [CompiledSegment::Fixed {
        id: "f".to_owned(),
        seq: b"ACGT".to_vec(),
        counted_units: 0,
    }];
    assert_eq!(shapes_from_segments(&segs), [SegShape::Literal(4)]);
}
