use super::*;
use crate::genotype::tail_anchor::partial_state_factor;

fn p() -> ShortModelParams {
    ShortModelParams::default()
}

fn rep(m: &[u8]) -> SegShape {
    SegShape::Repeat(m.to_vec())
}

fn mixed(units: &[&[u8]]) -> SegShape {
    SegShape::Mixed(units.iter().map(|u| u.to_vec()).collect())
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
        ev: None,
        min_units: segments.iter().sum(),
        overhang_bp: 0,
        mapq: 60,
        branch_id: "b".to_owned(),
        segments,
        far_llrs: Vec::new(),
        closes_count: false,
        crosses_literal: false,
        branch_lns: Vec::new(),
        class_fit: Vec::new(),
        units: Vec::new(),
        unique_anchor: true,
        open_end: None,
        from_seg0: anchored_left,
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
    let totals: Vec<u32> = (0..80).collect();
    let states: Vec<Vec<u32>> = candidate_states(&ev, &[true; 3], &totals, &p())
        .unwrap_or_default()
        .into_iter()
        .map(|(c, s)| {
            assert_eq!(c, s.iter().sum::<u32>());
            s
        })
        .collect();
    assert!(states.contains(&h1) && states.contains(&h2));
    assert!(states.len() <= p().segment_state_cap);
    assert_eq!(best_het(&states, &reads), (h1, h2));
}

#[test]
fn output_states_beyond_the_cap_keep_the_1d_grid() {
    // Noisy SCA8-like locus: a free segment over many totals multiplies the per-segment states.
    let mut ev = SegmentEvidence::new(2);
    for c in [10, 14, 18, 22] {
        ev.add_enclosing(&[c, 3]);
    }
    ev.add_partial(&partial(vec![2, 60], true), &p());
    let totals: Vec<u32> = (20..320).collect();
    let small = ShortModelParams {
        segment_state_cap: 100,
        ..p()
    };
    // 12 segment-0 values x 300 totals = 3600 states > cap, though each total has only 12.
    assert!(candidate_states(&ev, &[true; 2], &totals, &small).is_none());
    assert!(candidate_states(&ev, &[true; 2], &totals, &p()).is_none());
    let few = &totals[..5];
    assert!(candidate_states(&ev, &[true; 2], few, &small).is_some_and(|s| s.len() <= 100));
}

#[test]
fn partials_complete_only_their_closed_segments() {
    let mut ev = SegmentEvidence::new(3);
    ev.add_partial(&partial(vec![7, 3, 11], true), &p());
    ev.add_partial(&partial(vec![0, 2, 26], false), &p());
    assert_eq!(ev.complete[0].keys().copied().collect::<Vec<_>>(), [7]);
    assert_eq!(ev.complete[1].keys().copied().collect::<Vec<_>>(), [3]);
    assert_eq!(ev.complete[2].keys().copied().collect::<Vec<_>>(), [26]);
    // Closed segments pay stutter; the open one is bounded below by the tail's run.
    let left = partial(vec![7, 3, 11], true);
    let f_fit = partial_state_factor(&left, ("b", &[7, 3, 18], 1.0), &stutter, &p());
    let f_step = partial_state_factor(&left, ("b", &[7, 3, 10], 1.0), &stutter, &p());
    let f_open = partial_state_factor(&left, ("b", &[7, 3, 5], 1.0), &stutter, &p());
    let f_off = partial_state_factor(&left, ("b", &[8, 3, 18], 1.0), &stutter, &p());
    assert!(f_fit > f_off);
    assert!((f_step - f_fit * p().partial_step_factor).abs() < 1e-12);
    assert!((f_open - f_fit * p().short_floor_eps).abs() < 1e-12);
    // The tract bound replaces the 1-D total's: a state failing both pays the floor once.
    let eps = p().short_floor_eps;
    let f_once = partial_state_factor(&left, ("b", &[7, 3, 5], eps), &stutter, &p());
    assert!((f_once - f_fit).abs() < 1e-12);
    let other = partial_state_factor(&left, ("other", &[7, 3, 5], 1.0), &stutter, &p());
    assert!((other - 1.0).abs() < 1e-12);
    // Through a literal (RUNX2 polyQ | GAG) the closed counts weigh less than an enclosing read's.
    let through = FlankingPartialFrag {
        ev: None,
        crosses_literal: true,
        ..left.clone()
    };
    let w = p().segment_cross_weight;
    let t_off = partial_state_factor(&through, ("b", &[8, 3, 18], 1.0), &stutter, &p());
    assert!(
        (t_off - f_off.powf(w)).abs() < 1e-12,
        "{t_off} vs {f_off}^{w}"
    );
}

#[test]
fn sca8_like_open_segment_takes_the_rest_of_the_total() {
    // SCA8 sweep: CTA completes at 2 and 18, the expanded CTG only ever shows open (>= 37).
    let mut ev = SegmentEvidence::new(2);
    for _ in 0..3 {
        ev.add_partial(&partial(vec![2, 37], true), &p());
        ev.add_partial(&partial(vec![18, 22], true), &p());
        ev.add_partial(&partial(vec![7, 32], false), &p());
    }
    let states = candidate_states(&ev, &[true; 2], &[50, 53], &p()).unwrap_or_default();
    assert!(states.contains(&(50, vec![18, 32])) && states.contains(&(53, vec![2, 51])));
    assert!(states.iter().all(|(c, s)| s[0] + s[1] == *c));
    // A second open-ended segment has no single split per total: keep the 1-D grid.
    ev.add_partial(&partial(vec![30, 0], true), &p());
    assert!(candidate_states(&ev, &[true; 2], &[50, 53], &p()).is_none());
}

#[test]
fn empty_trailing_segments_are_not_contiguous() {
    // FRDA (GAA)n(GAAGGA)n and FMR1 (CGG)n(AGG)n reads complete the second segment empty.
    let mut ev = SegmentEvidence::new(2);
    for r in [[19, 0], [33, 0], [23, 1]] {
        ev.add_enclosing(&r);
    }
    let c = ev.contiguity(p().segment_min_run);
    assert!((c[0] - 1.0).abs() < 1e-12 && c[1] < p().segment_contiguity_min);
    assert!(!is_eligible(&[rep(b"GAA"), rep(b"GAAGGA")], true, &c, &p()));
}

#[test]
fn fmr1_like_interrupted_repeat_is_excluded() {
    let shapes = [mixed(&[b"CGG", b"AGG"]), rep(b"CGG")];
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

/// Repeats either side of a short literal get per-segment states (`RUNX2 (CAR)n GAG (GCD)n`,
/// `HTT (CAG)n CAACAGCCGCCA (CCG)n`, `SCA17 (CAG)n CAACAGCAA (CAG)n`, whose partials
/// `tail_anchor` places by their flank).
#[test]
fn short_literal_compound_is_eligible() {
    let all = [1.0; 3];
    let (car, gcd) = (mixed(&[b"CAA", b"CAG"]), mixed(&[b"GCA", b"GCG", b"GCT"]));
    let runx2 = [car, SegShape::Literal(3), gcd];
    assert!(is_eligible(&runx2, true, &all, &p()));
    assert!(!is_eligible(&runx2, true, &[1.0, 0.0, 0.5], &p()));
    assert!(!is_eligible(&runx2, false, &all, &p()));
    let htt = [rep(b"CAG"), SegShape::Literal(12), rep(b"CCG")];
    assert!(is_eligible(&htt, true, &[1.0, 0.0, 1.0], &p()));
    let sca17 = [rep(b"CAG"), SegShape::Literal(9), rep(b"CAG")];
    assert!(is_eligible(&sca17, true, &all, &p()));
}

/// Another member of one motif family either side of a literal (rotation, strand, interruption)
/// stays 1-D, and one such window anywhere rejects the locus.
#[test]
fn same_family_short_literal_compound_is_rejected() {
    let lit = SegShape::Literal(9);
    let all = [1.0; 5];
    for other in [rep(b"AGC"), rep(b"CTG"), mixed(&[b"CAG", b"CAA"])] {
        let shapes = [rep(b"CAG"), lit.clone(), other];
        assert!(!is_eligible(&shapes, true, &all, &p()), "{shapes:?}");
    }
    let tail_same = [rep(b"CAG"), lit.clone(), rep(b"CCG"), lit, rep(b"CGG")];
    assert!(!is_eligible(&tail_same, true, &all, &p()));
}

fn pack_locus(gene: &str) -> Result<LocusSpec, String> {
    let path = format!(
        "{}/../../packs/{gene}/pack.json",
        env!("CARGO_MANIFEST_DIR")
    );
    let json = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    crate::catalog::load_pack_json(&json, "hg38").map_err(|e| e.to_string())
}

/// Only a closed non-empty literal is crossed: FAME1 `default` ends in a zero-length `body2`
/// (pure TAAAA tails), DM2 `default` is all repeat (CAGG then CAGA); HTT's `CAACAGCCGCCA` is.
#[test]
fn only_a_closed_non_empty_literal_is_crossed() -> Result<(), String> {
    let r = p().segment_min_run;
    let fame1 = pack_locus("FAME1_SAMD12")?;
    let dm2 = pack_locus("DM2_CNBP")?;
    assert!(!partial_crosses_literal(
        &fame1,
        ("default", &[21, 0]),
        false,
        r
    ));
    assert!(!partial_crosses_literal(
        &fame1,
        ("default", &[21, 0]),
        true,
        r
    ));
    assert!(!partial_crosses_literal(
        &dm2,
        ("default", &[20, 8, 0]),
        true,
        r
    ));
    assert!(!partial_crosses_literal(
        &dm2,
        ("default", &[1, 8, 18]),
        false,
        r
    ));
    let htt = crate::catalog::parse_trgt_catalog(
        "chr4\t200\t290\tID=HD;MOTIFS=CAG,CCG;STRUC=(CAG)nCAACAGCCGCCA(CCG)n\n",
    )
    .map_err(|e| e.to_string())?
    .remove(0);
    let id = htt.branches[0].id.clone();
    assert!(partial_crosses_literal(&htt, (&id, &[20, 0, 7]), true, r));
    assert!(!partial_crosses_literal(&htt, (&id, &[20, 0, 0]), true, r));
    // A `spacer_lost` tail CAG -> CCG crosses where `default` has the literal.
    assert!(partial_crosses_literal(
        &htt,
        ("spacer_lost", &[20, 0, 7]),
        true,
        r
    ));
    Ok(())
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

/// Open risk: partial overhang counts are indexed by grammar segment, from both anchors.
#[test]
fn partial_overhang_counts_are_grammar_indexed() -> Result<(), String> {
    use crate::automaton::{DecompScratch, decompose_slice};
    let mut specs = crate::catalog::parse_trgt_catalog(
        "chr13\t200\t275\tID=SCA8;MOTIFS=CTA,CTG;STRUC=(CTA)n(CTG)n\n",
    )
    .map_err(|e| e.to_string())?;
    let locus = specs.remove(0);
    let mut sc = DecompScratch::default();
    let cases: [(&[u8], &[u8], [u32; 2]); 4] = [
        (b"CTA", b"CTG", [7, 5]),  // 5'-anchored: 7 CTA complete, CTG open
        (b"CTA", b"CTG", [3, 10]), // 3'-anchored: CTA open, 10 CTG complete
        (b"", b"CTG", [0, 12]),
        (b"CTA", b"", [6, 0]),
    ];
    for (a, b, want) in cases {
        let seq = [a.repeat(want[0] as usize), b.repeat(want[1] as usize)].concat();
        let dec = decompose_slice(&locus, &seq, None, true, &mut sc);
        assert_eq!(
            dec.segment_counts,
            want,
            "{}",
            String::from_utf8_lossy(&seq)
        );
    }
    Ok(())
}

#[test]
fn a_lone_trailing_unit_does_not_close_the_segment_before_it() {
    // DM2 5' partial ending in 4 CAGA + a clipped CA: CAGA stays open, only CAGG is complete.
    let mut ev = SegmentEvidence::new(3);
    ev.add_partial(&partial(vec![26, 4, 1], true), &p());
    ev.add_partial(&partial(vec![1, 8, 18], false), &p());
    assert_eq!(ev.complete[0].keys().copied().collect::<Vec<_>>(), [26]);
    assert!(ev.complete[1].is_empty());
    assert_eq!(ev.complete[2].keys().copied().collect::<Vec<_>>(), [18]);
    assert_eq!(ev.open_max, [0, 8, 0]);
}

#[test]
fn states_must_cover_every_coarse_allele_total() {
    // Normal-only vectors (sums 44..46) cannot stand in for an expanded coarse allele at 445.
    let states = vec![(44, vec![18, 8, 18], 140), (46, vec![18, 8, 20], 146)];
    assert!(covers_alleles(&states, &[45], (1, 0.0)));
    assert!(!covers_alleles(&states, &[45, 445], (1, 0.25)));
    assert!(!covers_alleles(&states, &[48], (1, 0.0)));
    // A coarse total 9 units off (1-D 65 vs segment 56, DM2 s2) is the same allele.
    assert!(covers_alleles(&states, &[45, 56], (1, 0.25)));
}

#[test]
fn supra_states_grow_only_the_sinks_past_the_vote_states() {
    let mut ev = SegmentEvidence::new(3);
    ev.complete[0] = BTreeMap::from([(18, 5), (19, 2)]);
    ev.complete[1] = BTreeMap::from([(8, 4)]);
    // A tie keeps the smaller count: modal [18, 8, 20], rest 46.
    ev.complete[2] = BTreeMap::from([(20, 3), (21, 3)]);
    let counted = [true; 3];
    let sinks = [0, 2];
    // top 46, tol max(1, 0.25 x 46 rounded) = 12: only totals above 58.
    let grid = (46, 10, &[40, 58, 59, 70][..]);
    let got = supra_states(&ev, (&counted, &sinks), grid, &p());
    let want = vec![
        (59, vec![31, 8, 20]),
        (59, vec![18, 8, 33]),
        (70, vec![42, 8, 20]),
        (70, vec![18, 8, 44]),
    ];
    assert_eq!(got.as_ref().map(Vec::len), Some(4));
    assert_eq!(got, Some(want));
    // Every sink would shrink below its mode (40 - 28 = 12 < 18, 40 - 26 = 14 < 20): no state.
    let shrunk = supra_states(&ev, (&counted, &sinks), (30, 10, &[40]), &p());
    assert_eq!(shrunk, Some(Vec::new()));
    // 10 vote states + 4 supra: a cap of 14 holds, 13 keeps the 1-D grid.
    let cap = |c| ShortModelParams {
        segment_state_cap: c,
        ..p()
    };
    assert!(supra_states(&ev, (&counted, &sinks), grid, &cap(14)).is_some());
    assert!(supra_states(&ev, (&counted, &sinks), grid, &cap(13)).is_none());
}

#[test]
fn an_incomplete_counted_fixed_segment_leaves_the_count_open() -> Result<(), String> {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../packs/RCPS_EIF4A3/pack.json"
    );
    let json = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    let locus = crate::catalog::load_pack_json(&json, "hg38").map_err(|e| e.to_string())?;
    let id = locus.branches[0].id.clone();
    // EIF4A3 suffix(2, counted) | body | prefix(1): a 3'-anchored tail that shows 1 suffix unit
    // has not seen the whole counted suffix, whatever the open-run threshold.
    assert!(!partial_closes_count(
        &locus,
        (&id, &[1, 6, 1]),
        (false, false),
        1
    ));
    assert!(partial_closes_count(
        &locus,
        (&id, &[2, 6, 1]),
        (false, false),
        1
    ));
    Ok(())
}

#[test]
fn only_a_multi_motif_branch_needs_a_read_split() -> Result<(), String> {
    let bed = "chr1\t200\t275\tID=SCA37;MOTIFS=AAAAT,GAAAT;STRUC=(AAAAT)n(GAAAT)n\n\
               chr6\t200\t314\tID=SCA17;MOTIFS=CAG;STRUC=(CAG)nCAACAGCAA(CAG)n\n\
               chr4\t200\t260\tID=HD;MOTIFS=CAG;STRUC=(CAG)n\n";
    let specs = crate::catalog::parse_trgt_catalog(bed).map_err(|e| e.to_string())?;
    let need: Vec<bool> = specs
        .iter()
        .map(|l| needs_read_split(&l.branches[0]))
        .collect();
    assert_eq!(need, [true, false, false]);
    Ok(())
}
