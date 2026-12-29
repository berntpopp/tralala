use super::*;
use crate::automaton::unit_viterbi_ext::myers64_2bit_dist_bounded;

#[test]
fn myers64_partial_prefix_and_suffix_match_scalar_dp() -> Result<(), Box<dyn std::error::Error>> {
    let (mut prev, mut cur) = (Vec::new(), Vec::new());
    let unit = b"GGCTCCACCGCCCCCCAGCCCACGGTGTCACCTCGGCCCCGGACACCAGGCCGGCCCCGGACGT";
    assert_eq!(unit.len(), 64);
    let p = build_peq64(unit)?;
    let full_peq = [p[0], p[1], p[2], p[3], 0];
    let query = b"CCACGGTGTCACCTCGGCCCGGACACCAGGCCGGCCCCGGCTCCACCGCCCACGTTGGCCAATT";
    let text_2bit: Vec<u8> = query
        .iter()
        .map(|&b| base_to_2bit(b).unwrap_or(4))
        .collect();
    for u_len in [1_usize, 3, 27, 60, 64] {
        let sub_u = &unit[..u_len];
        for len in 1..=query.len().min(u_len + 8) {
            let want = scalar_global_dist_buf(sub_u, &query[..len], &mut prev, &mut cur);
            // Exercise `full_peq` with shorter `u_len`, matching `relax_partial_tail`.
            let got = myers64_2bit_dist_bounded(&full_peq, u_len, &text_2bit[..len], u32::MAX);
            assert_eq!(got, want, "prefix u_len={u_len} len={len}");
            assert_eq!(
                myers64_2bit_dist_bounded(&full_peq, u_len, &text_2bit[..len], want),
                want
            );
            if want > 0 {
                assert!(
                    myers64_2bit_dist_bounded(&full_peq, u_len, &text_2bit[..len], want - 1)
                        >= want
                );
            }
        }
        let shift = unit.len() - u_len;
        let shifted = full_peq.map(|w| w >> shift);
        let tail_u = &unit[shift..];
        for len in 1..=query.len().min(u_len + 8) {
            let want = scalar_global_dist_buf(tail_u, &query[..len], &mut prev, &mut cur);
            let got = myers64_2bit_dist_bounded(&shifted, u_len, &text_2bit[..len], u32::MAX);
            assert_eq!(got, want, "suffix shift={shift} u_len={u_len} len={len}");
        }
    }
    Ok(())
}

#[test]
fn effective_edit_cap_and_myers_n_mismatch_match_exact_bounds()
-> Result<(), Box<dyn std::error::Error>> {
    assert_eq!(
        effective_edit_cap(-5.0, MIN_EDIT_SLOPE, f64::NEG_INFINITY, 12),
        12
    );
    assert_eq!(effective_edit_cap(-5.0, MIN_EDIT_SLOPE, -5.0, 12), 0);
    assert_eq!(
        effective_edit_cap(-5.0, MIN_EDIT_SLOPE, -5.0 + EDIT_OPEN_PEN, 12),
        0
    );
    for k in 1_u32..=5 {
        let min_target = -10.0 + EDIT_OPEN_PEN - f64::from(k) * MIN_EDIT_SLOPE;
        assert!(
            effective_edit_cap(-10.0, MIN_EDIT_SLOPE, min_target, 12) >= k,
            "cap must allow k={k} edits when budget == k * MIN_EDIT_SLOPE"
        );
    }
    let (mut prev, mut cur) = (Vec::new(), Vec::new());
    let unit = b"CAGCTG";
    let p = build_peq64(unit)?;
    let peq = [p[0], p[1], p[2], p[3], 0];
    let noisy = b"CANGTN";
    let codes: Vec<u8> = noisy
        .iter()
        .map(|&b| base_to_2bit(b).unwrap_or(4))
        .collect();
    assert_eq!(
        myers64_2bit_dist_bounded(&peq, unit.len(), &codes, u32::MAX),
        scalar_global_dist_buf(unit, noisy, &mut prev, &mut cur)
    );
    Ok(())
}

#[test]
fn sweep_unit_myers64_skips_dominated_and_keeps_strict_improvement()
-> Result<(), Box<dyn std::error::Error>> {
    let unit = b"ACGTTGCATGACCTAG";
    let u_len = unit.len();
    let p = build_peq64(unit)?;
    let mut sc = UnitViterbiScratch {
        peqs: vec![[p[0], p[1], p[2], p[3], 0]],
        peq_exact: vec![true],
        slice_2bit: unit.iter().map(|&b| base_to_2bit(b).unwrap_or(4)).collect(),
        qual_prefix_match: vec![0.0; u_len + 1],
        qual_prefix_err: vec![0.0; u_len + 1],
        rep_scores: vec![f64::NEG_INFINITY; u_len + 1],
        rep_bp: vec![
            UnitBp {
                prev_pos: 0,
                prev_unit: FIRST_UNIT_SENTINEL,
                edits: 0,
            };
            u_len + 1
        ],
        ..UnitViterbiScratch::default()
    };
    let bounds = (u_len, u_len, u_len, 6);
    let (best, slope) = load_span_ln(0, (u_len, u_len), &mut sc);
    sweep_unit_myers64((0, 0, 1, 3), bounds, (-5.0, best, slope), unit, &mut sc);
    assert_eq!(sc.rep_scores[u_len].to_bits(), (-5.0_f64).to_bits());
    assert_eq!(sc.rep_bp[u_len].prev_unit, 3);
    // Equal or worse `pre_ln <= existing rep_scores` must not overwrite existing backpointer.
    sweep_unit_myers64((0, 0, 1, 9), bounds, (-5.0, best, slope), unit, &mut sc);
    assert_eq!(sc.rep_bp[u_len].prev_unit, 3);
    // Strictly better `pre_ln` replaces the backpointer.
    sweep_unit_myers64((0, 0, 1, 7), bounds, (-4.0, best, slope), unit, &mut sc);
    assert_eq!(sc.rep_bp[u_len].prev_unit, 7);
    Ok(())
}

fn shared_affix_branch(u0: &[u8], u1: &[u8], lower_for_scalar: bool) -> ClassBranch {
    use crate::catalog::SegmentLengthPrior;
    let (mut s0, mut s1) = (u0.to_vec(), u1.to_vec());
    if lower_for_scalar {
        // Lowercase triggers `peq_exact = false` so partial ends take the scalar DP path.
        s0.make_ascii_lowercase();
        s1.make_ascii_lowercase();
    }
    ClassBranch {
        id: "B".to_owned(),
        label: None,
        ln_prior: 0.0,
        counted_mask: vec![true],
        merged_ids: Vec::new(),
        opt_in: false,
        segments: vec![CompiledSegment::Repeat {
            id: "R".to_owned(),
            units: vec![
                UnitDef {
                    symbol: "A".to_owned(),
                    seq: s0,
                    motif_idx: 0,
                },
                UnitDef {
                    symbol: "B".to_owned(),
                    seq: s1,
                    motif_idx: 0,
                },
            ],
            start_ln: vec![-2.0, -0.1],
            trans_ln_sparse: vec![vec![(0, -0.5), (1, -1.5)], vec![(0, -0.2), (1, -0.8)]],
            trans_floor_ln: -5.0,
            end_states: vec![0, 1],
            length_prior: SegmentLengthPrior::Uniform { min: 0, max: 100 },
        }],
    }
}

#[test]
fn partial_unit_shortcuts_match_scalar_dp_on_shared_affix_units()
-> Result<(), Box<dyn std::error::Error>> {
    use crate::rng::RngStream;

    // Two 20 bp units sharing both a 10 bp prefix and an 8 bp suffix (middle differs).
    let u0 = b"ACGTTGCATGAAAAAGTCAG";
    let u1 = b"ACGTTGCATGCCCCCGTCAG";
    let fast_b = shared_affix_branch(u0, u1, false);
    let scalar_b = shared_affix_branch(u0, u1, true);
    let mut rng = RngStream::new(42, "partial-unit-parity");
    let (mut sc_fast, mut sc_scalar) =
        (UnitViterbiScratch::default(), UnitViterbiScratch::default());
    for case in 0..24_usize {
        let mut seq = Vec::new();
        let pre = 1 + usize::try_from(rng.below(19))?;
        seq.extend_from_slice(&u1[20 - pre..]);
        let reps = 1 + usize::try_from(rng.below(3))?;
        for r in 0..reps {
            seq.extend_from_slice(if (case + r).is_multiple_of(2) { u0 } else { u1 });
        }
        let suf = 1 + usize::try_from(rng.below(19))?;
        seq.extend_from_slice(&u0[..suf]);
        for _ in 0..rng.below(3) {
            let idx = usize::try_from(rng.below(u64::try_from(seq.len())?))?;
            seq[idx] = b"ACGT"[usize::try_from(rng.below(4))?];
        }
        let mut seq_lower = seq.clone();
        seq_lower.make_ascii_lowercase();
        let view_f = PackSliceView {
            seq: &seq,
            quals: None,
        };
        let view_s = PackSliceView {
            seq: &seq_lower,
            quals: None,
        };
        let rf = run_unit_viterbi(&fast_b, view_f, 1, (false, true, 2), &mut sc_fast)
            .ok_or("fast path returned None")?;
        let rs = run_unit_viterbi(&scalar_b, view_s, 1, (false, true, 2), &mut sc_scalar)
            .ok_or("scalar path returned None")?;
        assert!(
            (rf.ln_likelihood - rs.ln_likelihood).abs() < 1e-12,
            "case {case}: fast={} scalar={}",
            rf.ln_likelihood,
            rs.ln_likelihood
        );
        assert_eq!(rf.unit_chain, rs.unit_chain, "case {case} unit_chain");
    }
    Ok(())
}

/// Errors inside the partial unit a read starts in are edits, as those in its trailing partial
/// unit are: the same three substitutions cost the same purity at either end.
#[test]
fn leading_partial_unit_edits_are_counted() -> Result<(), Box<dyn std::error::Error>> {
    let u0 = b"ACGTTGCATGAAAAAGTCAG";
    let b = shared_affix_branch(u0, b"ACGTTGCATGCCCCCGTCAG", false);
    let units = u0.repeat(3);
    let edits = |s: &[u8]| {
        let view = PackSliceView {
            seq: s,
            quals: None,
        };
        let sc = &mut UnitViterbiScratch::default();
        run_unit_viterbi(&b, view, 1, (false, true, 2), sc).map(|r| r.total_edits)
    };
    // `AAAAGTCAG` and `ACGTTGCAT` with three substitutions each.
    let (head, tail) = (b"ATAACTCTG".as_slice(), b"AGGTAGCTT".as_slice());
    assert_eq!(edits(&[head, &units].concat()).ok_or("head")?, 3);
    assert_eq!(edits(&[units.as_slice(), tail].concat()).ok_or("tail")?, 3);
    assert_eq!(edits(&[b"AAAAGTCAG", units.as_slice()].concat()), Some(0));
    // The seed also starts a path behind another segment.
    let mut two = b.clone();
    two.segments.insert(
        0,
        CompiledSegment::Fixed {
            id: "F".to_owned(),
            seq: b"GGGCCCGGGCCCGGGCCC".to_vec(),
            counted_units: 0,
        },
    );
    two.counted_mask.insert(0, false);
    let slice = [head, &units].concat();
    let view = PackSliceView {
        seq: &slice,
        quals: None,
    };
    let sc = &mut UnitViterbiScratch::default();
    let raw = run_unit_viterbi(&two, view, 1, (false, true, 2), sc).ok_or("two")?;
    assert_eq!(raw.total_edits, 3);
    Ok(())
}

/// A partial read on units over 64 bp (no bit masks) takes the scalar path; it used to shift
/// the empty masks by 64 or more, a panic in debug builds.
#[test]
fn partial_read_on_units_over_64_bp_decodes() -> Result<(), Box<dyn std::error::Error>> {
    let u0: Vec<u8> = b"ACGTTGCATGAAAAAGTCAG".repeat(4);
    let u1: Vec<u8> = b"ACGTTGCATGCCCCCGTCAG".repeat(4);
    let b = shared_affix_branch(&u0, &u1, false);
    let slice = [&u0[4..], &u1, &u0[..30]].concat();
    let view = PackSliceView {
        seq: &slice,
        quals: None,
    };
    let sc = &mut UnitViterbiScratch::default();
    let raw = run_unit_viterbi(&b, view, 1, (false, true, 2), sc).ok_or("no path")?;
    assert_eq!((raw.total_edits, raw.segment_counts), (0, vec![1]));
    Ok(())
}

/// Regression (#11c): `unit_viterbi` `Array` segments with `|u| > 12 bp` must populate
/// `motif_counts`, `unit_chain`, and `unit_spans`.
#[test]
fn array_segment_populates_mc_chain_and_spans() -> Result<(), Box<dyn std::error::Error>> {
    let u0 = b"ACGTTGCATGAAAAAGTCAG".to_vec();
    let u1 = b"ACGTTGCATGCCCCCGTCAG".to_vec();
    let arr = ClassBranch {
        id: "A".to_owned(),
        label: None,
        ln_prior: 0.0,
        counted_mask: vec![true],
        merged_ids: Vec::new(),
        opt_in: false,
        segments: vec![CompiledSegment::Array {
            id: "arr".to_owned(),
            unit_indices: vec![0, 1, 0],
            units: vec![
                UnitDef {
                    symbol: "U0".to_owned(),
                    seq: u0.clone(),
                    motif_idx: 0,
                },
                UnitDef {
                    symbol: "U1".to_owned(),
                    seq: u1.clone(),
                    motif_idx: 1,
                },
            ],
        }],
    };
    let slice = [u0.as_slice(), &u1, &u0].concat();
    let mut sc = UnitViterbiScratch::default();
    let raw = run_unit_viterbi(
        &arr,
        PackSliceView {
            seq: &slice,
            quals: None,
        },
        2,
        (false, false, 2),
        &mut sc,
    )
    .ok_or("no path")?;
    assert_eq!(raw.segment_counts, vec![3]);
    assert_eq!(raw.motif_counts, vec![2, 1]);
    assert_eq!(raw.unit_chain, vec![0, 1, 0]);
    assert_eq!(raw.unit_spans.len(), 3);
    assert_eq!(
        (raw.unit_spans[0].start_byte, raw.unit_spans[0].end_byte),
        (0, 20)
    );
    assert_eq!(
        (raw.unit_spans[1].start_byte, raw.unit_spans[1].end_byte),
        (20, 40)
    );
    assert_eq!(
        (raw.unit_spans[2].start_byte, raw.unit_spans[2].end_byte),
        (40, 60)
    );
    Ok(())
}

/// Regression (#11c): 0-bp slices in `unit_viterbi` must pay mandatory `Fixed` deletion costs.
#[test]
fn empty_slice_in_unit_viterbi_pays_fixed_cost() -> Result<(), Box<dyn std::error::Error>> {
    let fixed_branch = ClassBranch {
        id: "F".to_owned(),
        label: None,
        ln_prior: 0.0,
        counted_mask: vec![false],
        merged_ids: Vec::new(),
        opt_in: false,
        segments: vec![CompiledSegment::Fixed {
            id: "sp".to_owned(),
            seq: b"ACGTTGCATGAAAAAGTCAG".to_vec(),
            counted_units: 0,
        }],
    };
    let mut sc = UnitViterbiScratch::default();
    let empty = run_unit_viterbi(
        &fixed_branch,
        PackSliceView {
            seq: b"",
            quals: None,
        },
        1,
        (false, false, 2),
        &mut sc,
    )
    .ok_or("no empty path")?;
    assert!(
        empty.ln_likelihood < -100.0,
        "expected fixed spacer deletion penalty, got {}",
        empty.ln_likelihood
    );
    assert_eq!(empty.total_edits, 20);
    Ok(())
}
