//! Base-level DP: deletion runs across a unit boundary (#34) and parity with an exact Viterbi.

use super::*;
use crate::catalog::{SegmentLengthPrior, UnitDef};
use crate::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn repeat(units: &[&[u8]], trans: Vec<Vec<(u16, f64)>>, floor_ln: f64) -> CompiledSegment {
    let n = units.len();
    CompiledSegment::Repeat {
        id: "R".to_owned(),
        units: (units.iter().enumerate())
            .map(|(i, u)| UnitDef {
                symbol: format!("U{i}"),
                seq: u.to_vec(),
                motif_idx: u16::try_from(i).unwrap_or(0),
            })
            .collect(),
        start_ln: vec![-0.5; n],
        trans_ln_sparse: trans,
        trans_floor_ln: floor_ln,
        end_states: Vec::new(),
        length_prior: SegmentLengthPrior::Uniform { min: 0, max: 1000 },
    }
}

fn branch(segments: Vec<CompiledSegment>) -> ClassBranch {
    ClassBranch {
        id: "B".to_owned(),
        label: None,
        ln_prior: 0.0,
        counted_mask: vec![true; segments.len()],
        merged_ids: Vec::new(),
        opt_in: false,
        segments,
    }
}

fn decode(b: &ClassBranch, seq: &[u8], sc: &mut BaseDpScratch) -> Option<RawDpPath> {
    let view = PackSliceView { seq, quals: None };
    run_base_dp(b, view, 4, (false, false), sc)
}

/// #34: the trailing `A` of one `ACGTA` and the leading `A` of the next are one deletion run
/// across the unit boundary: two units and two edits, not one unit and three insertions.
#[test]
fn deletion_run_crosses_the_unit_boundary() -> TestResult {
    let b = branch(vec![repeat(&[b"ACGTA"], vec![vec![(0, 0.0)]], -5.0)]);
    let mut sc = BaseDpScratch::default();
    let raw = decode(&b, b"ACGTCGTA", &mut sc).ok_or("no path")?;
    assert_eq!((raw.segment_counts, raw.total_edits), (vec![2], 2));
    Ok(())
}

/// #34: a unit the path must cross but no base of the read supports is not counted.
#[test]
fn unit_deleted_from_end_to_end_is_not_counted() -> TestResult {
    let seg = CompiledSegment::Array {
        id: "A".to_owned(),
        unit_indices: vec![0, 1, 0],
        units: vec![
            UnitDef {
                symbol: "X".to_owned(),
                seq: b"ACGTAC".to_vec(),
                motif_idx: 0,
            },
            UnitDef {
                symbol: "Y".to_owned(),
                seq: b"GG".to_vec(),
                motif_idx: 1,
            },
        ],
    };
    let mut sc = BaseDpScratch::default();
    let raw = decode(&branch(vec![seg]), b"ACGTACACGTAC", &mut sc).ok_or("no path")?;
    assert_eq!((raw.segment_counts, raw.total_edits), (vec![2], 2));
    assert_eq!(raw.unit_chain, vec![0, 0]);
    Ok(())
}

/// Entry score of every state from a column's `scores`, straight from the graph's edges.
fn exact_entries(
    b: &ClassBranch,
    sc: &BaseDpScratch,
    scores: &[f64],
    lead: f64,
) -> (Vec<f64>, f64) {
    let g = &sc.graph;
    let mut bnd = vec![lead];
    for (s, meta) in g.seg_meta.iter().enumerate() {
        let skip = meta.bypass_ln.map_or(f64::NEG_INFINITY, |x| bnd[s] + x);
        let exits = g.exit_edges[meta.exits.clone()].iter();
        bnd.push(exits.fold(skip, |m, &(l, x)| m.max(scores[usize::from(l)] + x)));
    }
    let mut ent: Vec<f64> = (0..scores.len())
        .map(|i| {
            if g.states[i].is_first {
                f64::NEG_INFINITY
            } else {
                scores[i - 1]
            }
        })
        .collect();
    for (s, meta) in g.seg_meta.iter().enumerate() {
        for &(f, x) in &g.entry_edges[meta.entries.clone()] {
            ent[usize::from(f)] = ent[usize::from(f)].max(bnd[s] + x);
        }
        let (
            Some(rw),
            CompiledSegment::Repeat {
                trans_ln_sparse, ..
            },
        ) = (&meta.repeat_wrap, &b.segments[s])
        else {
            continue;
        };
        let first = &g.repeat_first_states[rw.units.clone()];
        let last = &g.repeat_last_states[rw.units.clone()];
        for (&l, row) in last.iter().zip(trans_ln_sparse) {
            for (v, &f) in first.iter().enumerate() {
                let ln = (row.iter().filter(|t| usize::from(t.0) == v))
                    .fold(rw.floor_ln, |m, t| m.max(t.1));
                let e = &mut ent[usize::from(f)];
                *e = e.max(scores[usize::from(l)] + ln);
            }
        }
    }
    (ent, bnd[b.segments.len()])
}

/// Deletions to a fixpoint: every state from every entry, until nothing improves.
fn exact_deletions(b: &ClassBranch, sc: &BaseDpScratch, v: &mut [f64], (lead, odd): (f64, f64)) {
    loop {
        let (ent, _) = exact_entries(b, sc, v, lead);
        let mut changed = false;
        for (i, st) in sc.graph.states.iter().enumerate() {
            let cand = ent[i] + if st.odd_base { odd } else { LN_DEL };
            if cand > v[i] {
                (v[i], changed) = (cand, true);
            }
        }
        if !changed {
            return;
        }
    }
}

/// Best path score by brute force over the graph `run_base_dp` left in `sc`.
fn exact_ln(b: &ClassBranch, seq: &[u8], quals: &[u8], partial: bool, sc: &BaseDpScratch) -> f64 {
    let n_st = sc.graph.states.len();
    let mut v = vec![f64::NEG_INFINITY; n_st];
    exact_deletions(b, sc, &mut v, (0.0, LN_DEL));
    let mut lead = 0.0;
    for (col, (&base, &q)) in seq.iter().zip(quals).enumerate() {
        let (mut ent, _) = exact_entries(b, sc, &v, lead);
        if col == 0 && partial {
            for e in &mut ent {
                *e = e.max(-0.25);
            }
        }
        let (ln_m, ln_mm) = qual_emission_ln(q);
        for (i, st) in sc.graph.states.iter().enumerate() {
            let emit = if st.expected_base == base {
                ln_m
            } else {
                ln_mm
            };
            v[i] = (ent[i] + emit).max(v[i] + LN_INS);
        }
        let odd = if sc.del_at_mismatch {
            LN_DEL.min(ln_mm)
        } else {
            LN_DEL
        };
        exact_deletions(b, sc, &mut v, (f64::NEG_INFINITY, odd));
        lead += LN_INS;
    }
    let (_, end) = exact_entries(b, sc, &v, lead);
    if partial {
        v.iter().copied().fold(end, f64::max)
    } else {
        end
    }
}

fn random_seq(rng: &mut RngStream, len: u64) -> Vec<u8> {
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

fn random_branch(rng: &mut RngStream) -> (ClassBranch, Vec<Vec<u8>>) {
    let mut segments = Vec::new();
    let mut parts = Vec::new();
    for s in 0..=rng.below(3) {
        let len = 1 + rng.below(6);
        if s == 1 && rng.below(2) == 0 {
            let seq = random_seq(rng, len);
            parts.push(seq.clone());
            segments.push(CompiledSegment::Fixed {
                id: "F".to_owned(),
                seq,
                counted_units: 1,
            });
            continue;
        }
        let units: Vec<Vec<u8>> = (0..=rng.below(3))
            .map(|_| {
                let l = 1 + rng.below(6);
                random_seq(rng, l)
            })
            .collect();
        let n = u16::try_from(units.len()).unwrap_or(1);
        let trans = (0..n)
            .map(|u| vec![(u, -0.3), ((u + 1) % n, -1.4)])
            .collect();
        let refs: Vec<&[u8]> = units.iter().map(Vec::as_slice).collect();
        segments.push(repeat(&refs, trans, -5.0));
        for _ in 0..=rng.below(5) {
            let pick = usize::try_from(rng.below(u64::from(n))).unwrap_or(0);
            parts.push(units[pick].clone());
        }
    }
    (branch(segments), parts)
}

/// #34: on random branches and reads the DP's score is the exact optimum over its own graph;
/// before, 1 case in 5,000 missed it because a deletion run stopped at a unit boundary.
#[test]
fn score_equals_an_exact_viterbi_on_random_branches() -> TestResult {
    let mut rng = RngStream::new(34, "base-dp-exact");
    let mut sc = BaseDpScratch::default();
    for case in 0..6_000 {
        let (b, parts) = random_branch(&mut rng);
        let mut seq = Vec::new();
        for &c in &parts.concat() {
            match rng.below(12) {
                0 => {}
                1 => seq.extend_from_slice(&[c, b"ACGT"[usize::try_from(rng.below(4))?]]),
                2 => seq.push(b"ACGT"[usize::try_from(rng.below(4))?]),
                _ => seq.push(c),
            }
        }
        if seq.is_empty() {
            continue;
        }
        let quals: Vec<u8> = (0..seq.len())
            .map(|_| u8::try_from(2 + rng.below(39)).unwrap_or(30))
            .collect();
        let partial = rng.below(2) == 0;
        sc.del_at_mismatch = rng.below(2) == 0;
        let view = PackSliceView {
            seq: &seq,
            quals: Some(&quals),
        };
        let raw = run_base_dp(&b, view, 4, (false, partial), &mut sc).ok_or("no path")?;
        let want = exact_ln(&b, &seq, &quals, partial, &sc);
        assert!(
            (raw.ln_likelihood - want).abs() < 1e-9,
            "case {case}: {} vs exact {want}",
            raw.ln_likelihood
        );
        let ends = raw.unit_spans.iter().map(|s| (s.start_byte, s.end_byte));
        assert!(ends.clone().all(|(a, z)| a < z), "case {case}: empty unit");
        assert!(
            ends.clone().zip(ends.skip(1)).all(|(a, z)| a.1 <= z.0),
            "case {case}: units overlap"
        );
    }
    Ok(())
}

/// Regression (#11c): a 0-bp repeat slice must still pay mandatory `Fixed` spacer deletion costs
/// rather than returning `ln_likelihood == 0.0`.
#[test]
fn empty_slice_pays_mandatory_fixed_spacer_cost() -> TestResult {
    let b = branch(vec![
        repeat(&[b"CAG"], vec![vec![(0, 0.0)]], -5.0),
        CompiledSegment::Fixed {
            id: "F".to_owned(),
            seq: b"CAACAGCCGCCA".to_vec(),
            counted_units: 0,
        },
        repeat(&[b"CCG"], vec![vec![(0, 0.0)]], -5.0),
    ]);
    let mut sc = BaseDpScratch::default();
    let raw = decode(&b, b"", &mut sc).ok_or("no path")?;
    assert!(
        raw.ln_likelihood < -60.0,
        "expected fixed spacer deletion penalty, got {}",
        raw.ln_likelihood
    );
    assert_eq!(raw.total_edits, 12);
    assert_eq!(raw.segment_counts, vec![0, 0, 0]);
    Ok(())
}

/// #14: a 70 kb `Fixed` spacer (`n_st > u16::MAX`) must return `None` from `run_base_dp` without
/// `u16` index wrap or `bp_grid` allocation, and `decompose_slice` must route it to
/// `run_unit_viterbi` with the exact `(CAG)n` count.
#[test]
fn spacer_over_u16_sentinel_returns_none_and_routes_to_unit_viterbi() -> TestResult {
    use crate::automaton::{DecompScratch, decompose_slice};
    use crate::catalog::parse_trgt_catalog;

    let mut b = branch(vec![
        repeat(&[b"CAG"], vec![vec![(0, 0.0)]], -5.0),
        CompiledSegment::Fixed {
            id: "SPACER".to_owned(),
            seq: vec![b'A'; 70_000],
            counted_units: 0,
        },
    ]);
    b.counted_mask = vec![true, false];
    let slice = b"CAG".repeat(12);
    let mut sc = BaseDpScratch::default();
    let direct = run_base_dp(
        &b,
        PackSliceView {
            seq: &slice,
            quals: None,
        },
        1,
        (false, true),
        &mut sc,
    );
    assert!(direct.is_none(), "n_st > u16::MAX must return None");
    assert_eq!(sc.bp_grid.capacity(), 0);

    let mut locus =
        parse_trgt_catalog("chr1\t2000\t2036\tID=BIG_SPACER;MOTIFS=CAG;STRUC=(CAG)n\n")?.remove(0);
    locus.branches = vec![b];
    let mut dsc = DecompScratch::new();
    let res = decompose_slice(&locus, &slice, None, true, &mut dsc);
    assert_eq!(res.repcn, 12);
    assert_eq!(res.segment_counts, vec![12, 0]);
    Ok(())
}

/// #14: a 2 kb reference gap on a 30 kb read exceeds `MAX_BP_CELLS` (`4 << 20`, 16 MiB/thread)
/// and must return `None` before allocating `bp_grid`.
#[test]
fn large_gap_times_long_read_keeps_bp_grid_unallocated() {
    assert!(size_of::<BpCell>() <= 4);
    let b = branch(vec![
        repeat(&[b"CAG"], vec![vec![(0, 0.0)]], -5.0),
        CompiledSegment::ReferenceGap {
            id: "GAP2K".to_owned(),
            start0: 0,
            end: 2_000,
            resolved_seq: vec![b'A'; 2_000],
        },
    ]);
    let long_read = vec![b'C'; 30_000];
    let mut sc = BaseDpScratch::default();
    let direct = run_base_dp(
        &b,
        PackSliceView {
            seq: &long_read,
            quals: None,
        },
        1,
        (false, false),
        &mut sc,
    );
    assert!(direct.is_none());
    assert_eq!(sc.bp_grid.capacity(), 0);
}

/// #14: `UnitViterbiScratch` pools `saved_rep_bps` across reads on multi-segment VNTRs (*MUC1*
/// style 60 bp units) without reallocating, and stays clean when switching to a 1-segment branch.
#[test]
fn unit_viterbi_scratch_retains_rep_bp_capacity_across_multi_segment_reads() -> TestResult {
    use crate::automaton::unit_viterbi::{UnitViterbiScratch, run_unit_viterbi};

    let u0 = b"GGCTCCACCGCCCCCCAGCCCACGGTGTCACCTCGGCCCCGGACACCAGGCCGGCCCCGG";
    let u1 = b"GGCTCCACCGCCCCCCAGCCCACGGTGTCACCTCGGCCCCGGACACCAGGCCGGCCCCGA";
    let (lead, tail) = (b"ACGTACGTACGT", b"TGCATGCATGCA");
    let rep = || {
        repeat(
            &[u0, u1],
            vec![vec![(0, -0.3), (1, -1.2)], vec![(0, -1.2), (1, -0.3)]],
            -5.0,
        )
    };
    let fixed = |id: &str, s: &[u8]| CompiledSegment::Fixed {
        id: id.to_owned(),
        seq: s.to_vec(),
        counted_units: 0,
    };
    let multi = branch(vec![fixed("L", lead), rep(), fixed("R", tail)]);
    let mut sc = UnitViterbiScratch::default();
    let run = |b: &ClassBranch, seq: &[u8], sc: &mut UnitViterbiScratch| {
        run_unit_viterbi(
            b,
            PackSliceView { seq, quals: None },
            2,
            (false, false, 4),
            sc,
        )
    };
    let r1 = [lead.as_slice(), u0, u1, u0, u1, tail].concat();
    let r2 = [lead.as_slice(), u1, u0, u1, u0, tail].concat();
    assert_eq!(
        run(&multi, &r1, &mut sc).ok_or("r1")?.unit_chain,
        vec![0, 1, 0, 1]
    );
    let buf1 = sc.saved_rep_bps[1].as_ref().ok_or("missing pooled bp")?;
    let (cap1, ptr1) = (buf1.capacity(), buf1.as_ptr());
    assert!(cap1 >= (r1.len() + 1) * 2);

    assert_eq!(
        run(&multi, &r2, &mut sc).ok_or("r2")?.unit_chain,
        vec![1, 0, 1, 0]
    );
    let buf2 = sc.saved_rep_bps[1].as_ref().ok_or("missing pooled bp 2")?;
    assert_eq!((buf2.capacity(), buf2.as_ptr()), (cap1, ptr1));

    // Switching to a 1-segment branch on the same scratch must never read stale state.
    let single = branch(vec![rep()]);
    let r3 = [u0.as_slice(), u1].concat();
    assert_eq!(
        run(&single, &r3, &mut sc).ok_or("r3")?.unit_chain,
        vec![0, 1]
    );
    Ok(())
}
