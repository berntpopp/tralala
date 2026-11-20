//! Flank-anchored partial tails placed at their anchored end of the grammar.
//!
//! The partial decomposition leaves both tail ends free, so a pure `CAG` tail read from the 3'
//! flank of `SCA17 (CAG)n CAACAGCAA (CAG)n` ties between the two `CAG` segments and lands in the
//! first (`[23, 0, 0]`). A tail joins its flank, so no non-empty literal can sit between the
//! anchored grammar end and the tail: the run belongs to the same-unit segment on that side.
//! Misplaced, it votes the last segment empty and bounds the wrong one.

use std::ops::Range;

use crate::catalog::types::CompiledSegment;
use crate::genotype::fragment::FlankingPartialFrag;
use crate::genotype::params::ShortModelParams;
use crate::genotype::segment_states::closed_segments;

fn unit_seqs(seg: &CompiledSegment) -> Option<Vec<&[u8]>> {
    match seg {
        CompiledSegment::Repeat { units, .. } => {
            Some(units.iter().map(|u| u.seq.as_slice()).collect())
        }
        _ => None,
    }
}

fn blocks(seg: &CompiledSegment) -> bool {
    match seg {
        CompiledSegment::Fixed { seq, .. } => !seq.is_empty(),
        CompiledSegment::Repeat { .. } => false,
        _ => true,
    }
}

/// Moves a tail's single-segment run to the same-unit repeat segment at its anchored end
/// (`from_seg0`: segment 0) when a non-empty literal separates it from that end.
pub(crate) fn anchor_tail_counts(segs: &[CompiledSegment], counts: &mut [u32], from_seg0: bool) {
    if segs.len() != counts.len() {
        return;
    }
    let order: Vec<usize> = if from_seg0 {
        (0..segs.len()).collect()
    } else {
        (0..segs.len()).rev().collect()
    };
    let Some(pos) = order.iter().position(|&i| counts[i] > 0) else {
        return;
    };
    let k = order[pos];
    let lone = counts.iter().enumerate().all(|(i, &c)| i == k || c == 0);
    if !lone || !order[..pos].iter().any(|&i| blocks(&segs[i])) {
        return;
    }
    let want = unit_seqs(&segs[k]);
    let edge = order[..pos]
        .iter()
        .copied()
        .find(|&i| want.is_some() && unit_seqs(&segs[i]) == want);
    if let Some(e) = edge {
        counts[e] = counts[k];
        counts[k] = 0;
    }
}

fn motifs(seg: &CompiledSegment) -> Vec<u16> {
    match seg {
        CompiledSegment::Repeat { units, .. } | CompiledSegment::Array { units, .. } => {
            units.iter().map(|u| u.motif_idx).collect()
        }
        _ => Vec::new(),
    }
}

/// Folds a tail's open-end run back into the closed segment before it when the run's outermost
/// unit is of that segment's motif and not its own: the grammar cannot return to an earlier
/// segment, so DM2 `(CAGG)9 CAGA CAGG` decodes `[9, 2, 0]`, an interruption, not a `CAGA`
/// tract closing `CAGG` at 9 (`chain`: the decomposition's per-unit motifs in pack order).
pub(crate) fn fold_interrupted_open_run(
    segs: &[CompiledSegment],
    (counts, chain): (&mut [u32], &[u16]),
    (from_seg0, min_run): (bool, u32),
) {
    let (_, Some(j)) = closed_segments(counts, from_seg0, min_run) else {
        return;
    };
    let near = |i: &usize| counts[*i] > 0;
    let k = if from_seg0 {
        (0..j).rev().find(near)
    } else {
        (j + 1..counts.len()).find(near)
    };
    // Only repeat segments decode units into the chain.
    let at: usize = (0..j)
        .filter(|&i| segs.get(i).is_some_and(|s| !motifs(s).is_empty()))
        .map(|i| counts[i] as usize)
        .sum();
    let run = chain.get(at..at + counts[j] as usize);
    let (Some(k), Some(run), true) = (k, run, segs.len() == counts.len()) else {
        return;
    };
    let (own, prev) = (motifs(&segs[j]), motifs(&segs[k]));
    // The closed motif must resume at the open end: `CAGG CAGA (CAGG)11` read outward from a
    // closed `CAGA` is an open `CAGG` run with one interruption, not `CAGA` units.
    let outer = if from_seg0 { run.last() } else { run.first() };
    if outer.is_some_and(|m| prev.contains(m) && !own.contains(m)) {
        counts[k] += counts[j];
        counts[j] = 0;
    }
}

fn seg_bp(seg: &CompiledSegment, count: u32) -> usize {
    match seg {
        CompiledSegment::Repeat { units, .. } => {
            units.first().map_or(0, |u| u.seq.len()) * count as usize
        }
        CompiledSegment::Fixed { seq, .. } => seq.len(),
        _ => 0,
    }
}

/// Whether a tail closes a literal between two same-unit repeats (`SCA17 CAACAGCAA`) that its
/// bases do not show exactly where the counts put it: the 5' `CAACAACAA` read as the literal
/// votes a first tract of 3. Such a tail cannot tell the tracts apart and must not vote.
pub(crate) fn literal_ambiguous(
    segs: &[CompiledSegment],
    (counts, tail): (&[u32], &[u8]),
    (from_seg0, min_run): (bool, u32),
) -> bool {
    if segs.len() != counts.len() {
        return false;
    }
    let (done, _) = closed_segments(counts, from_seg0, min_run);
    let bp = |r: Range<usize>| -> usize { r.map(|i| seg_bp(&segs[i], counts[i])).sum() };
    (1..segs.len().saturating_sub(1)).any(|i| {
        let CompiledSegment::Fixed { seq, .. } = &segs[i] else {
            return false;
        };
        let same =
            unit_seqs(&segs[i - 1]).is_some() && unit_seqs(&segs[i - 1]) == unit_seqs(&segs[i + 1]);
        if seq.is_empty() || !same || !done.contains(&i) {
            return false;
        }
        let at = if from_seg0 {
            Some(bp(0..i))
        } else {
            tail.len().checked_sub(bp(i + 1..segs.len()) + seq.len())
        };
        at.and_then(|a| tail.get(a..a + seq.len())) != Some(seq.as_slice())
    })
}

/// Whether a tail runs on past its open repeat into the flank-side literal beside it where the
/// counts put it, give or take less than one unit (a flank-side junction base read into the tail:
/// a `SNP` at the flank's last base), by `min_bp` bases past the literal's start the repeat also
/// explains ([`repeat_prefix`]), `tail` in pack orientation: the literal then closes the repeat
/// like a flank. `DBQD2_XYLT1`'s 163 bp `tail` literal keeps its 3' flank out of short-read
/// reach; reads through the body into it show the count (ws-16). An interior literal is closed
/// by the segment after it, as before; a counted one (`SCA3_ATXN3` `prefix`) only when read whole.
/// The window must occur once in the tail.
pub(crate) fn reads_into_literal(
    segs: &[CompiledSegment],
    (counts, tail): (&[u32], &[u8]),
    (from_seg0, min_run, min_bp): (bool, u32, usize),
) -> bool {
    let (true, (_, Some(j))) = (
        segs.len() == counts.len(),
        closed_segments(counts, from_seg0, min_run),
    ) else {
        return false;
    };
    let next = if from_seg0 {
        j.checked_add(1)
    } else {
        j.checked_sub(1)
    };
    let edge = next.filter(|&k| k == 0 || k + 1 == segs.len());
    // A literal the count includes, read in part, adds 0 of its units: it closes nothing.
    let (
        Some(CompiledSegment::Fixed {
            seq,
            counted_units: 0,
            ..
        }),
        Some(units),
    ) = (edge.and_then(|k| segs.get(k)), unit_seqs(&segs[j]))
    else {
        return false;
    };
    let n = min_bp.max(1) + repeat_prefix(seq, &units, from_seg0);
    let bp = |r: Range<usize>| -> usize { r.map(|i| seg_bp(&segs[i], counts[i])).sum() };
    let (at, want) = if from_seg0 {
        (Some(bp(0..j + 1)), seq.get(..n))
    } else {
        let end = tail.len().checked_sub(bp(j..segs.len()));
        (
            end.and_then(|e| e.checked_sub(n)),
            seq.len().checked_sub(n).and_then(|s| seq.get(s..)),
        )
    };
    let slack = seg_bp(&segs[j], 1).saturating_sub(1);
    let near = at.map_or(0..0, |a| a.saturating_sub(slack)..a + slack + 1);
    // The window must place the repeat end once: a periodic literal (`TBC1D7` `(CCGCTG)3`) fits
    // a run decoded at the wrong count at some offset.
    let once = want.is_some_and(|w| tail.windows(n).filter(|x| *x == w).count() == 1);
    once && want.is_some() && near.into_iter().any(|a| tail.get(a..a + n) == want)
}

/// The tail-end uncounted repeat `k` beside a tail's open repeat `j` (`OPDM_TBC1D7`'s prefix
/// past a 3' tail's body) and, per unit of it the tail shows, whether `j`'s units spell it
/// (`CCGCCG` after `(CCG)n`, not `CCGCTG`), from the `counts` and unit `chain` (pack order).
fn tail_end_run(
    segs: &[CompiledSegment],
    counted: &[bool],
    (counts, chain): (&[u32], &[u16]),
    (from_seg0, min_run): (bool, u32),
) -> Option<(usize, usize, Vec<Option<u32>>)> {
    let (_, Some(j)) = closed_segments(counts, from_seg0, min_run) else {
        return None;
    };
    let k = if from_seg0 {
        j.checked_add(1)
    } else {
        j.checked_sub(1)
    }
    .filter(|&k| counted.get(k) == Some(&false) && segs.len() == counts.len())?;
    let (CompiledSegment::Repeat { units, .. }, Some(open)) = (segs.get(k)?, unit_seqs(&segs[j]))
    else {
        return None;
    };
    // Only repeat and array segments put units on the chain.
    let at: usize = (0..k)
        .filter(|&i| !motifs(&segs[i]).is_empty())
        .map(|i| counts[i] as usize)
        .sum();
    // Open-repeat units a run unit spells, `None` if it is its own.
    let spelled = |s: &[u8]| {
        open.iter().find_map(|u| {
            let whole = !u.is_empty() && s.len().is_multiple_of(u.len());
            (whole && s.chunks(u.len()).all(|c| c == *u)).then(|| s.chunks(u.len()).count())
        })
    };
    let run = chain.get(at..at + counts[k] as usize)?;
    let spelled = run
        .iter()
        .map(|&m| units.iter().find(|u| u.motif_idx == m))
        .map(|u| {
            u.and_then(|u| spelled(&u.seq))
                .and_then(|n| u32::try_from(n).ok())
        })
        .collect();
    Some((j, k, spelled))
}

/// Whether a tail runs on past its open repeat into an uncounted repeat beside it on a unit the
/// open repeat's units cannot spell ([`tail_end_run`]): like a literal, that run closes the
/// repeat with fewer than `min_run` of its units read (`TG` + one `CCGCTG` past a 30-unit body).
pub(crate) fn reads_into_uncounted_run(
    segs: &[CompiledSegment],
    counted: &[bool],
    (counts, chain, tail_bp): (&[u32], &[u16], usize),
    (from_seg0, min_run, min_bp): (bool, u32, usize),
) -> bool {
    let Some((j, _, run)) = tail_end_run(segs, counted, (counts, chain), (from_seg0, min_run))
    else {
        return false;
    };
    // As for a literal, `min_bp` bases past the open repeat (`CG` + `CCGCTG` is too few).
    let anchored = if from_seg0 { 0..j + 1 } else { j..segs.len() };
    let open_bp: usize = anchored.map(|i| seg_bp(&segs[i], counts[i])).sum();
    run.contains(&None) && tail_bp.saturating_sub(open_bp) >= min_bp
}

/// Folds a tail-end uncounted run the open repeat spells in full ([`tail_end_run`]) into that
/// repeat, returning the units it adds: the prefix ends in `CCGCTG` on the body side, so a pure
/// `CCG` 3' tail's `CCGCCG` "prefix" unit is two more open body units, not a prefix.
pub(crate) fn fold_spelled_end_run(
    segs: &[CompiledSegment],
    counted: &[bool],
    (counts, chain): (&mut [u32], &[u16]),
    at: (bool, u32),
) -> u32 {
    let Some((j, k, run)) = tail_end_run(segs, counted, (counts, chain), at) else {
        return 0;
    };
    let units: Option<u32> = run.iter().copied().sum();
    let Some(n) = units.filter(|_| !run.is_empty() && counted.get(j) == Some(&true)) else {
        return 0;
    };
    counts[j] += n;
    counts[k] = 0;
    n
}

/// Bases of `lit` from its repeat side (`from_seg0`: its start) that a run of `units` read on
/// into it explains: whole units, then part of one (`CJD_PRNP` `r4` shares 20 bp with `R2`).
fn repeat_prefix(lit: &[u8], units: &[&[u8]], from_seg0: bool) -> usize {
    let flip = |x: &[u8]| -> Vec<u8> {
        if from_seg0 {
            x.to_vec()
        } else {
            x.iter().rev().copied().collect()
        }
    };
    let (lit, units): (Vec<u8>, Vec<Vec<u8>>) =
        (flip(lit), units.iter().map(|u| flip(u)).collect());
    let mut reach = vec![false; lit.len() + 1];
    reach[0] = true;
    let mut best = 0;
    for p in 0..=lit.len() {
        if !reach[p] {
            continue;
        }
        for u in &units {
            let k = (lit[p..].iter().zip(u)).take_while(|(a, b)| a == b).count();
            best = best.max(p + k);
            if k == u.len() && k > 0 {
                reach[p + k] = true;
            }
        }
    }
    best
}

/// Partial-read factor: stutter on each completed segment (tempered by `segment_cross_weight`
/// through a literal) and the open one's lower bound, scored like the 1-D bound: a 3' `SCA17`
/// tail of 25 units bounds the last tract, not the total. That bound replaces the 1-D one
/// (`total_bound`, divided out), as an enclosing read's segment stutter does. 1 on another branch.
pub(crate) fn partial_state_factor(
    f: &FlankingPartialFrag,
    (branch_id, state, total_bound): (&str, &[u32], f64),
    stutter: &dyn Fn(u32, u32) -> f64,
    p: &ShortModelParams,
) -> f64 {
    if f.branch_id != branch_id || f.segments.len() != state.len() {
        return 1.0;
    }
    let w = [1.0, p.segment_cross_weight][usize::from(f.crosses_literal)];
    let (done, open) = closed_segments(&f.segments, f.from_seg0, p.segment_min_run);
    let bound = open.map_or(1.0, |j| match state[j].saturating_add(1) {
        h if h > f.segments[j] => 1.0,
        h if h == f.segments[j] => p.partial_step_factor,
        _ => p.short_floor_eps,
    } / total_bound.max(f64::MIN_POSITIVE));
    bound
        * done
            .map(|i| stutter(f.segments[i], state[i]))
            .map(|x| x.powf(w))
            .product::<f64>()
}

#[cfg(test)]
mod tests {
    use super::{
        anchor_tail_counts, fold_interrupted_open_run, fold_spelled_end_run, literal_ambiguous,
        reads_into_literal, reads_into_uncounted_run,
    };
    use crate::catalog::types::{CompiledSegment, SegmentLengthPrior, UnitDef};

    fn rep(seq: &[u8]) -> CompiledSegment {
        rep_m(seq, 0)
    }

    fn rep_m(seq: &[u8], motif_idx: u16) -> CompiledSegment {
        CompiledSegment::Repeat {
            id: "r".to_owned(),
            units: vec![UnitDef {
                symbol: "u".to_owned(),
                seq: seq.to_vec(),
                motif_idx,
            }],
            start_ln: vec![0.0],
            trans_ln_sparse: vec![Vec::new()],
            trans_floor_ln: 0.0,
            end_states: vec![0],
            length_prior: SegmentLengthPrior::Uniform { min: 0, max: 1000 },
        }
    }

    fn lit(seq: &[u8]) -> CompiledSegment {
        CompiledSegment::Fixed {
            id: "l".to_owned(),
            seq: seq.to_vec(),
            counted_units: 0,
        }
    }

    /// `SCA17`: a pure `CAG` tail from the 3' flank belongs to the last segment.
    #[test]
    fn three_prime_tail_moves_past_the_literal() {
        let segs = [rep(b"CAG"), lit(b"CAACAGCAA"), rep(b"CAG")];
        let mut c = [23, 0, 0];
        anchor_tail_counts(&segs, &mut c, false);
        assert_eq!(c, [0, 0, 23]);
        let mut c = [0, 0, 23];
        anchor_tail_counts(&segs, &mut c, true);
        assert_eq!(c, [23, 0, 0]);
    }

    /// Tails through the literal, from their own end, of another motif, or with no literal stay.
    #[test]
    fn placed_or_unmatched_tails_stay() {
        let segs = [rep(b"CAG"), lit(b"CAACAGCAA"), rep(b"CAG")];
        for (c0, from_seg0) in [
            ([12, 0, 27], false),
            ([0, 0, 20], false),
            ([23, 0, 0], true),
        ] {
            let mut c = c0;
            anchor_tail_counts(&segs, &mut c, from_seg0);
            assert_eq!(c, c0);
        }
        let mut c = [23, 0, 0];
        anchor_tail_counts(&[rep(b"CAG"), lit(b"GAG"), rep(b"GCG")], &mut c, false);
        assert_eq!(c, [23, 0, 0]);
        let mut c = [23, 0];
        anchor_tail_counts(&[rep(b"GAA"), rep(b"GAAGGA")], &mut c, false);
        assert_eq!(c, [23, 0]);
    }

    /// DM2 5' tail `(CAGG)9 CAGA CAGG`: the grammar cannot go back to `CAGG`, so it decodes
    /// `[9, 2, 0]`, an interruption, not a `CAGA` tract closing `CAGG` at 9. A real crossing, a
    /// 3' tail without its mirror pattern, or a clipped last unit keep their counts.
    #[test]
    fn an_open_run_holding_the_closed_motif_stays_open() {
        let segs = [rep_m(b"CAGG", 0), rep_m(b"CAGA", 1), rep_m(b"CA", 2)];
        let chain = |v: &[(u16, usize)]| -> Vec<u16> {
            v.iter()
                .flat_map(|&(m, n)| std::iter::repeat_n(m, n))
                .collect()
        };
        for (c0, ch, want) in [
            ([9, 2, 0], chain(&[(0, 9), (1, 1), (0, 1)]), [11, 0, 0]),
            (
                [9, 2, 1],
                chain(&[(0, 9), (1, 1), (0, 1), (2, 1)]),
                [11, 0, 1],
            ),
            ([9, 2, 0], chain(&[(0, 9), (1, 2)]), [9, 2, 0]),
            ([9, 1, 0], chain(&[(0, 9), (1, 1)]), [9, 1, 0]),
        ] {
            let mut c = c0;
            fold_interrupted_open_run(&segs, (&mut c, &ch), (true, 2));
            assert_eq!(c, want, "{c0:?}");
        }
        let mut c = [0, 2, 26];
        fold_interrupted_open_run(&segs, (&mut c, &chain(&[(1, 2), (2, 26)])), (false, 2));
        assert_eq!(c, [0, 2, 26]);
        let mut c = [0, 2, 26];
        let ch = chain(&[(2, 1), (1, 1), (2, 26)]);
        fold_interrupted_open_run(&segs, (&mut c, &ch), (false, 2));
        assert_eq!(c, [0, 0, 28]);
    }

    /// DM2 3' tail `CAGG CAGA (CAGG)11 (CAGA)10 (CA)18`: the `CAGA` near the read edge
    /// interrupts the open `CAGG` run, whose own motif follows it, so `CAGG` stays open
    /// (folded, `CAGA` read 23 and the sweep called 140/232, truth 140/180).
    #[test]
    fn an_open_run_whose_own_motif_follows_the_closed_unit_keeps_its_count() {
        let segs = [rep_m(b"CAGG", 0), rep_m(b"CAGA", 1), rep_m(b"CA", 2)];
        let ch: Vec<u16> = [(0, 1), (1, 1), (0, 11), (1, 10), (2, 18)]
            .iter()
            .flat_map(|&(m, n)| std::iter::repeat_n(m, n))
            .collect();
        let mut c = [13, 10, 18];
        fold_interrupted_open_run(&segs, (&mut c, &ch), (false, 2));
        assert_eq!(c, [13, 10, 18]);
    }

    /// `SCA17` 5' tail `(CAG)3 CAACAACAA (CAG)4`: decomposed `[3, 0, 4]`, the literal it shows
    /// is not `CAACAGCAA`; the true literal, or one on a two-family locus, is not ambiguous.
    #[test]
    fn an_inexact_literal_between_same_unit_tracts_is_ambiguous() {
        let segs = [rep(b"CAG"), lit(b"CAACAGCAA"), rep(b"CAG")];
        let wrong = b"CAGCAGCAGCAACAACAACAGCAGCAGCAG";
        assert!(literal_ambiguous(&segs, (&[3, 0, 4], wrong), (true, 2)));
        let right = b"CAGCAGCAGCAGCAACAGCAACAGCAG";
        assert!(!literal_ambiguous(&segs, (&[4, 0, 2], right), (true, 2)));
        assert!(!literal_ambiguous(&segs, (&[4, 0, 2], right), (false, 2)));
        assert!(literal_ambiguous(&segs, (&[3, 0, 3], right), (false, 2)));
        // Open at the literal side: nothing closed, nothing to vote.
        assert!(!literal_ambiguous(&segs, (&[0, 0, 9], wrong), (false, 2)));
        let runx = [rep(b"CAG"), lit(b"GAG"), rep(b"GCG")];
        assert!(!literal_ambiguous(&runx, (&[3, 0, 4], wrong), (true, 2)));
    }

    /// `XYLT1`-like `(GCC)n spacer (GCC)n tail`: a 5' tail through the body and 10 bases of the
    /// tail literal closes the body; 9 bases, a wrong count or a mismatched literal do
    /// not. A 3' tail into the interior spacer does not either; into an edge literal it does.
    #[test]
    fn a_tail_read_into_the_literal_past_its_open_repeat_closes_it() {
        let (spacer, tail) = (b"TCGGCTCGCCGCTGCTCC", b"TCCACCGCCGCGGCGCGGAG");
        let segs = [rep(b"GCC"), lit(spacer), rep(b"GCC"), lit(tail)];
        let read = |into: usize| -> Vec<u8> {
            [
                &b"GCC".repeat(7)[..],
                spacer,
                &b"GCC".repeat(16),
                &tail[..into],
            ]
            .concat()
        };
        let at = |c: [u32; 4], r: &[u8]| reads_into_literal(&segs, (&c, r), (true, 2, 10));
        assert!(at([7, 0, 16, 0], &read(10)));
        assert!(!at([7, 0, 16, 0], &read(9)));
        assert!(!at([7, 0, 15, 0], &read(13)));
        let snp = [&b"T"[..], &read(12)].concat();
        assert!(at([7, 0, 16, 0], &snp));
        let mut typo = read(12);
        typo[7 * 3 + spacer.len() + 48 + 4] = b'A';
        assert!(!at([7, 0, 16, 0], &typo));
        // The spacer is interior: a 3' tail into it stays open; mirrored, an edge literal closes.
        let three = [&spacer[spacer.len() - 12..], &b"GCC".repeat(16)[..], tail].concat();
        let c4: &[u32] = &[0, 0, 16, 0];
        assert!(!reads_into_literal(&segs, (c4, &three), (false, 2, 10)));
        let rev = [lit(spacer), rep(b"GCC"), lit(tail)];
        let c3: &[u32] = &[0, 16, 0];
        assert!(reads_into_literal(&rev, (c3, &three), (false, 2, 10)));
        assert!(!reads_into_literal(&rev, (c3, &three), (false, 2, 13)));
    }

    /// `CJD_PRNP`-like `r1 (R2|R3)n lit`, `lit` sharing its first 20 bp with unit `R3`: a 5'
    /// tail through 3 `R2` and 12 bp of an `R3` decodes 3 units then bases equal to `lit[..10]`,
    /// once in the tail. Only the repeat-explained prefix ([`super::repeat_prefix`]) stops it.
    #[test]
    fn literal_bases_the_repeat_explains_close_nothing() {
        let (r1, r2, r3, l) = (
            b"CCTCAGGGCGGTGGTGGCTGGGGGCAG",
            b"CCTCATGGTGGTGGCTGGGGGCAG",
            b"CCCCATGGTGGTGGCTGGGGACAG",
            b"CCCCATGGTGGTGGCTGGGGTCAA",
        );
        let unit = |seq: &[u8], motif_idx| UnitDef {
            symbol: "u".to_owned(),
            seq: seq.to_vec(),
            motif_idx,
        };
        let body = CompiledSegment::Repeat {
            id: "body".to_owned(),
            units: vec![unit(r2, 0), unit(r3, 1)],
            start_ln: vec![0.0, 0.0],
            trans_ln_sparse: vec![Vec::new(), Vec::new()],
            trans_floor_ln: 0.0,
            end_states: vec![0, 1],
            length_prior: SegmentLengthPrior::Uniform { min: 0, max: 1000 },
        };
        let segs = [lit(r1), body, lit(l)];
        let cut = [&r1[..], &r2.repeat(3), &r3[..12]].concat();
        assert!(!reads_into_literal(
            &segs,
            (&[0, 3, 0], &cut),
            (true, 2, 10)
        ));
    }

    #[test]
    fn a_counted_literal_read_in_part_closes_nothing() {
        let prefix = b"TTGCTGCTTTTGCTGCTG";
        let counted = CompiledSegment::Fixed {
            id: "prefix".to_owned(),
            seq: prefix.to_vec(),
            counted_units: 6,
        };
        let segs = [rep(b"CTG"), counted];
        let tail = [&b"CTG".repeat(21)[..], &prefix[..13]].concat();
        assert!(!reads_into_literal(&segs, (&[21, 0], &tail), (true, 2, 10)));
        let segs = [rep(b"CTG"), lit(prefix)];
        assert!(reads_into_literal(&segs, (&[21, 0], &tail), (true, 2, 10)));
    }

    /// `OPDM_TBC1D7`-like `CCGCTG`x3 literal + `(CCG)n`, read from the 3' side on a genome whose
    /// `CCGCTG` run is longer than the literal: `CCGCTG` decoded as mismatched `CCG` units puts
    /// the body at 14, and the periodic literal matches at some offset near any count. A window
    /// seen more than once in the tail places nothing (the XYLT1 tests keep a unique one).
    #[test]
    fn a_literal_window_that_recurs_in_the_tail_closes_nothing() {
        let prefix = b"CCGCTGCCGCTGCCGCTG";
        let segs = [lit(prefix), rep(b"CCG")];
        let tail = [&b"CCGCTG".repeat(7)[..], &b"CCG".repeat(4)].concat();
        assert!(!reads_into_literal(
            &segs,
            (&[0, 14], &tail),
            (false, 2, 10)
        ));
        // The literal is periodic itself: even a clean read cannot place its window once.
        let clean = [&b"GATTACAGTA"[..], &prefix[..], &b"CCG".repeat(4)].concat();
        assert!(!reads_into_literal(
            &segs,
            (&[0, 4], &clean),
            (false, 2, 10)
        ));
    }

    /// `OPDM_TBC1D7` `(CCGCTG|CCGCCG)n (CCG)n`, the prefix uncounted: a 3' tail through the body
    /// into one `CCGCTG` closes the body; a `CCGCCG` prefix unit is `CCG` the body spells.
    #[test]
    fn a_distinct_unit_of_an_uncounted_run_closes_the_count() {
        let (segs, counted) = tbc1d7();
        let chain = |p: u16| [&[p][..], &[0; 30]].concat();
        let into = |counted: &[bool], p: u16, tail: usize, from_seg0: bool| {
            let c = (&[1, 30][..], &chain(p)[..], tail);
            reads_into_uncounted_run(&segs, counted, c, (from_seg0, 2, 10))
        };
        // `TG` + `CCGCTG` + 30 `CCG`: 11 bases past the body.
        assert!(into(&counted, 1, 101, false));
        assert!(!into(&counted, 2, 101, false));
        // `CG` + `CCGCTG`: 8 bases past the body place nothing, as a literal's `min_bp`.
        assert!(!into(&counted, 1, 98, false));
        // From the 5' flank the prefix is read before the body: it closes nothing.
        assert!(!into(&counted, 1, 101, true));
        // A counted neighbour is no uncounted run.
        assert!(!into(&[true, true], 1, 101, false));
    }

    /// A pure `CCG` 3' tail decoded `[1, 43]` with a `CCGCCG` prefix unit is 45 open body units.
    #[test]
    fn an_end_run_the_open_repeat_spells_folds_into_it() {
        let (segs, counted) = tbc1d7();
        let chain = |p: u16| [&[p][..], &[0; 43]].concat();
        let mut c = [1, 43];
        assert_eq!(
            fold_spelled_end_run(&segs, &counted, (&mut c, &chain(2)), (false, 2)),
            2
        );
        assert_eq!(c, [0, 45]);
        let mut c = [1, 43];
        assert_eq!(
            fold_spelled_end_run(&segs, &counted, (&mut c, &chain(1)), (false, 2)),
            0
        );
        assert_eq!(c, [1, 43]);
    }

    fn tbc1d7() -> ([CompiledSegment; 2], [bool; 2]) {
        let unit = |seq: &[u8], motif_idx| UnitDef {
            symbol: "u".to_owned(),
            seq: seq.to_vec(),
            motif_idx,
        };
        let prefix = CompiledSegment::Repeat {
            id: "prefix".to_owned(),
            units: vec![unit(b"CCGCTG", 1), unit(b"CCGCCG", 2)],
            start_ln: vec![0.0, 0.0],
            trans_ln_sparse: vec![Vec::new(), Vec::new()],
            trans_floor_ln: 0.0,
            end_states: vec![0],
            length_prior: SegmentLengthPrior::Uniform { min: 1, max: 8 },
        };
        ([prefix, rep_m(b"CCG", 0)], [false, true])
    }
}
