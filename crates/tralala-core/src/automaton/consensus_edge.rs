//! Edge bases of a consensus (long reads #96, short reads #99): the partial unit a branch's
//! decomposition leaves before its first unit or after its last (`(CA)12 C`). Unit slots
//! dropped it, so an `SNV` there was two equal-length alleles' only difference and both wrote
//! one `ALT`. The reference tract sets the piece's length, the same for every cluster at the
//! locus; its bases are the cluster reads' vote, or the tract's when no read holds it. So read
//! noise at the junction (a poly-T flank) cannot give two clusters of a hom different lengths.

use super::{ReadDecompOwned, UnitSpanRecord, prepare_cluster_reads};
use crate::automaton::DecompScratch;
use crate::catalog::{CompiledSegment, LocusSpec};
use crate::num::usize_to_f64;
use crate::seq::base_to_2bit;

/// The reference tract's edge pieces on one branch (pack orientation) and the length of its
/// unit next to each, `[before the first unit, after the last]`.
#[derive(Debug, Clone, Default)]
pub(super) struct TractEdges {
    pieces: [Vec<u8>; 2],
    unit_lens: [usize; 2],
}

/// Whether `span` sits in segment `at` of `segments` and that is a repeat.
fn in_repeat(segments: &[CompiledSegment], span: &UnitSpanRecord, at: usize) -> bool {
    usize::from(span.seg_idx) == at
        && matches!(segments.get(at), Some(CompiledSegment::Repeat { .. }))
}

/// Indices of the first and last span when each sits in an outer repeat segment.
fn outer_spans(segments: &[CompiledSegment], spans: &[UnitSpanRecord]) -> [Option<usize>; 2] {
    let last_seg = segments.len().saturating_sub(1);
    let last = spans.len().checked_sub(1);
    [
        (!spans.is_empty() && in_repeat(segments, &spans[0], 0)).then_some(0),
        last.filter(|&i| in_repeat(segments, &spans[i], last_seg)),
    ]
}

/// The scratch's reference tract decomposed on branch `branch_idx` (none without a template).
pub(super) fn tract_edges(
    locus: &LocusSpec,
    branch_idx: usize,
    scratch: &mut DecompScratch,
) -> TractEdges {
    let Some(tmpl) = scratch.edge_template.take() else {
        return TractEdges::default();
    };
    let decomps =
        prepare_cluster_reads(locus, branch_idx, [(tmpl.as_slice(), None, None)], scratch);
    scratch.edge_template = Some(tmpl);
    let segments = locus
        .branches
        .get(branch_idx)
        .map_or(&[][..], |b| &b.segments);
    let Some((sp, _, _, spans, _)) = decomps.first() else {
        return TractEdges::default();
    };
    let mut out = TractEdges::default();
    let [first, last] = outer_spans(segments, spans);
    if let Some(s) = first.map(|i| &spans[i]) {
        out.pieces[0] = sp[..s.start_byte as usize].to_vec();
        out.unit_lens[0] = (s.end_byte - s.start_byte) as usize;
    }
    if let Some(s) = last.map(|i| &spans[i]) {
        out.pieces[1] = sp.get(s.end_byte as usize..).unwrap_or(&[]).to_vec();
        out.unit_lens[1] = (s.end_byte - s.start_byte) as usize;
    }
    out
}

/// Where the tract has an edge piece, cuts each read's outer unit that also took edge bases
/// (`ATCT AT` decoded as one unit) to the tract's unit length, so the piece is voted on its own
/// and no unit slot holds it.
pub(super) fn trim_outer_units(
    segments: &[CompiledSegment],
    decomps: &mut [ReadDecompOwned],
    tract: &TractEdges,
) {
    let grow = |k: usize| u32::try_from(k).unwrap_or(u32::MAX);
    for (sp, _, _, spans, _) in decomps.iter_mut() {
        let [first, last] = outer_spans(segments, spans);
        for (end, outer) in [first, last].into_iter().enumerate() {
            if let Some(i) = outer {
                release_inner_piece(sp, spans, (end, i), tract);
            }
        }
        if let Some(s) = first.map(|i| &mut spans[i])
            && !tract.pieces[0].is_empty()
        {
            s.start_byte = s
                .start_byte
                .max(s.end_byte.saturating_sub(grow(tract.unit_lens[0])));
        }
        if let Some(s) = last.map(|i| &mut spans[i])
            && !tract.pieces[1].is_empty()
        {
            s.end_byte = s
                .end_byte
                .min(s.start_byte.saturating_add(grow(tract.unit_lens[1])));
        }
    }
}

/// Where a read's units reach its slice edge at end `end` (0 leading, 1 trailing) although the
/// tract has a piece there, moves the piece out of the nearest inner unit holding it as an
/// insertion (`GTG GG` -> `GT GG` + `G`, #97) when the units between read the same shifted:
/// else the unit slots keep that base and the piece adds it again.
fn release_inner_piece(
    sp: &[u8],
    spans: &mut [UnitSpanRecord],
    (end, outer): (usize, usize),
    tract: &TractEdges,
) {
    let p = tract.pieces[end].len();
    let edge = if end == 0 { 0 } else { sp.len() };
    let outer_edge = [spans[outer].start_byte, spans[outer].end_byte][end] as usize;
    if p == 0 || outer_edge != edge {
        return;
    }
    let Some(j) = inner_holder(sp, spans, (end, outer), (p, tract.unit_lens[end])) else {
        return;
    };
    let p = u32::try_from(p).unwrap_or(0);
    if end == 0 {
        spans[j].start_byte += p;
        for s in &mut spans[outer..j] {
            (s.start_byte, s.end_byte) = (s.start_byte + p, s.end_byte + p);
        }
    } else {
        spans[j].end_byte -= p;
        for s in &mut spans[j + 1..=outer] {
            (s.start_byte, s.end_byte) = (s.start_byte - p, s.end_byte - p);
        }
    }
}

/// From the outer span inward, the first unit `p` bases over `unit` long, when every unit
/// before it is `unit` long, in the outer one's segment and reads the same `p` bases toward
/// the edge.
fn inner_holder(
    sp: &[u8],
    spans: &[UnitSpanRecord],
    (end, outer): (usize, usize),
    (p, unit): (usize, usize),
) -> Option<usize> {
    let order: Vec<usize> = if end == 0 {
        (outer..spans.len()).collect()
    } else {
        (0..=outer).rev().collect()
    };
    for j in order {
        let s = &spans[j];
        let (a, b) = (s.start_byte as usize, s.end_byte as usize);
        if s.seg_idx != spans[outer].seg_idx {
            return None;
        }
        if b - a == unit + p {
            return Some(j);
        }
        let moved = match end {
            0 => sp.get(a + p..b + p),
            _ => a.checked_sub(p).and_then(|lo| sp.get(lo..b - p)),
        };
        if b - a != unit || moved != sp.get(a..b) {
            return None;
        }
    }
    None
}

/// Per end, the tract-length piece next to the outer unit by a quality-weighted base vote of
/// the reads that hold exactly that many bases there, when they are more than `min_share` of
/// the cluster's reads, else the tract's own; `(seq, quals)`.
pub(super) fn edge_consensus(
    segments: &[CompiledSegment],
    decomps: &[ReadDecompOwned],
    (tract, min_share): (&TractEdges, f64),
) -> [(Vec<u8>, Vec<u8>); 2] {
    let mut votes = [0, 1].map(|end| vec![[0_u32; 4]; tract.pieces[end].len()]);
    let mut holding = [0_usize; 2];
    for (sp, qp, _, spans, _) in decomps {
        let [first, last] = outer_spans(segments, spans);
        // Only reads that hold exactly the tract's piece vote: one reading a flank base too (a
        // flank `SNV` that extends the repeat) shifts the piece off the tract's bases.
        let starts = [
            first
                .filter(|&i| spans[i].start_byte as usize == tract.pieces[0].len())
                .map(|_| 0),
            last.map(|i| spans[i].end_byte as usize)
                .filter(|&e| e + tract.pieces[1].len() == sp.len()),
        ];
        for (end, start) in starts.into_iter().enumerate() {
            let Some(start) = start.filter(|_| !votes[end].is_empty()) else {
                continue;
            };
            holding[end] += 1;
            for (pos, col) in votes[end].iter_mut().enumerate() {
                let i = start + pos;
                if let (Some(b), Some(&q)) = (sp.get(i).and_then(|&b| base_to_2bit(b)), qp.get(i)) {
                    col[usize::from(b)] += u32::from(q.max(5));
                }
            }
        }
    }
    let need = min_share * usize_to_f64(decomps.len());
    [0, 1].map(|end| {
        let tmpl = &tract.pieces[end];
        if usize_to_f64(holding[end]) <= need {
            return (tmpl.clone(), vec![10; tmpl.len()]);
        }
        (votes[end].iter().zip(tmpl))
            .map(|(c, &t)| vote(*c, t))
            .unzip()
    })
}

/// The heaviest base (the first on a tie) and its Phred margin over the rest (`10..=93`); the
/// tract base `t` at Phred 10 when no read voted there.
fn vote(w: [u32; 4], t: u8) -> (u8, u8) {
    if w.iter().all(|&x| x == 0) {
        return (t, 10);
    }
    let i = (1..4).fold(0, |best, i| if w[i] > w[best] { i } else { best });
    let rest = w.iter().sum::<u32>() - w[i];
    let q = w[i].saturating_sub(rest).clamp(10, 93);
    (b"ACGT"[i], u8::try_from(q).unwrap_or(93))
}

/// Gives bases the decomposition left between two units to the unit before it (an inserted `T`
/// in `TTTTA TA` read as `T` + `TTTATA`), so the consensus keeps the read's length (sim
/// `FAME8_RAI1` 88 bp reads called 87 bp). Only across repeat segments: a fixed segment
/// between them is the template's, not the unit's.
pub(super) fn close_unit_gaps(segments: &[CompiledSegment], spans: &mut [UnitSpanRecord]) {
    let repeat = |s: u16| {
        matches!(
            segments.get(usize::from(s)),
            Some(CompiledSegment::Repeat { .. })
        )
    };
    for i in 1..spans.len() {
        let (seg, start) = (spans[i].seg_idx, spans[i].start_byte);
        let prev = &mut spans[i - 1];
        if prev.end_byte < start && prev.seg_idx <= seg && (prev.seg_idx..=seg).all(repeat) {
            prev.end_byte = start;
        }
    }
}
