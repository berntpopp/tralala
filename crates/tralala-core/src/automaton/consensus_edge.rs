//! Edge bases of a long-read consensus (#96): the partial unit a branch's decomposition leaves
//! before its first unit or after its last (`(CA)12 C`). Unit slots dropped it, so an `SNV`
//! there was two equal-length alleles' only difference and both wrote one `ALT`. The reference
//! tract sets the piece's length, the same for every cluster at the locus; its bases are the
//! cluster reads' vote, or the tract's when no read holds it. So read noise at the junction (a
//! poly-T flank) cannot give two clusters of a hom different lengths.

use super::{ReadDecompOwned, UnitSpanRecord, decompose_cluster_reads};
use crate::automaton::{ConsensusRead, DecompScratch};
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
    let read = ConsensusRead {
        seq_ref_plus: &tmpl,
        quals_ref_plus: None,
    };
    let decomps = decompose_cluster_reads(locus, branch_idx, &[read], scratch);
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
    for (_, _, _, spans, _) in decomps.iter_mut() {
        let [first, last] = outer_spans(segments, spans);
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
