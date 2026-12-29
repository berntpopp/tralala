//! The part of a long read searched for the flanks of a locus.

use super::LONG_READ_MIN_BP;
use crate::catalog::LocusSpec;
use crate::genotype::types::RawReadRecord;
use crate::simd::locate_flank_anchors;

/// Bases each side of a long read's projected locus still searched for its flanks.
const LONG_READ_PROJ_MARGIN_BP: usize = 1_500;
/// Bases of a clip beside the locus always searched: a variant next to the repeat may have moved
/// or removed the flank the read left off, and the other flank then places it.
const CLIP_SEARCH_BP: usize = 20_000;

/// `(offset, slice)` of `seq` to search: all of a short read; the projected locus and a margin of
/// a long one. A clip beside the locus of more than [`CLIP_SEARCH_BP`] is searched whole only if
/// the flank it left off shows in that many bases next to the alignment ([`near_part`]).
pub(super) fn select_anchor_search_slice<'a>(
    seq: &'a [u8],
    read: &RawReadRecord,
    (locus, probes, max_err): (&LocusSpec, (&[u8], &[u8]), f64),
) -> (usize, &'a [u8]) {
    if seq.len() <= LONG_READ_MIN_BP {
        return (0, seq);
    }
    if let Some((qb, qe)) = read.project_ref_span_to_query(locus.start0, locus.end) {
        let ws = qb.saturating_sub(LONG_READ_PROJ_MARGIN_BP);
        let we = (qe + LONG_READ_PROJ_MARGIN_BP).min(seq.len());
        let slice = &seq[ws..we];
        let Some((from, to, left)) = near_part((read, locus), (ws, qb), (qe, we)) else {
            return (ws, slice);
        };
        let near = &seq[from..to];
        let probes = if left {
            (probes.0, &[][..])
        } else {
            (&[][..], probes.1)
        };
        let hit = locate_flank_anchors(near, probes.0, probes.1, max_err);
        return if hit.left.is_some() || hit.right.is_some() {
            (ws, slice)
        } else {
            (from, near)
        };
    }
    if read.is_unmapped() || (read.cigar_ops.is_empty() && seq.len() <= 25_000) {
        (0, seq)
    } else {
        (0, &[])
    }
}

/// `(from, to, left)` of the bases around the end of an alignment beside the locus that hold the
/// rest of its flank (the `left` one): the margin before it and [`CLIP_SEARCH_BP`] past it.
/// `None` for a read aligned to the locus, or when they are all of the slice `ws..we` of the
/// projection `qb..qe`.
fn near_part(
    (read, locus): (&RawReadRecord, &LocusSpec),
    (ws, qb): (usize, usize),
    (qe, we): (usize, usize),
) -> Option<(usize, usize, bool)> {
    let [start, end] = [locus.start0, locus.end].map(|x| i64::try_from(x).unwrap_or(i64::MAX));
    let left = read.end0 <= start;
    if !left && read.pos0 < end {
        return None;
    }
    let (from, to) = if left {
        (ws, qb.saturating_add(CLIP_SEARCH_BP).min(we))
    } else {
        (qe.saturating_sub(CLIP_SEARCH_BP).max(ws), we)
    };
    (from > ws || to < we).then_some((from, to, left))
}

#[cfg(test)]
#[path = "fragment_anchor_slice_tests.rs"]
mod tests;
