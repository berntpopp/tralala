//! The short flank piece (`min_rescue..min_short` bp) at a read end that a terminal anchor missed.

use super::{AnchorCtx, hamming_within, repeat_flag};
use crate::genotype::repeat_piece::is_locus_repeat_substring;

/// Longest non-repeat flank piece of `min_rescue..=max_k` bp at a read end, if < `min_short`:
/// exact, or with `one_err` (the read's other end is anchored) one base error in a piece of
/// `rescue_anchor_mism_min_bp..min_short` bp when no exact piece exists.
pub(super) fn short_exact_end(
    seq: &[u8],
    flanks: (&[u8], &[u8]),
    (max_k, is_left, one_err): (usize, bool, bool),
    ctx: AnchorCtx<'_>,
) -> Option<usize> {
    let flank = if is_left { flanks.0 } else { flanks.1 };
    let max_k = max_k.min(flank.len()).min(seq.len());
    let piece = |k: usize| {
        if is_left {
            (&seq[..k], &flank[flank.len() - k..])
        } else {
            (&seq[seq.len() - k..], &flank[..k])
        }
    };
    let p = ctx.1;
    let off_repeat = |k: usize| !repeat_flag(piece(k).1, (usize::from(is_left), k), ctx);
    let longest = |lo: usize, mism| {
        (lo..=max_k)
            .rev()
            .find(|&k| hamming_within(piece(k).0, piece(k).1, mism).is_some())
    };
    // The longest piece decides: a repeat-like one (an AG flank run next to an AG tract) places
    // the junction as well as a shorter piece further out, so the read cannot be placed.
    let Some(k) = longest(p.min_rescue_anchor_bp, 0) else {
        // #82: an 8 bp stutter-read anchor with one error, unless the read piece fits the repeat.
        let tolerant = one_err.then(|| longest(p.rescue_anchor_mism_min_bp, 1));
        return tolerant.flatten().filter(|&k| {
            k < p.min_short_anchor_bp
                && off_repeat(k)
                && !is_locus_repeat_substring(piece(k).0, (ctx.0, p))
        });
    };
    (k < p.min_short_anchor_bp && off_repeat(k)).then_some(k)
}
