//! Segment counts and literal read-through of a flanking partial's tail (ws-23).

use std::borrow::Cow;

use super::fragment::ClassifyEnv;
use crate::automaton::DecompositionResult;
use crate::catalog::types::ClassBranch;
use crate::genotype::tail_anchor::{
    anchor_tail_counts, fold_interrupted_open_run, fold_spelled_end_run, literal_ambiguous,
    reads_into_literal, reads_into_uncounted_run,
};
use crate::seq::revcomp_bytes;

/// [`reads_into_literal`] of a `+`-strand tail, oriented into pack space.
fn tail_into_literal(
    cb: &ClassBranch,
    (counts, tail): (&[u32], &[u8]),
    from_seg0: bool,
    env: &ClassifyEnv<'_>,
) -> bool {
    let pack = if env.locus.orientation_flip {
        Cow::Owned(revcomp_bytes(tail))
    } else {
        Cow::Borrowed(tail)
    };
    let at = (from_seg0, env.p.segment_min_run, env.p.min_anchor_bp);
    reads_into_literal(&cb.segments, (counts, &pack), at)
}

/// A tail's segment counts at its anchored end of the grammar, the counted units a tail-end run
/// the open repeat spells adds ([`fold_spelled_end_run`]), whether its literal placement is
/// ambiguous, and whether it reads on into a literal or uncounted run that closes the open repeat.
pub(super) fn tail_counts(
    cb: &ClassBranch,
    dec: &DecompositionResult,
    (tail, from_seg0): (&[u8], bool),
    env: &ClassifyEnv<'_>,
) -> (Vec<u32>, u32, bool, bool) {
    let (segs, mask) = (&cb.segments, &cb.counted_mask);
    let mut counts = dec.segment_counts.clone();
    anchor_tail_counts(segs, &mut counts, from_seg0);
    let at = (from_seg0, env.p.segment_min_run);
    let chain = &dec.unit_chain;
    fold_interrupted_open_run(segs, (&mut counts, chain), at);
    let extra = fold_spelled_end_run(segs, mask, (&mut counts, chain), at);
    let ambiguous = !env.locus.orientation_flip && literal_ambiguous(segs, (&counts, tail), at);
    let at3 = (from_seg0, env.p.segment_min_run, env.p.min_anchor_bp);
    let into = tail_into_literal(cb, (&counts, tail), from_seg0, env)
        || reads_into_uncounted_run(segs, mask, (&counts, chain, tail.len()), at3);
    (counts, extra, ambiguous, into)
}
