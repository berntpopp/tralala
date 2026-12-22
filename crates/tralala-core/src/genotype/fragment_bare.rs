//! Bare lower-bound partials (ws-24): a flank-anchored read whose adapter clip leaves a tail
//! that does not decode stays the locus's own read, with no units and no overhang.

use super::{ClassifyEnv, FlankingPartialFrag, ReadAnchorHit, tail_flank};

/// The read anchored by `hit` with its adapter-clipped tail `seq_plus[kept]` undecoded: `None`
/// when that tail is under `partial_min_tail_bp` (or a unit), as its adapter-free twin gets.
/// Overhang 0, so it never beats a decoded mate or widens a partial bound.
pub(super) fn bare_partial(
    hit: &ReadAnchorHit,
    kept: (usize, usize),
    (left, mapq): (bool, u8),
    env: &ClassifyEnv<'_>,
) -> Option<FlankingPartialFrag> {
    let min_tail = (env.locus.primary_motif_len as usize).max(env.p.partial_min_tail_bp);
    if kept.1.saturating_sub(kept.0) < min_tail {
        return None;
    }
    let branch_id = env.locus.branches.first().map(|b| b.id.clone());
    Some(FlankingPartialFrag {
        min_units: 0,
        overhang_bp: 0,
        mapq,
        branch_id: branch_id.unwrap_or_default(),
        segments: Vec::new(),
        from_seg0: left != env.locus.orientation_flip,
        far_llrs: Vec::new(),
        closes_count: false,
        crosses_literal: false,
        // Undecoded: no branch fits, so it never votes on a class (ws-28).
        branch_lns: Vec::new(),
        class_fit: Vec::new(),
        units: Vec::new(),
        unique_anchor: env.unique.is_unique(tail_flank(hit, kept, left)),
        ev: None,
        open_end: None,
    })
}
