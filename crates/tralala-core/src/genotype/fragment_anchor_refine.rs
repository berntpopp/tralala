//! Junction refinement of a placed flank anchor (WS-3L).
//!
//! A probe needs ~20 flank bases. A read holding fewer of a near-motif or periodic flank
//! (TCF4 `(GAG)n|(CAG)n`, FRDA poly-A`|(GAA)n`) can reach that length by reading the first
//! repeat units as flank with mismatches, which drops units from the count. A rescued mate off
//! target has no coordinates to stop it.

use super::{AnchorCtx, AnchorState, hamming_mismatches};

/// Flank bases compared at a candidate junction (the boundary probe length).
const WINDOW_BP: usize = 20;

/// The left junction `le` moved back by up to `max_units` units to the latest junction where the
/// `WINDOW_BP` read bases before it fit the flank exactly (cut at the read start) and the moved
/// bases fit the read's own unit after `le` up to one error (FRDA read `A16|GAAGATGAA..`).
/// Unchanged when its flank piece already matches; never below `min_k` flank bases. Only a
/// near-exact fit moves it: junk read ends by a degenerate `GCN` unit fit both sides loosely
/// (WS-2K HPE5 panel 15/15 -> 15/16 under a fewest-mismatches rule).
pub(super) fn refine_left_junction(
    seq: &[u8],
    le: usize,
    flank: &[u8],
    (unit, max_units, min_k): (usize, usize, usize),
) -> usize {
    if unit == 0 || le + unit > seq.len() || le > seq.len() {
        return le;
    }
    let flank_mism = |j: usize| {
        let m = j.min(WINDOW_BP).min(flank.len());
        hamming_mismatches(&seq[j - m..j], &flank[flank.len() - m..])
    };
    let base = flank_mism(le);
    if base == 0 {
        return le;
    }
    let rep_mism = |j: usize| {
        (j..le)
            .filter(|&i| seq[i] != seq[le + (unit - (le - i) % unit) % unit])
            .count()
    };
    let lo = le.saturating_sub(max_units * unit).max(min_k);
    (lo..le)
        .rev()
        .find(|&j| flank_mism(j) == 0 && rep_mism(j) <= 1)
        .unwrap_or(le)
}

/// [`refine_left_junction`] mirrored for the right junction `rs` (`flank`: the right flank).
pub(super) fn refine_right_junction(
    seq: &[u8],
    rs: usize,
    flank: &[u8],
    geom: (usize, usize, usize),
) -> usize {
    let rev: Vec<u8> = seq.iter().rev().copied().collect();
    let rev_flank: Vec<u8> = flank.iter().rev().copied().collect();
    let n = seq.len();
    n - refine_left_junction(&rev, n - rs.min(n), &rev_flank, geom)
}

/// Both placed junctions of `state` refined; each anchor's length shrinks by its move.
pub(super) fn refine_junctions(
    seq: &[u8],
    state: AnchorState,
    (left, right): (&[u8], &[u8]),
    (locus, p, _, _): AnchorCtx<'_>,
) -> AnchorState {
    let unit = locus.primary_motif_len as usize;
    let geom = (unit, p.junction_refine_max_units, p.min_rescue_anchor_bp);
    let (mut le, mut rs, mut l_bp, mut r_bp) = state;
    if let Some(l) = le {
        let j = refine_left_junction(seq, l, left, geom);
        (le, l_bp) = (Some(j), l_bp.saturating_sub(l - j));
    }
    if let Some(r) = rs {
        let j = refine_right_junction(seq, r, right, geom);
        (rs, r_bp) = (Some(j), r_bp.saturating_sub(j - r));
    }
    (le, rs, l_bp, r_bp)
}

#[cfg(test)]
#[path = "fragment_anchor_refine_tests.rs"]
mod tests;
