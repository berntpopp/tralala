//! Junction refinement of a placed flank anchor (WS-3L).
//!
//! A probe needs ~20 flank bases. A read holding fewer of a near-motif or periodic flank
//! (TCF4 `(GAG)n|(CAG)n`, FRDA poly-A`|(GAA)n`) can reach that length by reading the first
//! repeat units as flank with mismatches, which drops units from the count. A rescued mate off
//! target has no coordinates to stop it.

use super::{AnchorCtx, AnchorState, hamming_mismatches};
use crate::genotype::flank_realign::FlankRealignMode;

/// Flank bases compared at a candidate junction (the boundary probe length).
const WINDOW_BP: usize = 20;

/// The left junction `le` moved back by up to `max_units` units to the junction with the fewest
/// errors (ties: the latest), counting the `WINDOW_BP` read bases before it against the flank
/// (cut at the read start, at most one error) plus the moved bases against the read's own unit
/// after `le` (at most one error; an error in that unit itself, FRDA v3 read 316 `A16|GATGAA..`,
/// keeps the junction), and only below `le`'s own flank errors. The moved bases must fit the
/// unit strictly better than the flank: a sample SNP in a poly-A flank leaves them one error
/// off either way (review probe: `(GAA)20` called 21-22).
/// Unchanged when `le`'s flank piece matches; never below `min_k` flank bases. Only near-exact
/// fits move it: junk read ends by a degenerate `GCN` unit fit loosely (WS-2K HPE5 15/15).
pub(super) fn refine_left_junction(
    seq: &[u8],
    le: usize,
    flank: &[u8],
    (unit, max_units, min_k): (usize, usize, usize),
) -> usize {
    if unit == 0 || le + unit > seq.len() {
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
    let fit = |j: usize| {
        let moved_flank =
            hamming_mismatches(&seq[j..le], &flank[flank.len().saturating_sub(le - j)..]);
        let (rep, fl) = (rep_mism(j), flank_mism(j));
        (fl <= 1 && rep <= 1 && rep < moved_flank).then_some(fl + rep)
    };
    (lo..le)
        .rev()
        .fold((base, le), |best, j| match fit(j) {
            Some(t) if t < best.0 => (t, j),
            _ => best,
        })
        .1
}

/// [`refine_left_junction`] mirrored for the right junction `rs` (`flank`: the right flank).
pub(super) fn refine_right_junction(
    seq: &[u8],
    rs: usize,
    flank: &[u8],
    geom: (usize, usize, usize),
) -> usize {
    let m = (seq.len().saturating_sub(rs))
        .min(WINDOW_BP)
        .min(flank.len());
    if rs > seq.len() || hamming_mismatches(&seq[rs..rs + m], &flank[..m]) == 0 {
        return rs;
    }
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
    if p.flank_realign.mode == FlankRealignMode::Shadow && (le, rs) != (state.0, state.1) {
        crate::phase::dbg(|| {
            let id = &locus.id;
            let key = String::from_utf8_lossy(&seq[..seq.len().min(24)]);
            format!(
                "flank_refine locus={id} key={key} from={:?} to={:?}",
                (state.0, state.1),
                (le, rs)
            )
        });
    }
    (le, rs, l_bp, r_bp)
}

#[cfg(test)]
#[path = "fragment_anchor_refine_tests.rs"]
mod tests;
