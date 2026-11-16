//! Chance-level repeat edges (WS-2K): read bases at a repeat piece's end (next to a flank, a clip
//! or the read end) that a degenerate motif absorbs as units although they fit it no better than
//! flank-composition sequence does. A `GCN` unit matches random sequence 1 in 16 times (any third
//! base), so a 30 bp junk insertion reads as 10 `GCN` units. Base qualities are not used: junk
//! read ends at Q30 are common in real data, and a quality shift must not move the call.

use crate::catalog::{CompiledSegment, LocusSpec};
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::LocusRefContext;
use crate::genotype::weak_anchor::edge_units;
use crate::seq::{iupac_mask, revcomp_bytes};

/// Allowed-base masks per unit phase of the locus repeat at each end (`[left, right]` on the
/// locus `+` strand; empty: that end is never cut), the flanks' base composition, and per end
/// the reference repeat's own best cut score, which a read must beat by the threshold.
#[derive(Debug, Clone, Default)]
pub(crate) struct EdgeChance {
    masks: [Vec<u8>; 2],
    comp: [f64; 4],
    ref_offset: [f64; 2],
}

impl EdgeChance {
    /// The model of `locus`. An end the reference repeat itself partly fails (catalogue padding,
    /// a literal or `CTT` next to the flank) sets that end's offset to the reference's score.
    pub(crate) fn new(locus: &LocusSpec, ref_ctx: &LocusRefContext, p: &ShortModelParams) -> Self {
        let (lf, rf) = ref_ctx.flanks(locus);
        let mut counts = [1.0_f64; 4];
        for &b in lf.iter().chain(rf) {
            let m = iupac_mask(b);
            if m.is_power_of_two() {
                counts[m.trailing_zeros() as usize] += 1.0;
            }
        }
        let total: f64 = counts.iter().sum();
        let mut model = Self {
            masks: [side_masks(locus, 0), side_masks(locus, 1)],
            comp: counts.map(|c| c / total),
            ref_offset: [0.0; 2],
        };
        let (s, e) = (lf.len(), ref_ctx.ref_window.len() - rf.len());
        let ref_rep = ref_ctx.ref_window.get(s..e).unwrap_or(&[]);
        model.ref_offset = [0, 1].map(|side| model.best_cut(ref_rep, side, p).0);
        model
    }

    /// Bases at the start (`side` 0, next to the left flank) or end (1) of a `+`-strand repeat
    /// piece that are no repeat: [`Self::best_cut`] if its score beats the reference end's by
    /// `edge_chance_min_llr`; else 0.
    pub(crate) fn cut_bp(&self, seq: &[u8], side: usize, p: &ShortModelParams) -> usize {
        let (llr, bp) = self.best_cut(seq, side, p);
        if llr >= p.edge_chance_min_llr + self.ref_offset[side] {
            bp
        } else {
            0
        }
    }

    /// `(score, bp)` of the end stretch whose cut (it chance, the rest repeat at any unit phase)
    /// best beats both the whole piece and the stretch itself as repeat; `(0, 0)` if none does.
    /// Every base has the error `weak_anchor_base_err` (no qualities: Q30 junk ends are real,
    /// a quality shift must not move calls), so that floor also sets the cost of a mismatch.
    fn best_cut(&self, seq: &[u8], side: usize, p: &ShortModelParams) -> (f64, usize) {
        let masks = &self.masks[side];
        let (per, n) = (masks.len(), seq.len());
        if per == 0 {
            return (0.0, 0);
        }
        let e = p.weak_anchor_base_err;
        // llrs[d][phase], d counted from the cut end.
        let llrs: Vec<Vec<f64>> = (0..n)
            .map(|d| {
                let i = if side == 0 { d } else { n - 1 - d };
                let llr = |ph: usize| self.base_llr(seq[i], masks[(i + ph) % per], e);
                (0..per).map(llr).collect()
            })
            .collect();
        // Kept piece repeat at phase `ph`, cut stretch chance, against the whole piece repeat at
        // its best phase (`min_ph total - kept[ph]`), and the stretch against itself as repeat
        // at its best phase with at most one shift (`cut[0]` none yet, `cut[1]` after it): an
        // indel shifts the phase of the bases past it, not their fit.
        let mut kept: Vec<f64> = (0..per)
            .map(|ph| llrs.iter().map(|l| l[ph]).sum())
            .collect();
        let mut cut = [vec![0.0_f64; per], vec![0.0_f64; per]];
        let min = |v: &[f64]| v.iter().copied().fold(f64::INFINITY, f64::min);
        let whole = min(&kept);
        let mut best = (0.0_f64, 0_usize);
        for (d, l) in llrs.iter().enumerate() {
            let switch = min(&cut[0]) + p.edge_chance_phase_switch_llr;
            for ph in 0..per {
                kept[ph] -= l[ph];
                cut[0][ph] += l[ph];
                cut[1][ph] = cut[1][ph].min(switch) + l[ph];
            }
            let llr = (whole - min(&kept)).min(min(&cut[0]).min(min(&cut[1])));
            if llr > best.0 {
                best = (llr, d + 1);
            }
        }
        best
    }

    /// `ln P(b | chance) - ln P(b | repeat)` of one base with error `e` at a phase allowing `mask`.
    fn base_llr(&self, b: u8, mask: u8, e: f64) -> f64 {
        let (bm, k) = (iupac_mask(b), mask.count_ones());
        if !bm.is_power_of_two() || k == 0 || k >= 4 {
            return 0.0;
        }
        let chance: f64 = (0..4)
            .filter(|j| mask >> j & 1 == 1)
            .map(|j| self.comp[j])
            .sum();
        let hit = (1.0 - e) + e * f64::from(k - 1) / 3.0;
        if bm & mask == 0 {
            ((1.0 - chance) / (1.0 - hit)).ln()
        } else {
            (chance / hit).ln()
        }
    }
}

/// Per-phase base masks of every repeat unit of the locus (`+` strand) for the end next to the
/// `side` flank, empty unless every branch has a repeat there and all units share one length.
/// Every unit, not only the edge's: a partial's far end may lie in another segment (the `CAG`
/// tract of a long HTT partial, whose far edge is `CCG`).
fn side_masks(locus: &LocusSpec, side: usize) -> Vec<u8> {
    let flip = locus.orientation_flip;
    let pack_side = if flip { 1 - side } else { side };
    if locus
        .branches
        .iter()
        .any(|b| edge_units(&b.segments)[pack_side].is_empty())
    {
        return Vec::new();
    }
    let mut masks: Vec<u8> = Vec::new();
    for seg in locus.branches.iter().flat_map(|b| &b.segments) {
        let CompiledSegment::Repeat { units, .. } = seg else {
            continue;
        };
        for u in units {
            let u = if flip {
                revcomp_bytes(&u.seq)
            } else {
                u.seq.clone()
            };
            if masks.is_empty() {
                masks = vec![0; u.len()];
            }
            if u.len() != masks.len() {
                return Vec::new();
            }
            for (m, &c) in masks.iter_mut().zip(&u) {
                *m |= iupac_mask(c);
            }
        }
    }
    masks
}

/// Far-flank ratios of a tail whose far `k` bases were cut: an allele within the cut keeps the
/// whole remaining tail (weight 1), a shorter one keeps the uncut tail's ratio.
pub(crate) fn shift_far_llrs(far: Vec<f64>, k: usize) -> Vec<f64> {
    if k == 0 || far.is_empty() {
        return far;
    }
    let mut out = vec![0.0];
    out.extend_from_slice(far.get(k + 1..).unwrap_or(&[]));
    out
}

#[cfg(test)]
#[path = "edge_chance_tests.rs"]
mod tests;
