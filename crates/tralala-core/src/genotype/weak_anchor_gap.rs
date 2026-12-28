//! Gap-aware far flank (`WS-2M`): flanking microsatellites stutter, so a partial's overhang
//! may carry an indel against the reference flank. Compared base for base, a TBX1 read with a
//! 12 bp `(CAC)n` deletion fitted a 3-unit-shorter allele (+47 nats) and missed the true one
//! (-123). Each overhang may instead place one indel of up to `far_flank_max_indel_bp`, for
//! `far_flank_indel_llr`, behind at least `far_flank_indel_min_flank_bp` junction-side bases
//! that read as flank on their own (nearer, an indel is another allele length).

use super::EndScorer;
use crate::genotype::params::ShortModelParams;

/// Raises each `far[b]`, the gap-free ratio of the `b` overhang bases against `flank`
/// (`at_start`: the read's first bases against the left flank, else its last against the
/// right), to its best one-indel placement when that scores higher.
pub(super) fn add_flank_indels(
    sc: &EndScorer,
    flank: &[u8],
    (at_start, far): (bool, &mut [f64]),
    p: &ShortModelParams,
) {
    let k = p.far_flank_max_indel_bp;
    let view = Diagonals::new(
        sc,
        flank,
        (at_start, far.len().saturating_sub(1).saturating_add(k)),
    );
    for (b, x) in far.iter_mut().enumerate() {
        if let Some(gain) = view.best_indel_gain(b, (k, p.far_flank_indel_min_flank_bp)) {
            *x = x.max(view.gap_free(b) + gain - p.far_flank_indel_llr);
        }
    }
}

/// The overhang in junction-last order (read base `v`, flank base `w`, the junction after
/// both): `prefix` packs all diagonals `t = 0..=len` flat (`offsets[t]..offsets[t+1]`), where
/// row `t` entry `s` sums the ratios of read bases `0..s` against flank bases `v + t`, and
/// `ins[s]` sums the inserted-base ratios of read bases `0..s`.
struct Diagonals {
    len: usize,
    prefix: Vec<f64>,
    offsets: Vec<usize>,
    ins: Vec<f64>,
}

impl Diagonals {
    /// The last `span` flank bases (all an overhang of `b` with a `k` bp indel reaches).
    fn new(sc: &EndScorer, flank: &[u8], (at_start, span): (bool, usize)) -> Self {
        let n = sc.base.len();
        let len = span.min(flank.len());
        let read = |v: usize| if at_start { v } else { n - 1 - v };
        let fl = |w: usize| {
            if at_start {
                flank[flank.len() - len + w]
            } else {
                flank[len - 1 - w]
            }
        };
        let mut offsets = Vec::with_capacity(len + 2);
        let cap = (len + 1) * (len.min(n) + 1);
        let mut prefix = Vec::with_capacity(cap.min((((len + 1) * (len + 2)) >> 1) + len + 1));
        for t in 0..=len {
            offsets.push(prefix.len());
            prefix.push(0.0);
            let mut acc = 0.0;
            for v in 0..(len - t).min(n) {
                acc += sc.lr(read(v), fl(v + t));
                prefix.push(acc);
            }
        }
        offsets.push(prefix.len());
        let mut ins = Vec::with_capacity(n + 1);
        ins.push(0.0);
        let mut acc = 0.0;
        for v in 0..n {
            acc += sc.ins(read(v));
            ins.push(acc);
        }
        Self {
            len,
            prefix,
            offsets,
            ins,
        }
    }

    #[inline]
    fn row(&self, t: usize) -> &[f64] {
        &self.prefix[self.offsets[t]..self.offsets[t + 1]]
    }

    /// Gap-free ratio of the `b` overhang bases (diagonal `len - b`).
    fn gap_free(&self, b: usize) -> f64 {
        self.row(self.len - b)[b]
    }

    /// Best gain over [`Self::gap_free`] of one deletion or insertion of `1..=k` bp between
    /// the overhang's far part and its junction-side part, which must hold `min_flank` or more
    /// bases and read as flank on its own (ratio above 0); `None` without such a split.
    fn best_indel_gain(&self, b: usize, (k, min_flank): (usize, usize)) -> Option<f64> {
        let t = self.len.checked_sub(b)?;
        let far_end = b.checked_sub(min_flank)?;
        let near = self.row(t);
        let near_b = near[b];
        let max_del = k.min(t);
        let max_ins = k.min(far_end).min(self.len - t);
        let mut best: Option<f64> = None;
        for (s, &near_s) in near.iter().enumerate().take(far_end + 1) {
            if near_b <= near_s {
                continue;
            }
            for d in 1..=max_del {
                let g = self.row(t - d)[s] - near_s;
                best = Some(best.map_or(g, |cur| cur.max(g)));
            }
            let ins_s = self.ins[s];
            for d in 1..=max_ins.min(s) {
                let g = self.row(t + d)[s - d] + ins_s - self.ins[s - d] - near_s;
                best = Some(best.map_or(g, |cur| cur.max(g)));
            }
        }
        best
    }
}
