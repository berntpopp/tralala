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
/// both): `prefix[t][s]` sums the ratios of read bases `0..s` against flank bases `v + t`, and
/// `ins[s]` the inserted-base ratios of read bases `0..s`.
struct Diagonals {
    len: usize,
    prefix: Vec<Vec<f64>>,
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
        let prefix = (0..=len)
            .map(|t| {
                let cum = (0..(len - t).min(n)).scan(0.0, |acc, v| {
                    *acc += sc.lr(read(v), fl(v + t));
                    Some(*acc)
                });
                std::iter::once(0.0).chain(cum).collect()
            })
            .collect();
        let cum = (0..n).scan(0.0, |acc, v| {
            *acc += sc.ins(read(v));
            Some(*acc)
        });
        let ins = std::iter::once(0.0).chain(cum).collect();
        Self { len, prefix, ins }
    }

    /// Gap-free ratio of the `b` overhang bases (diagonal `len - b`).
    fn gap_free(&self, b: usize) -> f64 {
        self.prefix[self.len - b][b]
    }

    /// Best gain over [`Self::gap_free`] of one deletion or insertion of `1..=k` bp between
    /// the overhang's far part and its junction-side part, which must hold `min_flank` or more
    /// bases and read as flank on its own (ratio above 0); `None` without such a split.
    fn best_indel_gain(&self, b: usize, (k, min_flank): (usize, usize)) -> Option<f64> {
        let t = self.len.checked_sub(b)?;
        let far_end = b.checked_sub(min_flank)?;
        let near = &self.prefix[t];
        // Junction-side part from read base `s` (to `b`): flank on its own.
        let splits: Vec<usize> = (0..=far_end).filter(|&s| near[b] > near[s]).collect();
        // Deletion: read bases `0..s` sit `d` flank bases further out (diagonal `t - d`).
        let del = (1..=k.min(t)).flat_map(|d| {
            let out = &self.prefix[t - d];
            splits.iter().map(move |&s| out[s] - near[s])
        });
        // Insertion: read bases `s - d..s` are not flank; `0..s - d` sit on diagonal `t + d`.
        let ins = (1..=k.min(far_end))
            .filter(|d| t + d <= self.len)
            .flat_map(|d| {
                let out = &self.prefix[t + d];
                splits
                    .iter()
                    .filter(move |&&s| s >= d)
                    .map(move |&s| out[s - d] + self.ins[s] - self.ins[s - d] - near[s])
            });
        del.chain(ins).reduce(f64::max)
    }
}
