//! The per-genotype long-partial floor of the short-read model (`read_guard`, WS-7U).

use super::ModelTables;
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::params::ShortModelParams;

/// Model params of a partial's rate: `short_floor_eps` only (the table's), and the long floor.
pub(super) type PartialFloors<'a> = (&'a ShortModelParams, &'a ShortModelParams);

/// First partial's fragment index and every partial's run (`ModelTables::partial_runs`).
pub(super) fn partial_runs(frags: &ClassifiedFragments) -> (usize, Vec<u32>) {
    let first = frags.enclosing.len() + frags.spanning_pairs.len();
    (
        first,
        frags
            .flanking_partials
            .iter()
            .map(|f| f.min_units)
            .collect(),
    )
}

impl ModelTables {
    /// The longest allele of `indices` when the genotype takes the long floor (`few_long`). Only
    /// a hom's long partials may be a mosaic's: a het's (FXS 30/40 as 30/34) always take it.
    /// ponytail: a count gate, coupled to `mosaic_min_reads`: two or more long partials on a hom
    /// fall back to `short_floor_eps` (0.05) whatever their share; scoring hom + best mosaic
    /// share per genotype would replace it if a hom wrong `PASS` with 2+ such reads turns up.
    pub(super) fn long_top(&self, indices: &[usize]) -> Option<u32> {
        let top = indices.iter().map(|&i| self.points[i].repcn).max()?;
        let hom = indices.iter().all(|&i| self.points[i].repcn == top);
        let min = if hom {
            self.params.mosaic_min_reads
        } else {
            u32::MAX
        };
        let guard = &self.params.read_guard;
        guard
            .few_long(&self.partial_runs.1, top, min)
            .then_some(top)
    }

    /// Rate of fragment `f_i` at point `g_i`: at the long floor if it outgrows `top`.
    pub(super) fn tuple_rate(&self, g_i: usize, f_i: usize, top: Option<u32>) -> f64 {
        let pt = &self.points[g_i];
        let (first, runs) = (self.partial_runs.0, &self.partial_runs.1);
        let run = f_i.checked_sub(first).and_then(|i| runs.get(i));
        let long = top
            .zip(run)
            .is_some_and(|(t, &r)| self.params.read_guard.long_under(r, t));
        let at = long.then(|| pt.long_rates.binary_search_by_key(&f_i, |e| e.0).ok());
        at.flatten()
            .map_or(pt.frag_rates[f_i], |j| pt.long_rates[j].1)
    }
}

#[cfg(test)]
#[path = "short_long_floor_tests.rs"]
mod tests;
