//! Single-read guards on a short-read call (`"read_guard"` JSON section, WS-7S): an enclosing
//! read no grid allele explains is an artefact at a floor, not a new allele; a flanking
//! partial whose run outgrows an allele by more than stutter is near-impossible under it.

use serde::{Deserialize, Serialize};

/// The `"read_guard"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ReadGuardParams {
    /// An enclosing read's background rate is at least this share of its best grid rate
    /// (`1e-3`): one chimeric read (FXS 30/30 with one 22-unit read, `MC` `18_4` on no
    /// haplotype) no longer founds an allele at `PASS`; `0` turns it off.
    pub enclosing_outlier_frac: f64,
    /// Other enclosing reads a lone read needs to be an outlier among (`3`): SCA2 22/32 at
    /// 30x drew one 22 and two 32 reads, a true allele the floor cost its `PASS`.
    pub enclosing_outlier_min_others: usize,
    /// A partial run longer than an allele by more than this many units (`3`: stutter stays
    /// stutter) is not a stutter read of it (C9 13/23 called 13/13 on a 22-unit partial).
    pub long_partial_gap_units: u32,
    /// Weight floor of such a partial under that allele, where below `short_floor_eps` (`1`:
    /// off; `1e-4`: the C9 13/13 and FXS 30/34 wrong `PASS` drop). Per genotype (`few_long`):
    /// a 5-10 % mosaic expansion's many long partials keep the hom (`short_mosaic_tests`).
    pub long_partial_floor: f64,
}

impl ReadGuardParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        enclosing_outlier_frac: 1e-3,
        enclosing_outlier_min_others: 3,
        long_partial_gap_units: 3,
        long_partial_floor: 1e-4,
    };

    /// Validation rules: the outlier share in `[0, 1)`, the long-partial floor in `(0, 1]`.
    pub(super) fn rules(&self) -> [(&'static str, bool); 2] {
        [
            (
                "read_guard.enclosing_outlier_frac in [0, 1)",
                (0.0..1.0).contains(&self.enclosing_outlier_frac),
            ),
            (
                "read_guard.long_partial_floor in (0, 1]",
                self.long_partial_floor > 0.0 && self.long_partial_floor <= 1.0,
            ),
        ]
    }

    /// Raises each of the first `n_enc` background rates to `enclosing_outlier_frac` of that
    /// read's best rate over the `(count, rates)` grid points, for a read whose best count is
    /// over a unit below every other enclosing read's: two reads found a short allele, one does
    /// not. Not on every read (an 18+7 / 40+10 compound's long allele drifted to 72 units), nor
    /// on a lone longer read (a 5 % mosaic 45 on 19/19 lost its pathogenic band).
    pub(super) fn floor_enclosing<'a>(
        &self,
        frd: &mut [f64],
        n_enc: usize,
        points: &(impl Iterator<Item = (u32, &'a [f64])> + Clone),
    ) {
        let best: Vec<(f64, u32)> = (0..n_enc.min(frd.len()))
            .map(|i| {
                let at = points
                    .clone()
                    .filter_map(|(c, r)| r.get(i).map(|&x| (x, c)));
                at.fold((0.0, 0), |a, b| if b.0 > a.0 { b } else { a })
            })
            .collect();
        if best.len() <= self.enclosing_outlier_min_others {
            return;
        }
        for (i, &(rate, c)) in best.iter().enumerate() {
            // Shorter than every other read: an allele that short is the easiest to enclose.
            if best
                .iter()
                .filter(|&&(_, o)| o <= c.saturating_add(1))
                .count()
                == 1
            {
                frd[i] = frd[i].max(self.enclosing_outlier_frac * rate);
            }
        }
    }

    /// The too-short weight floor of a partial run of `run_units` under an allele of `repcn`:
    /// `floor`, or `long_partial_floor` past `long_partial_gap_units` of stutter.
    pub(super) fn partial_floor(&self, floor: f64, run_units: u32, repcn: u32) -> f64 {
        if self.long_under(run_units, repcn) {
            floor.min(self.long_partial_floor)
        } else {
            floor
        }
    }

    /// Whether a partial run of `run_units` outgrows an allele of `repcn` past stutter.
    pub(super) fn long_under(&self, run_units: u32, repcn: u32) -> bool {
        run_units > repcn.saturating_add(self.long_partial_gap_units)
    }

    /// Whether a genotype whose longest allele is `top` takes the long floor on its partial
    /// `runs`: some outgrow `top`, but fewer than `min_reads` (`mosaic_min_reads`), the support
    /// a mosaic component needs. More are a mosaic expansion's (5-10 % on a hom), which the
    /// share fit after the MAP absorbs: they keep `short_floor_eps`.
    pub(super) fn few_long(&self, runs: &[u32], top: u32, min_reads: u32) -> bool {
        let n = runs.iter().filter(|&&r| self.long_under(r, top)).count();
        self.long_partial_floor < 1.0 && n > 0 && n < usize::try_from(min_reads).unwrap_or(0)
    }
}

impl Default for ReadGuardParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

#[cfg(test)]
#[path = "read_guard_tests.rs"]
mod tests;
