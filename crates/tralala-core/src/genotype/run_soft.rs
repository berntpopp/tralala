//! ws-46c: an enclosing read whose end lies inside a periodic flank run beside the tract counts
//! softly. A sample flank SNV that turns the run's first unit into the motif (tgedge2
//! `(TG)14|(AG)13`, read `(TG)15(AG)12`) reads, up to the run's end, as one more unit: such a
//! read fits `c` exactly and `c - 1` with the moved unit's substitution. That substitution is the
//! sample's, shared by every read and paid once per locus, not per read, so the read's likelihood
//! is the same under both counts: it weighs them equally and the reads past the run decide.

use crate::catalog::LocusSpec;
use crate::genotype::fragment::{ClassifyEnv, EnclosingFrag};
use crate::genotype::fragment_anchor::{ReadAnchorHit, hamming_mismatches};
use crate::num::nearest_units;

/// Units from the read's hard-junction count to its other count (`-1` or `+1`) when one junction
/// is ambiguous ([`side_alt`]; the right junction first), else `None`. Single-motif loci only.
/// ponytail: one side; a read ambiguous at both junctions keeps only its right side's other count.
pub(super) fn run_alt(
    hit: &ReadAnchorHit,
    (le, rs): (usize, usize),
    env: &ClassifyEnv<'_>,
) -> Option<i32> {
    let (locus, fr) = (env.locus, env.p.flank_realign);
    if !fr.soft_run_count {
        return None;
    }
    let slack = fr.edge_flank_slack;
    let [unit] = &locus.motifs_ref_oriented[..] else {
        return None;
    };
    let (u, seq) = (unit.len(), &hit.seq_plus);
    let (left, right) = env.ref_ctx.flanks(locus);
    if u == 0 || rs > seq.len() {
        return None;
    }
    let rev = |s: &[u8]| s.iter().rev().copied().collect::<Vec<u8>>();
    side_alt(seq, (le, rs), right, (u, slack)).or_else(|| {
        let m = seq.len();
        side_alt(&rev(seq), (m - rs, m - le), &rev(left), (u, slack))
    })
}

/// The right junction `j` of the tract `seq[t0..j]` (`flank`: the right flank) moved by `d` units
/// fits as well: the unit between the two junctions repeats the tract's previous unit, differs
/// from the flank's first unit in `1..=slack` bases, and the read ends where the flank is still
/// periodic with the unit's length, so its bases past the moved unit compare alike either way.
fn side_alt(
    seq: &[u8],
    (t0, j): (usize, usize),
    flank: &[u8],
    (u, slack): (usize, usize),
) -> Option<i32> {
    [-1_i32, 1].into_iter().find(|&d| {
        let a = if d < 0 { j.checked_sub(u) } else { Some(j) };
        let Some(a) = a.filter(|&a| a >= t0 + u && a + u <= seq.len()) else {
            return false;
        };
        let (unit, n) = (&seq[a..a + u], seq.len() - a - u);
        let mm = hamming_mismatches(unit, flank.get(..u).unwrap_or_default());
        unit == &seq[a - u..a]
            && (1..=slack).contains(&mm)
            && flank.len() >= u + n
            && flank[..n] == flank[u..u + n]
    })
}

/// Keeps an ambiguous read's other count only when some unambiguous enclosing read counts it:
/// without such a read the sample variant has no support beyond the per-locus prior, and the
/// read keeps its hard count.
pub(super) fn settle(enclosing: &mut [EnclosingFrag], locus: &LocusSpec) {
    let u = locus.motifs_ref_oriented.first().map_or(1, Vec::len);
    let count = |e: &EnclosingFrag| {
        nearest_units(
            i64::try_from(e.repeat_seq.len()).unwrap_or(i64::MAX),
            i64::try_from(u).unwrap_or(1),
        )
    };
    let resolved: Vec<i64> = enclosing
        .iter()
        .filter(|e| e.run_alt.is_none())
        .map(count)
        .collect();
    for e in enclosing.iter_mut() {
        let alt = e.run_alt.map(|d| count(e) + i64::from(d));
        if alt.is_some_and(|a| !resolved.contains(&a)) {
            e.run_alt = None;
        }
    }
}

#[cfg(test)]
#[path = "run_soft_tests.rs"]
mod tests;
