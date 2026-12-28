//! ws-46c: an enclosing read whose end lies inside a periodic flank run beside the tract counts
//! softly. A sample flank SNV that turns the run's first unit into the motif (tgedge2
//! `(TG)14|(AG)13`, read `(TG)15(AG)12`) reads, up to the run's end, as one more unit: such a
//! read fits `c` exactly and `c - 1` with the moved unit's substitution. That substitution is the
//! sample's, shared by every read and paid once per locus, not per read, so the read's likelihood
//! is the same under both counts: it weighs them equally and the reads past the run decide.
//! A flank periodic in a few units ties a few units: `AGAC|(AC)8` with the flank SNV `G>C`
//! reads, within a few bp of that flank, as `(AC)10` exactly (#111 `chr11:130407484`, 8/10).
//! Such a tie stands only when its other count is the reference length (the SNV's haplotype,
//! as #105 keeps it on long reads): beside a `TTTC` flank every `(TC)n` read ties `n - 2` with
//! no SNV at all, and a real 18/20 het drifted to 16/20 (`chr18:32601851`).

use crate::catalog::LocusSpec;
use crate::genotype::fragment::{ClassifyEnv, EnclosingFrag};
use crate::genotype::fragment_anchor::{ReadAnchorHit, hamming_mismatches};
use crate::num::nearest_units;

/// Units from the read's hard-junction count to its other count (`±1` up to
/// `±junction_refine_max_units`, the fewest first) when one junction is ambiguous ([`side_alt`];
/// the right junction first), else `None`. Single-motif loci only.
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
    let ref_bp = usize::try_from(locus.ref_len_bp()).unwrap_or(usize::MAX);
    let geom = |u: usize| {
        (
            u,
            fr.edge_flank_slack,
            env.p.junction_refine_max_units,
            ref_bp,
        )
    };
    let [unit] = &locus.motifs_ref_oriented[..] else {
        return None;
    };
    let (u, seq) = (unit.len(), &hit.seq_plus);
    let (left, right) = env.ref_ctx.flanks(locus);
    if u == 0 || rs > seq.len() {
        return None;
    }
    let rev = |s: &[u8]| s.iter().rev().copied().collect::<Vec<u8>>();
    side_alt(seq, (le, rs), right, geom(u)).or_else(|| {
        let m = seq.len();
        let left_tail = &left[left.len().saturating_sub(m)..];
        side_alt(&rev(seq), (m - rs, m - le), &rev(left_tail), geom(u))
    })
}

/// The right junction `j` of the tract `seq[t0..j]` (`flank`: the right flank) moved by `d` units,
/// `|d| <= max_units` (`|d| > 1` only onto the reference's `ref_bp`), fits as well: the `|d|`
/// units between the two junctions repeat the
/// tract's previous `|d|`, differ from the flank's first `|d|` units in `1..=slack` bases, and
/// the read ends where the flank is still periodic with their length, so its bases past them
/// compare alike either way.
fn side_alt(
    seq: &[u8],
    (t0, j): (usize, usize),
    flank: &[u8],
    (u, slack, max_units, ref_bp): (usize, usize, usize, usize),
) -> Option<i32> {
    let fits = |d: i32| {
        let width = u * usize::try_from(d.unsigned_abs()).unwrap_or(usize::MAX);
        let other_bp = if d < 0 {
            (j - t0).checked_sub(width)
        } else {
            Some(j - t0 + width)
        };
        if d.unsigned_abs() > 1 && other_bp != Some(ref_bp) {
            return false;
        }
        let at = if d < 0 { j.checked_sub(width) } else { Some(j) };
        let Some(at) = at.filter(|&x| x >= t0 + width && x + width <= seq.len()) else {
            return false;
        };
        let (moved, rest) = (&seq[at..at + width], seq.len() - at - width);
        let mm = hamming_mismatches(moved, flank.get(..width).unwrap_or_default());
        moved == &seq[at - width..at]
            && (1..=slack).contains(&mm)
            && flank.len() >= width + rest
            && flank[..rest] == flank[width..width + rest]
    };
    (1..=i32::try_from(max_units.max(1)).unwrap_or(1))
        .flat_map(|m| [-m, m])
        .find(|&d| fits(d))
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
