//! Local flank realigner (#53, design B stages 0-1): per-count `ln P(read | L · U^n · R)`.
//!
//! The grammar automaton (`run_base_dp` / `run_unit_viterbi`) keeps only the best path, with no
//! count dimension, so this is the smallest count-banded variant: one Viterbi over the template
//! `L · U^max` whose rows are shared by every count, plus an `R` tail per count. The read is
//! global (every base aligned), the template free at both ends (partial start and end), so the
//! junction is a nuisance maximised per count instead of an input.

use serde::{Deserialize, Serialize};

use super::fragment_anchor::ReadAnchorHit;
use super::types::LocusRefContext;
use crate::automaton::{LN_DEL, LN_INS, qual_emission_ln};
use crate::catalog::LocusSpec;

/// Whether the flank realigner runs (`Shadow`: computed and logged, calls unchanged).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum FlankRealignMode {
    /// Not computed: byte-identical to builds without the realigner.
    #[default]
    Off,
    /// Computed for ambiguous anchors and logged under `TRL_DBG`; calls unchanged.
    Shadow,
}

/// Read bases and their per-base `(ln_match, ln_mismatch)`.
type Read<'a> = (&'a [u8], &'a [(f64, f64)]);

/// One template row: `cur[j]` = best score with `j` read bases aligned through template base `b`.
/// `cur[0] = 0` lets the read start at any template position (partial start).
fn step_row(prev: &[f64], cur: &mut Vec<f64>, b: u8, (read, emis): Read<'_>) {
    cur.clear();
    cur.push(0.0);
    for j in 1..prev.len() {
        let (ln_m, ln_x) = emis[j - 1];
        let diag = prev[j - 1] + if read[j - 1] == b { ln_m } else { ln_x };
        let v = diag.max(prev[j] + LN_DEL).max(cur[j - 1] + LN_INS);
        cur.push(v);
    }
}

/// Backward DP over `tail`: `back[j]` = best score of `read[j..]` entering `tail` at its first
/// base and ending anywhere in it (partial end), plus the best read that starts inside `tail`.
/// Every path into `tail` crosses its first row once, so `max_j row_n[j] + back[j]` is exact.
fn tail_scores(tail: &[u8], (read, emis): Read<'_>) -> (Vec<f64>, f64) {
    let m = read.len();
    let mut next: Vec<f64> = (0..=m)
        .map(|j| LN_INS * f64::from(u32::try_from(m - j).unwrap_or(u32::MAX)))
        .collect();
    let mut cur = vec![0.0; m + 1];
    let mut start_inside = next[0];
    for &b in tail.iter().rev() {
        cur[m] = 0.0;
        for j in (0..m).rev() {
            let (ln_m, ln_x) = emis[j];
            let diag = next[j + 1] + if read[j] == b { ln_m } else { ln_x };
            cur[j] = diag.max(next[j] + LN_DEL).max(cur[j + 1] + LN_INS);
        }
        std::mem::swap(&mut next, &mut cur);
        start_inside = start_inside.max(next[0]);
    }
    (next, start_inside)
}

/// `ln P(read | L · U^n · R)` for `n` in `0..=max_units`: the read is global, the template is
/// free at both ends (the read may start in `L` or the repeat and end in the repeat or `R`).
pub(crate) fn count_profile(
    read: &[u8],
    qual: &[u8],
    (left, unit, right): (&[u8], &[u8], &[u8]),
    max_units: usize,
) -> Vec<f64> {
    let emis: Vec<(f64, f64)> = (0..read.len())
        .map(|j| qual_emission_ln(qual.get(j).copied().unwrap_or(30)))
        .collect();
    let rd = (read, &emis[..]);
    let m = read.len();
    let mut row: Vec<f64> = (0..=m)
        .map(|j| LN_INS * f64::from(u32::try_from(j).unwrap_or(u32::MAX)))
        .collect();
    let mut cur = Vec::with_capacity(m + 1);
    let mut prefix_end = row[m];
    let (back, start_inside) = tail_scores(right, rd);
    let mut out = Vec::with_capacity(max_units + 1);
    for n in 0..=max_units {
        let bases = if n == 0 { left } else { unit };
        for &b in bases {
            step_row(&row, &mut cur, b, rd);
            std::mem::swap(&mut row, &mut cur);
            prefix_end = prefix_end.max(row[m]);
        }
        let through = row
            .iter()
            .zip(&back)
            .map(|(a, b)| a + b)
            .fold(start_inside, f64::max);
        out.push(prefix_end.max(through));
    }
    out
}

/// The lowest count with the maximal likelihood.
pub(crate) fn best_count(profile: &[f64]) -> Option<usize> {
    let mut best: Option<(usize, f64)> = None;
    for (n, &v) in profile.iter().enumerate() {
        if best.is_none_or(|(_, bv)| v > bv) {
            best = Some((n, v));
        }
    }
    best.map(|(n, _)| n)
}

/// Stage-1 shadow: scores a read whose placed anchor is shorter than a full `probe_bp` probe (a
/// rescue, terminal or refined junction) and logs its best count beside the count its hard
/// junctions imply. Single-motif loci only; the hit is never changed.
pub(crate) fn shadow_read(
    hit: &ReadAnchorHit,
    locus: &LocusSpec,
    ref_ctx: &LocusRefContext,
    probe_bp: usize,
) {
    let short = |pos: Option<usize>, bp: usize| pos.is_some() && bp < probe_bp;
    let gated =
        short(hit.left_end, hit.left_anchor_bp) || short(hit.right_start, hit.right_anchor_bp);
    let [unit] = &locus.motifs_ref_oriented[..] else {
        return;
    };
    // ponytail: O(read²) per read; long reads (> 1 kb) are skipped until a banded variant exists.
    if !gated || unit.is_empty() || hit.seq_plus.len() > 1_000 {
        return;
    }
    let (left, right) = ref_ctx.flanks(locus);
    let tpl = (
        &left[left.len().saturating_sub(hit.seq_plus.len())..],
        &unit[..],
        &right[..right.len().min(hit.seq_plus.len())],
    );
    let seq = &hit.seq_plus;
    let prof = count_profile(seq, &hit.qual_plus, tpl, seq.len().div_ceil(unit.len()) + 1);
    let Some(best) = best_count(&prof) else {
        return;
    };
    let u = unit.len();
    let cur = hit
        .left_end
        .zip(hit.right_start)
        .map(|(le, rs)| (2 * rs.saturating_sub(le) + u).div_euclid(2 * u));
    crate::phase::dbg(|| {
        let llr = cur
            .and_then(|c| prof.get(c))
            .map_or(f64::NAN, |v| prof[best] - v);
        let flat = prof.last().is_some_and(|&v| v >= prof[best]);
        let key = String::from_utf8_lossy(&seq[..seq.len().min(24)]);
        format!(
            "flank_realign locus={} key={key} le={:?} rs={:?} lbp={} rbp={} cur={cur:?} best={best} llr={llr:.3} flat={flat}",
            locus.id, hit.left_end, hit.right_start, hit.left_anchor_bp, hit.right_anchor_bp
        )
    });
}

#[cfg(test)]
#[path = "flank_realign_tests.rs"]
mod tests;
