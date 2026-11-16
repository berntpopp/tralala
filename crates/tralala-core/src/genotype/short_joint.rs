//! Joint `(count, length)` states on mixed unit-length branches (HipSTR-style stutter kernel).
//!
//! Interleaved units (FAME8 `TTTTA`/`TA`/`TTA`) let two alleles share a unit count at different
//! lengths (89 and 99 bp, both 21 units), which a count-indexed state cannot separate. Where the
//! enclosing reads show that, observed `(count, bp)` clusters become states, and an enclosing
//! read's count stutter `S(k)` is split over its bp offset: `S(k) · B_k(δ)`, `Σ_δ B_k(δ) = 1`.

use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::params::ShortModelParams;
use crate::genotype::short_grid::ActiveBranch;
use crate::num::{i64_to_f64, usize_to_f64};

/// `(count, bp)` clusters of `branch`'s enclosing reads with `joint_state_min_reads` and
/// `joint_state_min_frac` support; empty unless the unit lengths mix and two kept clusters share
/// a count (only then does the count fail to determine the length: elsewhere the 1-D grid holds).
pub(crate) fn joint_states(
    branch: &ActiveBranch,
    frags: &ClassifiedFragments,
    p: &ShortModelParams,
) -> Vec<(u32, u32)> {
    let Some(b_idx) = branch
        .branch_idx
        .filter(|_| branch.has_mixed_unit_lengths())
    else {
        return Vec::new();
    };
    let mut obs: Vec<(u32, u32)> = frags
        .enclosing
        .iter()
        .filter_map(|e| {
            let (c, _) = e.branch_decomps.get(b_idx).copied().flatten()?;
            Some((c, u32::try_from(e.repeat_seq.len()).ok()?))
        })
        .collect();
    obs.sort_unstable();
    let need = usize_to_f64(obs.len()) * p.joint_state_min_frac;
    let kept: Vec<(u32, u32)> = clusters(&obs, p.joint_bp_merge)
        .into_iter()
        .filter(|&(_, n)| n >= p.joint_state_min_reads && usize_to_f64(n) >= need)
        .map(|(s, _)| s)
        .collect();
    let collide = kept.windows(2).any(|w| w[0].0 == w[1].0);
    if collide { kept } else { Vec::new() }
}

/// Sorted `(count, bp)` reads chained into clusters (same count, bp steps within `merge`), each
/// as its modal bp (smallest on ties) and read count.
fn clusters(obs: &[(u32, u32)], merge: u32) -> Vec<((u32, u32), usize)> {
    let mut out = Vec::new();
    let mut start = 0;
    for i in 1..=obs.len() {
        let breaks = obs
            .get(i)
            .is_none_or(|&(c, l)| c != obs[i - 1].0 || l - obs[i - 1].1 > merge);
        if !breaks {
            continue;
        }
        let run = &obs[start..i];
        let mut modal = (0, run[0]);
        for x in run.chunk_by(|a, b| a == b) {
            if x.len() > modal.0 {
                modal = (x.len(), x[0]);
            }
        }
        out.push((modal.1, run.len()));
        start = i;
    }
    out
}

/// `K(x)`: a read's bp offset from its tract, `1 - ε` at 0, else `ε` split over a two-sided
/// geometric (decay `λ`).
fn bp_noise(x: i64, p: &ShortModelParams) -> f64 {
    if x == 0 {
        return 1.0 - p.joint_bp_eps;
    }
    let q = (-p.joint_bp_decay).exp();
    let d = i64_to_f64(x.saturating_abs());
    p.joint_bp_eps * 0.5 * (1.0 - q) * q.powf(d - 1.0)
}

/// `B_k(δ)`: bp offset `δ` of a read `k` units off its state; a `k`-unit slip is `k` copies of
/// one unit (each of `unit_lens` alike), or a re-tiling that keeps the bp.
pub(crate) fn bp_kernel(k: i64, delta: i64, unit_lens: &[u32], p: &ShortModelParams) -> f64 {
    if k == 0 || unit_lens.is_empty() {
        return bp_noise(delta, p);
    }
    let w = 1.0 / usize_to_f64(unit_lens.len());
    let slip: f64 = unit_lens
        .iter()
        .map(|&u| w * bp_noise(delta - k * i64::from(u), p))
        .sum();
    (1.0 - p.joint_retile_rate) * slip + p.joint_retile_rate * bp_noise(delta, p)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kernel_sums_to_one_over_bp_offsets() {
        let p = ShortModelParams::default();
        for k in [-2_i64, -1, 0, 1, 3] {
            let s: f64 = (-200..=200)
                .map(|d| bp_kernel(k, d, &[5, 2, 3, 5], &p))
                .sum();
            assert!((s - 1.0).abs() < 1e-9, "k {k}: {s}");
        }
    }

    /// Equal bp, one unit apart (T3): only a re-tiling explains it, far below a matching slip.
    #[test]
    fn kernel_keeps_equal_length_counts_apart() {
        let p = ShortModelParams::default();
        let u = [5, 2, 3, 5];
        assert!(bp_kernel(1, 0, &u, &p) < 0.05 * bp_kernel(1, 2, &u, &p));
        assert!(bp_kernel(0, 10, &u, &p) < 1e-4 * bp_kernel(0, 0, &u, &p));
    }

    #[test]
    fn clusters_chain_one_bp_and_split_counts() {
        let obs = [(21, 89), (21, 89), (21, 98), (21, 99), (21, 99), (22, 99)];
        let got = clusters(&obs, 1);
        assert_eq!(got, vec![((21, 89), 2), ((21, 99), 3), ((22, 99), 1)]);
    }
}
