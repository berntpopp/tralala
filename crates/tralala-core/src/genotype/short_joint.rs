//! Joint `(count, length)` states on mixed unit-length branches, scored with the Willems et al.
//! 2017 (HipSTR) single-indel stutter model.
//!
//! Interleaved units (FAME8 `TTTTA`/`TA`/`TTA`) let two alleles share a unit count at different
//! lengths (89 and 99 bp, both 21 units), which a count-indexed state cannot separate. Where the
//! enclosing reads show that, observed `(count, bp)` clusters become states, and an enclosing
//! read's count stutter `S(k)` is split over its bp offset: `S(k) · B_k(δ)`, `Σ_δ B_k(δ) = 1`.
//! Every 1-D state of a mixed branch whose `len_bp` is fit to its reads (`branch_calib`; a
//! single read cannot fit it) scores its reads that way: a read error re-tiles a tract
//! to another count at the same bp, and by count alone such reads back a state `(c - 1,
//! L(c - 1))` no read's length fits (RAI1 98/98 called 20/93 + 21/98).

use std::cmp::Reverse;

use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::params::ShortModelParams;
use crate::genotype::short_grid::ActiveBranch;
use crate::num::{i64_to_f64, usize_to_f64};

/// `(count, bp)` clusters of `branch`'s enclosing reads with `joint_state_min_reads` and
/// `joint_state_min_frac` support, less re-tilings (a cluster at a larger one's bp, another
/// count). Empty unless the unit lengths mix and the 1-D grid misses a cluster: two share a
/// count, or one lies more than `joint_bp_merge` off its count's `len_bp` (the one-slope
/// calibration cannot fit alleles 19/20 units at 95/96 bp; the bp kernel then fails the true
/// count's reads). Also the counts whose 1-D state to drop ([`phantoms`]).
/// ponytail: equal bp at two counts (T3) is read as a re-tiling; separating it needs the
/// sequence (design doc Option B).
pub(crate) fn joint_states(
    branch: &ActiveBranch,
    frags: &ClassifiedFragments,
    p: &ShortModelParams,
) -> (Vec<(u32, u32)>, Vec<u32>) {
    let Some(b_idx) = branch
        .branch_idx
        .filter(|_| branch.has_mixed_unit_lengths())
    else {
        return (Vec::new(), Vec::new());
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
    let kept: Vec<((u32, u32), usize)> = clusters(&obs, p.joint_bp_merge)
        .into_iter()
        .filter(|&(_, n)| n >= p.joint_state_min_reads && usize_to_f64(n) >= need)
        .collect();
    let states = drop_retilings(&kept, |l| branch.units_within(l));
    let collide = states.windows(2).any(|w| w[0].0 == w[1].0);
    let off_grid = |&(c, l): &(u32, u32)| {
        branch
            .len_bp(c)
            .is_none_or(|g| g.abs_diff(l) > p.joint_bp_merge)
    };
    if !collide && !states.iter().any(off_grid) {
        return (Vec::new(), Vec::new());
    }
    let short_unit = branch.unit_seqs.iter().map(Vec::len).min().unwrap_or(0);
    let radius = u32::try_from(short_unit).unwrap_or(0);
    let drop = phantoms(&kept, &states, |c| branch.len_bp(c), radius);
    (states, drop)
}

/// Counts whose 1-D state lies within `radius` bp (the shortest unit) of a dropped re-tiling of
/// theirs: their reads are a kept cluster's tract read another way, and such a state, no read's
/// length, would split it (RAI1 96/96 called 96/98 once the tie at 96 bp kept one count).
fn phantoms(
    kept: &[((u32, u32), usize)],
    states: &[(u32, u32)],
    len_bp: impl Fn(u32) -> Option<u32>,
    radius: u32,
) -> Vec<u32> {
    let dropped = kept.iter().map(|&(s, _)| s).filter(|s| !states.contains(s));
    dropped
        .filter(|&(c, l)| len_bp(c).is_some_and(|g| g.abs_diff(l) <= radius))
        .filter(|&(c, _)| !states.iter().any(|s| s.0 == c))
        .map(|(c, _)| c)
        .collect()
}

/// Clusters less re-tilings: a cluster at another's bp with fewer reads, or as many and a count
/// farther from `grid(bp)` (then the larger count). Equal support at one bp is still one tract
/// read two ways (RAI1 91 bp read as 18 and 19 units by 2 reads each, called 18/19 at 91/91).
fn drop_retilings(kept: &[((u32, u32), usize)], grid: impl Fn(u32) -> u32) -> Vec<(u32, u32)> {
    let key = |&((c, l), n): &((u32, u32), usize)| (n, Reverse(c.abs_diff(grid(l))), Reverse(c));
    let retiled = |s: &((u32, u32), usize)| {
        kept.iter()
            .any(|o| o.0.0 != s.0.0 && o.0.1 == s.0.1 && key(o) > key(s))
    };
    kept.iter()
        .filter(|s| !retiled(s))
        .map(|&(s, _)| s)
        .collect()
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

/// The bp axis of an enclosing read's likelihood on a mixed unit-length 1-D branch: its
/// `(count, bp)` offset `(k, δ)` from a state, given the state's no-slip stutter `S(0)`.
pub(crate) struct BpKernel {
    units: Vec<u32>,
    /// `exp(-joint_bp_decay)`.
    q: f64,
    eps: f64,
    retile: f64,
}

impl BpKernel {
    /// `None` off mixed unit-length branches: there the count fixes the bp.
    pub(crate) fn new(branch: &ActiveBranch, p: &ShortModelParams) -> Option<Self> {
        (branch.branch_idx.is_some() && branch.has_mixed_unit_lengths()).then(|| Self {
            units: branch
                .unit_seqs
                .iter()
                .map(|u| u32::try_from(u.len()).unwrap_or(0))
                .collect(),
            q: (-p.joint_bp_decay).exp(),
            eps: p.joint_bp_eps,
            retile: p.joint_retile_rate,
        })
    }

    /// `K(x)`: a read's bp offset from its tract, `1 - ε` at 0, else `ε` split over a two-sided
    /// geometric (decay `λ`).
    fn noise(&self, x: i64) -> f64 {
        if x == 0 {
            return 1.0 - self.eps;
        }
        let d = i64_to_f64(x.saturating_abs());
        self.eps * 0.5 * (1.0 - self.q) * self.q.powf(d - 1.0)
    }

    /// Factor on the read's count stutter `S(k)`: `(1 - τ) B_k(δ)`, the Willems et al. 2017
    /// (HipSTR) single-indel stutter model (a `k`-unit slip is `k` copies of one unit), plus a
    /// re-tiling `τ K(δ) / (1 - S(0))` that changes the count but keeps the bp. A read error
    /// re-tiles a mixed tract (`TTTTA` read as `TTATA` is `TTA` + `TA`) independently of PCR
    /// stutter, so its count offset borrows only the stutter's shape: `Σ_k S(k) · factor = 1`.
    /// ponytail: each unit length slips alike; the allele's unit share would weight them (only
    /// matters where a short and a long unit both explain a slip, untested so far).
    pub(crate) fn fit(&self, k: i64, delta: i64, s0: f64) -> f64 {
        if k == 0 {
            return (1.0 - self.retile) * self.noise(delta);
        }
        let w = 1.0 / usize_to_f64(self.units.len().max(1));
        let slip: f64 = self
            .units
            .iter()
            .map(|&u| w * self.noise(delta - k * i64::from(u)))
            .sum();
        // No slip mass (stutter_min_slip = 0 at a short state): nothing to spread a re-tile over.
        let retile = if s0 < 1.0 {
            self.noise(delta) / (1.0 - s0)
        } else {
            0.0
        };
        (1.0 - self.retile) * slip + self.retile * retile
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn kernel() -> BpKernel {
        let p = ShortModelParams::default();
        BpKernel {
            units: vec![5, 2, 3, 5],
            q: (-p.joint_bp_decay).exp(),
            eps: p.joint_bp_eps,
            retile: p.joint_retile_rate,
        }
    }

    /// A count stutter `S(k)` summing to 1 over `k`.
    const STUTTER: [(i64, f64); 5] = [(-2, 0.02), (-1, 0.06), (0, 0.85), (1, 0.05), (2, 0.02)];

    #[test]
    fn kernel_sums_to_one_over_count_and_bp_offsets() {
        let kn = kernel();
        let s: f64 = STUTTER
            .iter()
            .map(|&(k, sk)| sk * (-200..=200).map(|d| kn.fit(k, d, 0.85)).sum::<f64>())
            .sum();
        assert!((s - 1.0).abs() < 1e-9, "{s}");
    }

    /// Equal bp, one unit apart (T3): only a re-tiling explains it, far below the read's own
    /// state; a re-tiled read still beats a state its bp misses by 4 (RAI1 phantom `L(c - 1)`).
    #[test]
    fn kernel_keeps_equal_length_counts_apart_but_prefers_retile_to_phantom() {
        let kn = kernel();
        let (s0, s1) = (0.85, 0.05);
        assert!(s1 * kn.fit(1, 0, s0) < 0.01 * s0 * kn.fit(0, 0, s0));
        assert!(kn.fit(0, 10, s0) < 1e-4 * kn.fit(0, 0, s0));
        assert!(s1 * kn.fit(1, 0, s0) > 4.0 * s0 * kn.fit(0, 4, s0));
        assert!(kn.fit(4, 0, 1.0).is_finite() && kn.fit(4, 0, 1.0) < 1.0);
    }

    /// RAI1 91 bp read as 18 and as 19 units by two reads each: one state, the count the grid
    /// puts at 91 bp; a better-supported re-tiling still wins, and other bp stay.
    #[test]
    fn equal_support_retilings_keep_one_count() {
        let grid = |l: u32| (l - 3).div_euclid(5);
        let kept = [((18, 91), 2), ((19, 91), 2), ((21, 103), 2)];
        assert_eq!(drop_retilings(&kept, grid), vec![(18, 91), (21, 103)]);
        let kept = [((18, 91), 2), ((19, 91), 3)];
        assert_eq!(drop_retilings(&kept, grid), vec![(19, 91)]);
    }

    /// A dropped re-tiling `(21, 96)` backs no 1-D state at its count within a short unit of
    /// its bp (`L(21) = 98`, the RAI1 96/96 seed-38 phantom); farther, or kept, it stays.
    #[test]
    fn dropped_retilings_suppress_their_near_one_d_phantom() {
        let len = |c: u32| Some(5 * c - 7);
        let kept = [((20, 96), 3), ((21, 96), 3), ((24, 140), 2)];
        let states = [(20, 96), (24, 140)];
        assert_eq!(phantoms(&kept, &states, len, 2), vec![21]);
        assert_eq!(phantoms(&kept, &states, len, 1), Vec::<u32>::new());
        assert_eq!(
            phantoms(&kept, &[(20, 96), (21, 96)], len, 2),
            Vec::<u32>::new()
        );
    }

    #[test]
    fn clusters_chain_one_bp_and_split_counts() {
        let obs = [(21, 89), (21, 89), (21, 98), (21, 99), (21, 99), (22, 99)];
        let got = clusters(&obs, 1);
        assert_eq!(got, vec![((21, 89), 2), ((21, 99), 3), ((22, 99), 1)]);
    }
}
