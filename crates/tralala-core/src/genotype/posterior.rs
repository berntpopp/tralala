//! Exhaustive genotype posteriors over candidate allele states, shared by the short-read and
//! amplicon genotypers (they had drifted copies: the amplicon diploid lacked the smallest-gap
//! tie-break and the short triploid the empty-input guard).

use std::collections::BTreeMap;

use crate::num::{f64_to_u32_clamped, logsumexp, usize_to_f64};

/// MAP tuple, per-slot repeat-count marginals, the diploid sum-of-counts marginal and GQ.
#[derive(Debug)]
pub(crate) struct Posterior {
    pub(crate) map_indices: Vec<usize>,
    pub(crate) order_marginals: Vec<BTreeMap<u32, f64>>,
    pub(crate) sum_marginal: Option<BTreeMap<u32, f64>>,
    pub(crate) gq: u32,
    /// GQ of the exact MAP tuple (tolerance 0): the `LowSupport` filter keeps its pre-#18 meaning.
    pub(crate) gq_exact: u32,
    /// Per MAP slot: posterior mass of tuples whose allele of the same repeat-count rank lies on
    /// that slot's branch (rank, not index: states are branch-major, so index order mixes slots).
    pub(crate) class_mass: Vec<f64>,
}

/// Ranks up to 3 state indices by `(repcn, branch)` on the stack (ploidies are 1..=3).
fn rank_small(
    t: &[usize],
    repcn: &impl Fn(usize) -> u32,
    branch: &impl Fn(usize) -> usize,
) -> ([(u32, usize); 3], usize) {
    let mut buf = [(0_u32, 0_usize); 3];
    let n = t.len().min(3);
    for (slot, &i) in buf.iter_mut().zip(&t[..n]) {
        *slot = (repcn(i), branch(i));
    }
    match n {
        2 if buf[0] > buf[1] => buf.swap(0, 1),
        3 => buf[..3].sort_unstable(),
        _ => {}
    }
    (buf, n)
}

/// [`Posterior::class_mass`] over `(tuple, probability)` pairs.
fn class_mass<'a>(
    map: &[usize],
    tuples: impl Iterator<Item = (&'a [usize], f64)>,
    (repcn, branch): (&impl Fn(usize) -> u32, &impl Fn(usize) -> usize),
) -> Vec<f64> {
    debug_assert!(map.len() <= 3);
    let (map_r, n) = rank_small(map, repcn, branch);
    let mut rank_mass = [0.0; 3];
    for (t, p) in tuples {
        let (r, _) = rank_small(t, repcn, branch);
        for k in 0..n {
            if map_r[k].1 == r[k].1 {
                rank_mass[k] += p;
            }
        }
    }
    // Back from rank to MAP slot order, consuming distinct rank slots for homozygotes.
    let mut used = [false; 3];
    map.iter()
        .map(|&i| {
            let key = (repcn(i), branch(i));
            (0..n)
                .find(|&k| !used[k] && map_r[k] == key)
                .map_or(0.0, |k| {
                    used[k] = true;
                    rank_mass[k]
                })
        })
        .collect()
}

type TolSlot = (u32, (u32, u32));

/// Ranks up to 3 state indices by `(repcn, state_key)` on the stack for [`map_mass`].
fn rank_tol_small(
    t: &[usize],
    repcn: &impl Fn(usize) -> u32,
    tol: &impl Fn(usize) -> (u32, u32),
) -> ([TolSlot; 3], usize) {
    let mut buf = [(0_u32, (0_u32, 0_u32)); 3];
    let n = t.len().min(3);
    for (slot, &i) in buf.iter_mut().zip(&t[..n]) {
        *slot = (repcn(i), tol(i));
    }
    match n {
        2 if (buf[0].0, buf[0].1.1) > (buf[1].0, buf[1].1.1) => buf.swap(0, 1),
        3 => buf[..3].sort_unstable_by_key(|&(c, (_, k))| (c, k)),
        _ => {}
    }
    (buf, n)
}

/// GQ mass: tuples whose every allele lies within `tol` repeat units of the MAP allele of the same
/// rank (#18). Both `map` and each tuple are sorted by `(repcn, state_key)` so multi-branch
/// branch-major indices never mix ranks. `tol` 0: exact. `tol(i).1` is a state key beyond the
/// count: an exact slot also needs it equal (a joint `(count, bp)` state's bp, `short_joint`; `0`
/// elsewhere).
fn map_mass<'a>(
    map: &[usize],
    tuples: impl Iterator<Item = (&'a [usize], f64)>,
    (repcn, tol): (&impl Fn(usize) -> u32, &impl Fn(usize) -> (u32, u32)),
) -> f64 {
    let (slots, n) = rank_tol_small(map, repcn, tol);
    tuples
        .filter(|(t, _)| {
            let (rt, m) = rank_tol_small(t, repcn, tol);
            m == n
                && rt[..m]
                    .iter()
                    .zip(&slots[..n])
                    .all(|(&(n_i, (d_i, k_i)), &(c, (d, k)))| {
                        // Only a supra-read neighbour (its own tolerance > 0) shares the size spread.
                        (n_i == c || d_i > 0) && n_i.abs_diff(c) <= d && (d > 0 || k_i == k)
                    })
        })
        .map(|(_, p)| p)
        .sum()
}

/// Phred-scaled genotype quality of a MAP posterior mass, capped at 99.
pub(crate) fn phred_gq(map_p: f64) -> u32 {
    f64_to_u32_clamped((-10.0 * (1.0 - map_p).clamp(1e-10, 1.0).log10()).round()).min(99)
}

/// Posterior over sorted `ploidy`-tuples of the `m` states (`ploidy` >= 3 is triploid).
/// `score` is the joint log-likelihood of a tuple of ascending state indices, `repcn` a
/// state's repeat count (states must be sorted by it within a branch), `branch` its branch. `top_k`: candidates kept
/// per slot for the exhaustive triploid enumeration. `tol`: a MAP state's GQ size tolerance
/// and state key ([`map_mass`]).
pub(crate) fn solve_tuples(
    m: usize,
    (ploidy, top_k): (usize, usize),
    score: impl Fn(&[usize]) -> f64,
    (repcn, branch, tol): (
        impl Fn(usize) -> u32,
        impl Fn(usize) -> usize,
        impl Fn(usize) -> (u32, u32),
    ),
) -> Posterior {
    let f = (&repcn, &branch, &tol);
    match ploidy {
        1 => solve_haploid(m, &score, f),
        2 => solve_diploid(m, &score, f),
        _ => solve_triploid(m, top_k, &score, f),
    }
}

/// 1-D Voronoi cell width per state on its branch's repeat-count grid (#41 Part 2): used for
/// marginal/HPD quadrature ONLY (never MAP or GQ). Multiple states sharing `(branch, repcn)`
/// split that cell's width evenly. On a uniform step-1 grid every width is `1.0`.
fn voronoi_widths(
    m: usize,
    repcn: &impl Fn(usize) -> u32,
    branch: &impl Fn(usize) -> usize,
) -> Vec<f64> {
    let mut by_branch: BTreeMap<usize, BTreeMap<u32, usize>> = BTreeMap::new();
    for i in 0..m {
        *by_branch
            .entry(branch(i))
            .or_default()
            .entry(repcn(i))
            .or_insert(0) += 1;
    }
    let mut cell_w: BTreeMap<(usize, u32), f64> = BTreeMap::new();
    for (b, counts) in by_branch {
        let cs: Vec<(u32, usize)> = counts.into_iter().collect();
        let n = cs.len();
        for (idx, &(c, mult)) in cs.iter().enumerate() {
            let lg = if idx > 0 { c - cs[idx - 1].0 } else { 1 };
            let rg = if idx + 1 < n { cs[idx + 1].0 - c } else { 1 };
            let w = f64::midpoint(f64::from(lg), f64::from(rg)) / usize_to_f64(mult.max(1));
            cell_w.insert((b, c), w);
        }
    }
    (0..m)
        .map(|i| cell_w.get(&(branch(i), repcn(i))).copied().unwrap_or(1.0))
        .collect()
}

/// Ordered-pair Voronoi quadrature weight: exact integer-pair count `w_i * (w_i + 1) / 2` on
/// the diagonal (`i == j`) and `w_i * w_j` off-diagonal (`1.0` everywhere on a step-1 grid).
#[inline]
fn pair_quad_weight(i: usize, j: usize, w: &[f64]) -> f64 {
    if i == j {
        0.5 * w[i] * (w[i] + 1.0)
    } else {
        w[i] * w[j]
    }
}

/// Ordered-triple Voronoi quadrature weight (`1.0` everywhere on a step-1 grid).
#[inline]
fn triple_quad_weight(i: usize, j: usize, k: usize, w: &[f64]) -> f64 {
    if i == j && j == k {
        w[i] * (w[i] + 1.0) * (w[i] + 2.0) / 6.0
    } else if i == j {
        0.5 * w[i] * (w[i] + 1.0) * w[k]
    } else if j == k {
        w[i] * 0.5 * w[j] * (w[j] + 1.0)
    } else {
        w[i] * w[j] * w[k]
    }
}

fn normalize_marginal(marg: &mut BTreeMap<u32, f64>, total: f64) {
    if total > 0.0 {
        let inv = 1.0 / total;
        for v in marg.values_mut() {
            *v *= inv;
        }
    }
}

fn solve_haploid(
    m: usize,
    score: &impl Fn(&[usize]) -> f64,
    (repcn, branch, tol): (
        &impl Fn(usize) -> u32,
        &impl Fn(usize) -> usize,
        &impl Fn(usize) -> (u32, u32),
    ),
) -> Posterior {
    let scores: Vec<f64> = (0..m).map(|i| score(&[i])).collect();
    let lse = logsumexp(&scores);
    let w = voronoi_widths(m, repcn, branch);
    let mut best_i = 0_usize;
    let mut marg = BTreeMap::new();
    let mut z_marg = 0.0_f64;
    for (i, &s) in scores.iter().enumerate() {
        if s > scores[best_i] {
            best_i = i;
        }
        let q = (s - lse).exp() * w[i];
        *marg.entry(repcn(i)).or_insert(0.0) += q;
        z_marg += q;
    }
    normalize_marginal(&mut marg, z_marg);
    let map_indices = if m == 0 { Vec::new() } else { vec![best_i] };
    let states: Vec<usize> = (0..m).collect();
    let probs = states
        .iter()
        .map(|i| (std::slice::from_ref(i), (scores[*i] - lse).exp()));
    let (map_p, exact_p) = if m == 0 {
        (1.0, 1.0)
    } else {
        (
            map_mass(&map_indices, probs.clone(), (repcn, tol)),
            map_mass(&map_indices, probs.clone(), (repcn, &|i| (0, tol(i).1))),
        )
    };
    Posterior {
        class_mass: class_mass(&map_indices, probs, (repcn, branch)),
        map_indices,
        order_marginals: vec![marg],
        sum_marginal: None,
        gq: phred_gq(map_p),
        gq_exact: phred_gq(exact_p),
    }
}

/// Among pairs scoring within 1e-6, the one with the smaller repeat-count gap wins.
fn better_pair(cand: (u32, f64), best: (u32, f64)) -> bool {
    if (cand.1 - best.1).abs() <= 1e-6 {
        cand.0 < best.0 || (cand.0 == best.0 && cand.1 > best.1)
    } else {
        cand.1 > best.1
    }
}

/// Marginals of a diploid's two order slots and of its count sum, by the rank of the count (or
/// sum) among the distinct ones: the additions, in their order, that one map entry per pair would
/// see, without the map lookups.
struct DenseMarginals {
    /// Distinct counts, ascending, and each state's rank among them.
    counts: Vec<u32>,
    rank: Vec<usize>,
    slots: [Vec<Option<f64>>; 2],
    /// Distinct sums, ascending, and the rank of `counts[a] + counts[b]` at `a * counts.len() + b`.
    sums: Vec<u32>,
    sum_rank: Vec<usize>,
    sum_slots: Vec<Option<f64>>,
}

impl DenseMarginals {
    /// Of states with these repeat `counts`.
    fn new(of_state: &[u32]) -> Self {
        let distinct = |mut v: Vec<u32>| {
            v.sort_unstable();
            v.dedup();
            v
        };
        let counts = distinct(of_state.to_vec());
        let rank = (of_state.iter())
            .map(|c| counts.partition_point(|u| u < c))
            .collect();
        let pair_sums =
            || (counts.iter()).flat_map(|a| counts.iter().map(|b| a.saturating_add(*b)));
        let sums = distinct(pair_sums().collect());
        let sum_rank = pair_sums()
            .map(|c| sums.partition_point(|&u| u < c))
            .collect();
        Self {
            rank,
            slots: [vec![None; counts.len()], vec![None; counts.len()]],
            sum_rank,
            sum_slots: vec![None; sums.len()],
            counts,
            sums,
        }
    }

    /// Adds the `mass` of the state pair `[i, j]` in `repcn` rank order.
    fn add(&mut self, pair: [usize; 2], mass: f64) {
        let put = |slot: &mut Option<f64>| *slot = Some(slot.unwrap_or(0.0) + mass);
        let [a, b] = pair.map(|i| self.rank[i]);
        let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
        put(&mut self.slots[0][lo]);
        put(&mut self.slots[1][hi]);
        put(&mut self.sum_slots[self.sum_rank[lo * self.counts.len() + hi]]);
    }

    /// The two slots' marginals and the sum's, each over the counts some pair had.
    fn into_maps(self) -> (Vec<BTreeMap<u32, f64>>, BTreeMap<u32, f64>) {
        let map = |keys: &[u32], v: Vec<Option<f64>>| -> BTreeMap<u32, f64> {
            (keys.iter().zip(v))
                .filter_map(|(&c, p)| Some((c, p?)))
                .collect()
        };
        let orders = self.slots.into_iter().map(|v| map(&self.counts, v));
        (orders.collect(), map(&self.sums, self.sum_slots))
    }
}

fn diploid_voronoi_marginals(
    pairs: &[[usize; 2]],
    probs: &[f64],
    repcns: &[u32],
    w: &[f64],
) -> (Vec<BTreeMap<u32, f64>>, BTreeMap<u32, f64>) {
    let mut margs = DenseMarginals::new(repcns);
    let mut z_marg = 0.0_f64;
    for (&t, &p) in pairs.iter().zip(probs) {
        let q = p * pair_quad_weight(t[0], t[1], w);
        margs.add(t, q);
        z_marg += q;
    }
    let (mut orders, mut sum_marg) = margs.into_maps();
    for marg in &mut orders {
        normalize_marginal(marg, z_marg);
    }
    normalize_marginal(&mut sum_marg, z_marg);
    (orders, sum_marg)
}

fn solve_diploid(
    m: usize,
    score: &impl Fn(&[usize]) -> f64,
    (repcn, branch, tol): (
        &impl Fn(usize) -> u32,
        &impl Fn(usize) -> usize,
        &impl Fn(usize) -> (u32, u32),
    ),
) -> Posterior {
    let cap = (m * (m + 1)) >> 1;
    let mut pairs: Vec<[usize; 2]> = Vec::with_capacity(cap);
    let mut scores: Vec<f64> = Vec::with_capacity(cap);
    let mut best_idx = 0_usize;
    let gap = |a: usize, b: usize| repcn(b).abs_diff(repcn(a));
    for i in 0..m {
        for j in i..m {
            let s = score(&[i, j]);
            let is_better = pairs
                .get(best_idx)
                .zip(scores.get(best_idx))
                .is_none_or(|(&[bi, bj], &bs)| better_pair((gap(i, j), s), (gap(bi, bj), bs)));
            if is_better {
                best_idx = pairs.len();
            }
            pairs.push([i, j]);
            scores.push(s);
        }
    }
    let Some(&raw_map) = pairs.get(best_idx) else {
        return empty_posterior(2, true);
    };
    let mut map = raw_map;
    if (repcn(map[0]), branch(map[0]), map[0]) > (repcn(map[1]), branch(map[1]), map[1]) {
        map.swap(0, 1);
    }
    let lse = logsumexp(&scores);
    for s in &mut scores {
        *s = (*s - lse).exp();
    }
    let w = voronoi_widths(m, repcn, branch);
    let repcns: Vec<u32> = (0..m).map(repcn).collect();
    let (order_marginals, sum_marg) = diploid_voronoi_marginals(&pairs, &scores, &repcns, &w);
    let pairs_iter = || pairs.iter().zip(&scores).map(|(t, &p)| (t.as_slice(), p));
    let map_p = map_mass(&map, pairs_iter(), (repcn, tol));
    let exact_p = map_mass(&map, pairs_iter(), (repcn, &|i| (0, tol(i).1)));
    Posterior {
        class_mass: class_mass(&map, pairs_iter(), (repcn, branch)),
        map_indices: map.to_vec(),
        order_marginals,
        sum_marginal: Some(sum_marg),
        gq: phred_gq(map_p),
        gq_exact: phred_gq(exact_p),
    }
}

fn empty_posterior(ploidy: usize, with_sum: bool) -> Posterior {
    Posterior {
        map_indices: Vec::new(),
        order_marginals: vec![BTreeMap::new(); ploidy],
        sum_marginal: with_sum.then(BTreeMap::new),
        gq: 0,
        gq_exact: 0,
        class_mass: Vec::new(),
    }
}

fn triploid_voronoi_marginals(
    triples: &[[usize; 3]],
    probs: &[f64],
    repcn: &impl Fn(usize) -> u32,
    w: &[f64],
) -> Vec<BTreeMap<u32, f64>> {
    let mut margs = vec![BTreeMap::new(); 3];
    let mut z_marg = 0.0_f64;
    for (&t, &p) in triples.iter().zip(probs) {
        let q = p * triple_quad_weight(t[0], t[1], t[2], w);
        z_marg += q;
        let mut cs = t.map(repcn);
        cs.sort_unstable();
        for (marg, c) in margs.iter_mut().zip(cs) {
            *marg.entry(c).or_insert(0.0) += q;
        }
    }
    for marg in &mut margs {
        normalize_marginal(marg, z_marg);
    }
    margs
}

/// Every sorted triple over the [`triploid_candidates`].
fn solve_triploid(
    m: usize,
    top_k: usize,
    score: &impl Fn(&[usize]) -> f64,
    (repcn, branch, tol): (
        &impl Fn(usize) -> u32,
        &impl Fn(usize) -> usize,
        &impl Fn(usize) -> (u32, u32),
    ),
) -> Posterior {
    let ranked = triploid_candidates(m, top_k, score);
    let mut triples: Vec<[usize; 3]> = Vec::new();
    let mut scores: Vec<f64> = Vec::new();
    let mut best_t = 0_usize;
    for (ai, &i) in ranked.iter().enumerate() {
        for (aj, &j) in ranked.iter().enumerate().skip(ai) {
            for &k in ranked.iter().skip(aj) {
                let s = score(&[i, j, k]);
                if scores.get(best_t).is_none_or(|&bs| s > bs) {
                    best_t = triples.len();
                }
                triples.push([i, j, k]);
                scores.push(s);
            }
        }
    }
    let Some(&raw_best) = triples.get(best_t) else {
        return empty_posterior(3, false);
    };
    let mut best = raw_best;
    best.sort_unstable_by_key(|&i| (repcn(i), branch(i), i));
    let lse = logsumexp(&scores);
    for s in &mut scores {
        *s = (*s - lse).exp();
    }
    let w = voronoi_widths(m, repcn, branch);
    let margs = triploid_voronoi_marginals(&triples, &scores, repcn, &w);
    let probs = || triples.iter().zip(&scores).map(|(t, &p)| (t.as_slice(), p));
    let map_p = map_mass(&best, probs(), (repcn, tol));
    let exact_p = map_mass(&best, probs(), (repcn, &|i| (0, tol(i).1)));
    Posterior {
        class_mass: class_mass(&best, probs(), (repcn, branch)),
        map_indices: best.to_vec(),
        order_marginals: margs,
        sum_marginal: None,
        gq: phred_gq(map_p),
        gq_exact: phred_gq(exact_p),
    }
}

#[path = "posterior_triploid.rs"]
mod triploid;
use triploid::triploid_candidates;

#[cfg(test)]
mod tests {
    use super::*;

    /// Two states at one count, 10 bp apart (`short_joint`): the exact GQ mass keys on the bp,
    /// so `21/89 + 21/99` is not backed by the `21/99` homozygote's mass.
    #[test]
    fn map_mass_keys_equal_count_states_on_bp() {
        let states = [(21_u32, 89_u32), (21, 99), (22, 99)];
        let repcn = |i: usize| states[i].0;
        let tuples: [(&[usize], f64); 4] = [
            (&[0, 1], 0.5),
            (&[1, 1], 0.3),
            (&[0, 0], 0.15),
            (&[0, 2], 0.05),
        ];
        let keyed = map_mass(&[0, 1], tuples.into_iter(), (&repcn, &|i| (0, states[i].1)));
        assert!((keyed - 0.5).abs() < 1e-12, "{keyed}");
        let count_only = map_mass(&[0, 1], tuples.into_iter(), (&repcn, &|_| (0, 0)));
        assert!((count_only - 0.95).abs() < 1e-12, "{count_only}");
    }

    /// WS-6F: a supra-read MAP (`13/26`, 156 bp, tolerance 2 units) lumps only alternatives that
    /// are themselves supra-read: `13/25` (150 bp, within a 151 bp read) is its own call. It
    /// used to count as the MAP, so a 1.7-nat `13/26` over truth `13/25` passed at `GQ` 33.
    #[test]
    fn supra_read_gq_does_not_lump_a_within_read_neighbour() {
        let states = [(13_u32, 0_u32), (25, 0), (26, 2), (27, 2)];
        let repcn = |i: usize| states[i].0;
        let tol = |i: usize| (states[i].1, 0);
        let tuples: [(&[usize], f64); 3] = [(&[0, 2], 0.6), (&[0, 1], 0.3), (&[0, 3], 0.1)];
        let m = map_mass(&[0, 2], tuples.into_iter(), (&repcn, &tol));
        assert!((m - 0.7).abs() < 1e-12, "{m}");
    }

    /// Regression (#2): branch-major states `[B0:11, B0:500, B1:11, B1:500]` split mass across
    /// `[B0:500, B1:11]` and `[B0:11, B1:500]`; `order_marginals`, `map_indices`, and `gq` must
    /// follow `repcn` rank order, not state index order.
    #[test]
    fn multi_branch_diploid_uses_repcn_rank_order() {
        let states = [(11_u32, 0_usize), (500, 0), (11, 1), (500, 1)];
        let repcn = |i: usize| states[i].0;
        let branch = |i: usize| states[i].1;
        let score = |t: &[usize]| match t {
            [1, 2] => 0.0,  // B0:500, B1:11
            [0, 3] => -0.1, // B0:11, B1:500
            _ => -40.0,
        };
        let post = solve_tuples(4, (2, 28), score, (repcn, branch, |_| (0, 0)));
        assert_eq!(
            post.map_indices
                .iter()
                .map(|&i| repcn(i))
                .collect::<Vec<_>>(),
            vec![11, 500]
        );
        assert_eq!(post.gq, 99, "both tuples have counts [11, 500]");
        assert!(post.order_marginals[0].get(&11).copied().unwrap_or(0.0) > 0.99);
        assert!(post.order_marginals[1].get(&500).copied().unwrap_or(0.0) > 0.99);
    }

    /// Regression (#2): homozygote `class_mass` must consume distinct rank slots rather than
    /// assigning `rank_mass[0]` to both slots via `partition_point`.
    #[test]
    fn homozygote_class_mass_uses_distinct_rank_slots() {
        let states = [(10_u32, 0_usize), (10, 1)];
        let repcn = |i: usize| states[i].0;
        let branch = |i: usize| states[i].1;
        // Tuple [0, 0] (B0, B0) has 0.6 mass; [0, 1] (B0, B1) has 0.4 mass.
        // Rank 0 has B0 with mass 1.0; rank 1 has B0 with mass 0.6.
        let tuples: [(&[usize], f64); 2] = [(&[0, 0], 0.6), (&[0, 1], 0.4)];
        let cm = class_mass(&[0, 0], tuples.into_iter(), (&repcn, &branch));
        assert!((cm[0] - 1.0).abs() < 1e-12, "{cm:?}");
        assert!((cm[1] - 0.6).abs() < 1e-12, "{cm:?}");
    }

    /// Regression (#2): triploid multi-branch states keep `repcn`-sorted marginals and `map_indices`.
    #[test]
    fn multi_branch_triploid_uses_repcn_rank_order() {
        let states = [(11_u32, 0_usize), (500, 0), (11, 1), (500, 1)];
        let repcn = |i: usize| states[i].0;
        let branch = |i: usize| states[i].1;
        let score = |t: &[usize]| match t {
            [1, 2, 2] => 0.0,  // B0:500, B1:11, B1:11 -> counts [11, 11, 500]
            [0, 0, 3] => -0.1, // B0:11, B0:11, B1:500 -> counts [11, 11, 500]
            _ => -40.0,
        };
        let post = solve_tuples(4, (3, 28), score, (repcn, branch, |_| (0, 0)));
        assert_eq!(
            post.map_indices
                .iter()
                .map(|&i| repcn(i))
                .collect::<Vec<_>>(),
            vec![11, 11, 500]
        );
        assert_eq!(post.gq, 99);
        assert!(post.order_marginals[0].get(&11).copied().unwrap_or(0.0) > 0.99);
        assert!(post.order_marginals[2].get(&500).copied().unwrap_or(0.0) > 0.99);
    }

    /// #41 Part 2: Voronoi cell weights apply to marginal/HPD quadrature ONLY (MAP untouched,
    /// zero diagonal het penalty). Under a flat likelihood on `[0, 200]`, refining a mixed grid
    /// (`0..=100` step 1 + `125..=200` step 25) to uniform step 1 leaves MAP unchanged and yields
    /// consistent 95% HPD intervals in both haploid and diploid modes.
    #[test]
    fn voronoi_hpd_is_invariant_under_grid_refinement_without_altering_map() {
        use crate::genotype::short_grid::hpd_95_interval;
        let mut coarse: Vec<u32> = (0..=100).collect();
        coarse.extend([125, 150, 175, 200]);
        let fine: Vec<u32> = (0..=200).collect();

        // Haploid flat likelihood with a tiny tie-break bump at 150 to pin MAP.
        let run1 = |grid: &[u32]| {
            let p = solve_tuples(
                grid.len(),
                (1, 28),
                |t| if grid[t[0]] == 150 { 1e-9 } else { 0.0 },
                (|i| grid[i], |_| 0, |_| (0, 0)),
            );
            let map_c = grid[p.map_indices[0]];
            (map_c, hpd_95_interval(&p.order_marginals[0], map_c))
        };
        let (mc1, (lc1, hc1)) = run1(&coarse);
        let (mf1, (lf1, hf1)) = run1(&fine);
        assert_eq!(mc1, 150);
        assert_eq!(mf1, 150);
        let (wc1, wf1) = (hc1 - lc1, hf1 - lf1);
        assert!(
            wc1.abs_diff(wf1) <= 15 && hc1 >= 185,
            "haploid HPD coarse={lc1}..={hc1} (w={wc1}) fine={lf1}..={hf1} (w={wf1})"
        );

        // Diploid flat likelihood: MAP picks diagonal (smallest gap tie-break, zero het penalty),
        // and slot-0 / slot-1 HPDs match step-1 refinement within one coarse half-cell.
        let run2 = |grid: &[u32]| {
            let p = solve_tuples(
                grid.len(),
                (2, 28),
                |t| {
                    if grid[t[0]] == 150 && grid[t[1]] == 150 {
                        1e-9
                    } else {
                        0.0
                    }
                },
                (|i| grid[i], |_| 0, |_| (0, 0)),
            );
            let c0 = grid[p.map_indices[0]];
            let c1 = grid[p.map_indices[1]];
            (
                (c0, c1),
                hpd_95_interval(&p.order_marginals[0], c0),
                hpd_95_interval(&p.order_marginals[1], c1),
            )
        };
        let (mc2, h0c, h1c) = run2(&coarse);
        let (mf2, h0f, h1f) = run2(&fine);
        assert_eq!(mc2, (150, 150), "no diagonal het penalty");
        assert_eq!(mf2, (150, 150));
        assert!(
            h0c.1.abs_diff(h0f.1) <= 15 && h1c.0.abs_diff(h1f.0) <= 15,
            "diploid HPD coarse=({h0c:?},{h1c:?}) fine=({h0f:?},{h1f:?})"
        );
    }
}
