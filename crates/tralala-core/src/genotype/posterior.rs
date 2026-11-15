//! Exhaustive genotype posteriors over candidate allele states, shared by the short-read and
//! amplicon genotypers (they had drifted copies: the amplicon diploid lacked the smallest-gap
//! tie-break and the short triploid the empty-input guard).

use std::collections::BTreeMap;

use crate::num::{f64_to_u32_clamped, logsumexp};

/// MAP tuple, per-slot repeat-count marginals, the diploid sum-of-counts marginal and GQ.
#[derive(Debug)]
pub(crate) struct Posterior {
    pub(crate) map_indices: Vec<usize>,
    pub(crate) order_marginals: Vec<BTreeMap<u32, f64>>,
    pub(crate) sum_marginal: Option<BTreeMap<u32, f64>>,
    pub(crate) gq: u32,
}

/// Phred-scaled genotype quality of a MAP posterior mass, capped at 99.
pub(crate) fn phred_gq(map_p: f64) -> u32 {
    f64_to_u32_clamped((-10.0 * (1.0 - map_p).clamp(1e-10, 1.0).log10()).round()).min(99)
}

/// Candidates kept per slot for the exhaustive triploid enumeration.
const TRIPLOID_TOP_K: usize = 28;

/// Posterior over sorted `ploidy`-tuples of the `m` states (`ploidy` >= 3 is triploid).
/// `score` is the joint log-likelihood of a tuple of ascending state indices, `repcn` a
/// state's repeat count (states must be sorted by it within a branch).
pub(crate) fn solve_tuples(
    m: usize,
    ploidy: usize,
    score: impl Fn(&[usize]) -> f64,
    repcn: impl Fn(usize) -> u32,
) -> Posterior {
    match ploidy {
        1 => solve_haploid(m, &score, &repcn),
        2 => solve_diploid(m, &score, &repcn),
        _ => solve_triploid(m, &score, &repcn),
    }
}

fn solve_haploid(
    m: usize,
    score: &impl Fn(&[usize]) -> f64,
    repcn: &impl Fn(usize) -> u32,
) -> Posterior {
    let scores: Vec<f64> = (0..m).map(|i| score(&[i])).collect();
    let lse = logsumexp(&scores);
    let mut best_i = 0_usize;
    let mut marg = BTreeMap::new();
    for (i, &s) in scores.iter().enumerate() {
        if s > scores[best_i] {
            best_i = i;
        }
        *marg.entry(repcn(i)).or_insert(0.0) += (s - lse).exp();
    }
    let map_p = if m == 0 {
        1.0
    } else {
        marg.get(&repcn(best_i)).copied().unwrap_or(1.0)
    };
    Posterior {
        map_indices: if m == 0 { Vec::new() } else { vec![best_i] },
        order_marginals: vec![marg],
        sum_marginal: None,
        gq: phred_gq(map_p),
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

fn solve_diploid(
    m: usize,
    score: &impl Fn(&[usize]) -> f64,
    repcn: &impl Fn(usize) -> u32,
) -> Posterior {
    let mut pairs: Vec<(usize, usize, f64)> = Vec::with_capacity((m * (m + 1)) >> 1);
    let mut best_idx = 0_usize;
    for i in 0..m {
        for j in i..m {
            let s = score(&[i, j]);
            let gap = |a: usize, b: usize| repcn(b).abs_diff(repcn(a));
            let is_better = pairs
                .get(best_idx)
                .is_none_or(|&(bi, bj, bs)| better_pair((gap(i, j), s), (gap(bi, bj), bs)));
            if is_better {
                best_idx = pairs.len();
            }
            pairs.push((i, j, s));
        }
    }
    let Some(&(bi, bj, _)) = pairs.get(best_idx) else {
        return Posterior {
            map_indices: Vec::new(),
            order_marginals: vec![BTreeMap::new(); 2],
            sum_marginal: Some(BTreeMap::new()),
            gq: 0,
        };
    };
    let lse = logsumexp(&pairs.iter().map(|x| x.2).collect::<Vec<_>>());
    let (mut marg1, mut marg2, mut sum_marg) = (BTreeMap::new(), BTreeMap::new(), BTreeMap::new());
    let map_c = (repcn(bi), repcn(bj));
    let mut map_p = 0.0_f64;
    for &(i, j, s) in &pairs {
        let p = (s - lse).exp();
        let (c1, c2) = (repcn(i), repcn(j));
        *marg1.entry(c1).or_insert(0.0) += p;
        *marg2.entry(c2).or_insert(0.0) += p;
        *sum_marg.entry(c1.saturating_add(c2)).or_insert(0.0) += p;
        if (c1, c2) == map_c {
            map_p += p;
        }
    }
    Posterior {
        map_indices: vec![bi, bj],
        order_marginals: vec![marg1, marg2],
        sum_marginal: Some(sum_marg),
        gq: phred_gq(map_p),
    }
}

/// Every sorted triple over the [`TRIPLOID_TOP_K`] states with the highest haploid posterior.
fn solve_triploid(
    m: usize,
    score: &impl Fn(&[usize]) -> f64,
    repcn: &impl Fn(usize) -> u32,
) -> Posterior {
    let single = solve_haploid(m, score, repcn);
    let p1 = |i: usize| {
        single.order_marginals[0]
            .get(&repcn(i))
            .copied()
            .unwrap_or(0.0)
    };
    let mut ranked: Vec<usize> = (0..m).collect();
    ranked.sort_by(|&a, &b| p1(b).total_cmp(&p1(a)));
    ranked.truncate(TRIPLOID_TOP_K);
    ranked.sort_unstable();
    let mut triples: Vec<([usize; 3], f64)> = Vec::new();
    let mut best_t = 0_usize;
    for (ai, &i) in ranked.iter().enumerate() {
        for (aj, &j) in ranked.iter().enumerate().skip(ai) {
            for &k in ranked.iter().skip(aj) {
                let s = score(&[i, j, k]);
                if triples.get(best_t).is_none_or(|t| s > t.1) {
                    best_t = triples.len();
                }
                triples.push(([i, j, k], s));
            }
        }
    }
    let Some(&(best, _)) = triples.get(best_t) else {
        return Posterior {
            map_indices: Vec::new(),
            order_marginals: vec![BTreeMap::new(); 3],
            sum_marginal: None,
            gq: 0,
        };
    };
    let lse = logsumexp(&triples.iter().map(|t| t.1).collect::<Vec<_>>());
    // Indices ascend and states sort by repcn, so this is the sorted repeat-count triple.
    let counts = |t: [usize; 3]| t.map(&repcn);
    let mut margs = vec![BTreeMap::new(); 3];
    let mut map_p = 0.0_f64;
    for &(t, s) in &triples {
        let p = (s - lse).exp();
        for (marg, &i) in margs.iter_mut().zip(&t) {
            *marg.entry(repcn(i)).or_insert(0.0) += p;
        }
        if counts(t) == counts(best) {
            map_p += p;
        }
    }
    Posterior {
        map_indices: best.to_vec(),
        order_marginals: margs,
        sum_marginal: None,
        gq: phred_gq(map_p),
    }
}
