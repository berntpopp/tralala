//! Candidate states of the exhaustive triploid enumeration (#41).
//!
//! Ranking states by their own (haploid) posterior loses alleles twice: at depth every state but
//! the best underflows to `0.0` and the list fills with counts `0, 1, 2, ..` (20/24/60 called
//! 20/20/24), and in `20/20/1000` the in-repeat pairs' plateau around 1000 holds more near-equal
//! states than the list has places. The candidates are therefore ranked on log scores, each state
//! by what it does beside the other two alleles of the best triple.

/// Passes over the three slots of the seed triple: each pass only ever improves its score.
const MAX_ASCENT_PASSES: usize = 16;

/// The sorted triple `rest` plus `i`.
fn triple([a, b]: [usize; 2], i: usize) -> [usize; 3] {
    let mut t = [a, b, i];
    t.sort_unstable();
    t
}

/// The two alleles of `t` beside slot `s`.
fn beside(t: [usize; 3], s: usize) -> [usize; 2] {
    match s {
        0 => [t[1], t[2]],
        1 => [t[0], t[2]],
        _ => [t[0], t[1]],
    }
}

/// `f`'s best state of `0..m` (the first on a tie) with its value.
fn argmax(m: usize, f: impl Fn(usize) -> f64) -> Option<(usize, f64)> {
    let mut best: Option<(usize, f64)> = None;
    for i in 0..m {
        let v = f(i);
        if best.is_none_or(|b| v > b.1) {
            best = Some((i, v));
        }
    }
    best
}

/// A triple no change of one allele improves, from the greedy start: the best state alone, the
/// best second beside it, the best third beside both.
fn best_triple(m: usize, score: &impl Fn(&[usize]) -> f64) -> Option<[usize; 3]> {
    let (first, _) = argmax(m, |i| score(&[i]))?;
    let (second, _) = argmax(m, |i| score(&[first.min(i), first.max(i)]))?;
    let (third, mut best) = argmax(m, |i| score(&triple([first, second], i)))?;
    let mut t = triple([first, second], third);
    for _ in 0..MAX_ASCENT_PASSES {
        let before = t;
        for s in 0..3 {
            let rest = beside(t, s);
            if let Some((i, v)) = argmax(m, |i| score(&triple(rest, i)))
                && v > best
            {
                (t, best) = (triple(rest, i), v);
            }
        }
        if t == before {
            break;
        }
    }
    Some(t)
}

/// The best `k` of `0..m` by `values`, the lower index first on a tie.
fn top(values: &[f64], k: usize) -> Vec<usize> {
    let mut order: Vec<usize> = (0..values.len()).collect();
    order.sort_by(|&a, &b| values[b].total_cmp(&values[a]));
    order.truncate(k);
    order
}

/// The states to enumerate, ascending: the [`best_triple`], then up to `top_k` in all by score
/// beside two of its alleles (the best of the three slots, so a wide posterior of one allele fills
/// the places tight ones leave), a quarter of them kept for the best states alone.
pub(super) fn triploid_candidates(
    m: usize,
    top_k: usize,
    score: &impl Fn(&[usize]) -> f64,
) -> Vec<usize> {
    let Some(best) = best_triple(m, score) else {
        return Vec::new();
    };
    let beside_best: Vec<f64> = (0..m)
        .map(|i| {
            (0..3)
                .map(|s| score(&triple(beside(best, s), i)))
                .fold(f64::NEG_INFINITY, f64::max)
        })
        .collect();
    let alone: Vec<f64> = (0..m).map(|i| score(&[i])).collect();
    let mut kept = best.to_vec();
    kept.extend(top(&alone, top_k >> 2));
    kept.sort_unstable();
    kept.dedup();
    for i in top(&beside_best, m) {
        if kept.len() >= top_k {
            break;
        }
        if !kept.contains(&i) {
            kept.push(i);
        }
    }
    kept.sort_unstable();
    kept
}

#[cfg(test)]
mod tests {
    use super::super::solve_tuples;
    use super::triploid_candidates;

    /// A mixture score: `reads` as `(units, count)`, each read's rate the mean over the alleles.
    fn score(states: &[u32], reads: &[(u32, f64)], idx: &[usize]) -> f64 {
        let n = f64::from(u32::try_from(idx.len()).unwrap_or(1));
        reads
            .iter()
            .map(|&(u, k)| {
                let rate = |i: usize| (-6.0 * f64::from(states[i].abs_diff(u)).min(4.0)).exp();
                k * (idx.iter().map(|&i| rate(i)).sum::<f64>() / n).ln()
            })
            .sum()
    }

    fn solve(states: &[u32], f: impl Fn(&[usize]) -> f64) -> (Vec<u32>, u32) {
        let post = solve_tuples(states.len(), (3, 28), f, (|i| states[i], |_| 0, |_| (0, 0)));
        let map = post.map_indices.iter().map(|&i| states[i]).collect();
        (map, post.gq)
    }

    /// Review short#2: at depth the haploid probabilities underflow to 0.0 and the list filled
    /// with the first counts of the grid; 20/24/60 was called 20/20/24.
    #[test]
    fn deep_reads_keep_every_allele_of_the_triple() {
        let states: Vec<u32> = (0..120).collect();
        for truth in [[20, 24, 60], [20, 21, 30], [30, 30, 38], [20, 60, 100]] {
            let reads: Vec<(u32, f64)> = truth.iter().map(|&u| (u, 300.0)).collect();
            let (map, gq) = solve(&states, |t| score(&states, &reads, t));
            assert_eq!(map, truth);
            assert!(gq >= 60, "{truth:?} GQ {gq}");
        }
    }

    /// #41 item 1: a sharp peak at 20 beside a 40-state plateau around 1000 whose states alone
    /// beat 20 by hundreds of nats.
    #[test]
    fn a_plateau_does_not_evict_the_sharp_allele() {
        let states: Vec<u32> = (10..50).chain((500..1_500).step_by(25)).collect();
        let f = |idx: &[usize]| {
            let n = f64::from(u32::try_from(idx.len()).unwrap_or(1));
            let long = idx.iter().filter(|&&i| states[i] >= 500).count();
            let spread: f64 = (idx.iter().filter(|&&i| states[i] >= 500))
                .map(|&i| -1e-4 * f64::from(states[i].abs_diff(1_000)))
                .sum();
            // 60 enclosing reads at 20, then in-repeat pairs only one long allele predicts well.
            let near = idx.iter().filter(|&&i| states[i] == 20).count();
            let share = f64::from(u32::try_from(near).unwrap_or(0)) / n;
            let pairs = match long {
                0 => -900.0,
                1 => 0.0,
                _ => -40.0,
            };
            60.0 * (share + 1e-4).ln() + pairs + spread
        };
        let (map, _) = solve(&states, f);
        assert_eq!(map, [20, 20, 1_000]);
        let kept = triploid_candidates(states.len(), 28, &f);
        assert!(kept.len() <= 28 && kept.iter().any(|&i| states[i] == 20));
    }

    #[test]
    fn no_states_and_few_states_are_fine() {
        assert_eq!(triploid_candidates(0, 28, &|_: &[usize]| 0.0), [0_usize; 0]);
        assert_eq!(triploid_candidates(2, 28, &|_: &[usize]| 0.0), [0, 1]);
        assert_eq!(triploid_candidates(9, 1, &|_: &[usize]| 0.0).len(), 1);
    }

    /// #13 item 3: tuples of one count on two branches are one genotype, whatever the ploidy.
    #[test]
    fn triploid_gq_merges_branches_of_one_count() {
        let states = [20_u32, 20, 30, 30, 40];
        let f = |t: &[usize]| {
            let c: Vec<u32> = t.iter().map(|&i| states[i]).collect();
            if c == [20, 30, 40] { 0.0 } else { -30.0 }
        };
        let (map, gq) = solve(&states, f);
        assert_eq!(map, [20, 30, 40]);
        assert_eq!(gq, 99);
    }
}
