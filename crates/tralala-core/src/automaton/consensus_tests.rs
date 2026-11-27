//! Guide-chain selection tests for the consensus builder.

use super::{map_read_unit_to_target, select_guide_unit_chain, unit_chain_distance};

/// The pre-#35 full O(R^2) scan, kept as the parity reference.
fn select_guide_reference(chains: &[Vec<u16>], target_n: usize, primary_u: u16) -> Vec<u16> {
    let exact: Vec<&Vec<u16>> = chains.iter().filter(|c| c.len() == target_n).collect();
    let pool: Vec<&Vec<u16>> = if exact.is_empty() {
        chains.iter().filter(|c| !c.is_empty()).collect()
    } else {
        exact
    };
    let Some(&best) = pool.iter().min_by_key(|cand| {
        chains
            .iter()
            .filter(|c| !c.is_empty())
            .map(|c| unit_chain_distance(cand, c))
            .sum::<u32>()
    }) else {
        return vec![primary_u; target_n];
    };
    if best.len() == target_n {
        return best.clone();
    }
    let mut guide = vec![primary_u; target_n];
    for (i, &u) in best.iter().enumerate() {
        if let Some(t) = map_read_unit_to_target(i, best.len(), target_n) {
            guide[t] = u;
        }
    }
    guide
}

/// #35: the deduplicated medoid equals the full scan on random clusters with heavy
/// duplication, empty chains, ties and no exact-length chain.
#[test]
fn deduplicated_guide_matches_full_scan() {
    let mut state = 0x1234_5678_u32;
    let mut next = |m: u32| {
        state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        (state >> 8) % m
    };
    for case in 0..400 {
        let n_units = 1 + next(3);
        let base: Vec<Vec<u16>> = (0..=next(4))
            .map(|_| {
                (0..next(9))
                    .map(|_| u16::try_from(next(n_units)).unwrap_or(0))
                    .collect()
            })
            .collect();
        let chains: Vec<Vec<u16>> = (0..=next(40))
            .map(|_| base[usize::try_from(next(4)).unwrap_or(0) % base.len()].clone())
            .collect();
        let target_n = usize::try_from(next(9)).unwrap_or(0);
        let primary = u16::try_from(next(n_units)).unwrap_or(0);
        assert_eq!(
            select_guide_unit_chain(&chains, target_n, primary),
            select_guide_reference(&chains, target_n, primary),
            "case {case}: {chains:?} target {target_n}"
        );
    }
}
