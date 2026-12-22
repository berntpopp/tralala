//! Guide-chain selection tests for the consensus builder.

use super::chain_align::reference::unit_chain_distance;
use super::{lone_foreign_slots, map_read_unit_to_target, select_guide_unit_chain};
use crate::catalog::UnitDef;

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

/// Short reads align a segment by the decoded local unit, never by the retallied motif: a
/// mismatched `GCC` relabelled `GCG` must not move the slot alignment, else bystander
/// polyalanine ALTs (`CCHS_PHOX2B`) pick up noise substitutions. Long reads use the motif.
#[test]
fn short_read_chains_keep_local_units() {
    use crate::automaton::variant_scan::UnitSpanRecord;
    let span = |local_unit_idx| UnitSpanRecord {
        seg_idx: 0,
        local_unit_idx,
        unit_ord_1based: 1,
        start_byte: 0,
        end_byte: 3,
        edits: 0,
    };
    let decomps = vec![(
        Vec::new(),
        Vec::new(),
        vec![2],
        vec![span(0), span(1)],
        vec![7, 9],
    )];
    assert_eq!(super::segment_chains(0, &decomps, false), vec![vec![0, 1]]);
    assert_eq!(super::segment_chains(0, &decomps, true), vec![vec![7, 9]]);
}

/// #88 revision: only a lone (or paired) unit of a motif foreign to the segment, inside a pure
/// run, counts as likely noise; the segment's own interruption units (`PHOX2B` codons, `DM2`
/// `TCTG`) and foreign units among dense other units never do (sim lrp2 `MC` shrinks).
#[test]
fn lone_foreign_slots_flag_only_foreign_units_in_a_pure_run() {
    let unit = |m: u16| UnitDef {
        symbol: String::new(),
        seq: Vec::new(),
        motif_idx: m,
    };
    // Segment units: motif 0 (run) and 1 (own interruption); motif 2 is another class's.
    let units = [unit(0), unit(1)];
    let chain = [0, 0, 0, 2, 0, 0, 0, 1, 0, 0, 0, 0, 2, 1, 2, 1, 0, 0, 0];
    let lone = lone_foreign_slots(&chain, &units, 0, 3);
    let flagged: Vec<usize> = (0..chain.len()).filter(|&j| lone[j]).collect();
    assert_eq!(flagged, vec![3]);
}
