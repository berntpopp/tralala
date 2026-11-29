//! Same-length haplotype test of a phased long-read split (#95): haplotags and flank `SNV`s
//! prove two haplotypes, and a hom's few slipped reads then move one haplotype's median a unit.

use std::collections::BTreeMap;

use super::{ClusterParams, SpanningLongObs, add_phase_ln_prob};
use crate::seq::base_to_2bit;

/// Each read's cluster by its phase evidence alone, weighted by its confidence `|2 P - 1|` (`0`
/// for a read without any): length-blind, so the split cannot shape the lengths it is tested on.
fn phase_sides(
    obs: &[SpanningLongObs],
    (c0, c1): (&ClusterParams, &ClusterParams),
    use_meth: bool,
) -> Vec<(usize, f64)> {
    obs.iter()
        .map(|o| {
            let d =
                add_phase_ln_prob(0.0, o, c0, use_meth) - add_phase_ln_prob(0.0, o, c1, use_meth);
            (usize::from(d < 0.0), (0.5 * d).tanh().abs())
        })
        .collect()
}

/// A side's unique modal allele length (bp) and its share of the side's phase weight; `None`
/// for an empty side or a tie.
fn unique_mode(weights: &BTreeMap<u32, f64>) -> Option<(u32, f64)> {
    let total: f64 = weights.values().sum();
    let mut by_weight: Vec<(u32, f64)> = weights.iter().map(|(&bp, &w)| (bp, w)).collect();
    by_weight.sort_by(|a, b| b.1.total_cmp(&a.1));
    let (bp, w) = *by_weight.first()?;
    let runner_up = by_weight.get(1).map_or(0.0, |e| e.1);
    (total > 0.0 && w > runner_up * (1.0 + 1e-9)).then_some((bp, w / total))
}

/// A side's phase-weighted lower median allele length (bp); `None` for an empty side.
fn weighted_median(weights: &BTreeMap<u32, f64>) -> Option<u32> {
    let half = 0.5 * weights.values().sum::<f64>();
    let mut acc = 0.0;
    weights.iter().find_map(|(&bp, &w)| {
        acc += w;
        (half > 0.0 && acc >= half).then_some(bp)
    })
}

/// A side's phase-weighted per-position majority base over its reads of `bp` bases (ties: the
/// lower base code; `4` is any non-`ACGT`): read errors scatter, a real `SNV` holds its column.
fn side_consensus(
    obs: &[SpanningLongObs],
    sides: &[(usize, f64)],
    side: usize,
    bp: u32,
) -> Vec<u8> {
    let len = usize::try_from(bp).unwrap_or(0);
    let mut votes = vec![[0.0_f64; 5]; len];
    let reads = obs
        .iter()
        .zip(sides)
        .filter(|(o, s)| s.0 == side && o.repeat_seq.len() == len);
    for (o, &(_, w)) in reads {
        for (col, &b) in votes.iter_mut().zip(&o.repeat_seq) {
            col[usize::from(base_to_2bit(b).unwrap_or(4))] += w;
        }
    }
    let pick = |col: &[f64; 5]| {
        (0_u8..5)
            .rev()
            .max_by(|&a, &b| col[usize::from(a)].total_cmp(&col[usize::from(b)]))
    };
    votes.iter().map(|col| pick(col).unwrap_or(4)).collect()
}

/// Both haplotypes have one and the same modal allele length, with the same consensus sequence
/// there, and either each holds at least `min_share` of its phase-weighted reads at it or both
/// also share their median length (short noisy `ONT` repeats rarely reach `min_share`): a hom
/// whose `+-1` slips fall on both alike. A het's haplotype cannot put a majority one unit off its own length; an equal-length
/// sequence het (an `SNV` or interruption inside the interval) differs in its consensus; noisy
/// long alleles without such a mode keep the split.
pub(super) fn shared_majority_mode(
    obs: &[SpanningLongObs],
    clusters: (&ClusterParams, &ClusterParams),
    (use_meth, min_share): (bool, f64),
) -> bool {
    let sides = phase_sides(obs, clusters, use_meth);
    let mut weights: [BTreeMap<u32, f64>; 2] = [BTreeMap::new(), BTreeMap::new()];
    for (o, &(side, w)) in obs.iter().zip(&sides) {
        *weights[side].entry(o.decomp.allele_bp).or_insert(0.0) += w;
    }
    let (Some((bp0, s0)), Some((bp1, s1))) = (unique_mode(&weights[0]), unique_mode(&weights[1]))
    else {
        return false;
    };
    let shared_median = || weighted_median(&weights[0]) == weighted_median(&weights[1]);
    bp0 == bp1
        && (s0.min(s1) >= min_share || shared_median())
        && side_consensus(obs, &sides, 0, bp0) == side_consensus(obs, &sides, 1, bp0)
}
