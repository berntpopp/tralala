//! Same-length haplotype test of a phased long-read split (#95): haplotags and flank `SNV`s
//! prove two haplotypes, and a hom's few slipped reads then move one haplotype's median a unit.

use std::collections::BTreeMap;

use super::{ClusterParams, SpanningLongObs, phase_ln_prob};

/// Each read's cluster by its phase evidence alone, weighted by its confidence `|2 P - 1|` (`0`
/// for a read without any): length-blind, so the split cannot shape the lengths it is tested on.
fn phase_sides(
    obs: &[SpanningLongObs],
    (c0, c1): (&ClusterParams, &ClusterParams),
    use_meth: bool,
) -> Vec<(usize, f64)> {
    obs.iter()
        .map(|o| {
            let d = phase_ln_prob(o, c0, use_meth) - phase_ln_prob(o, c1, use_meth);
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

/// Both haplotypes hold at least `min_share` of their phase-weighted reads at one and the same
/// allele length: a hom whose `+-1` slips fall on both alike. A het's haplotype cannot put a
/// majority one unit off its own length; noisy long alleles without such a mode keep the split.
pub(super) fn shared_majority_mode(
    obs: &[SpanningLongObs],
    clusters: (&ClusterParams, &ClusterParams),
    (use_meth, min_share): (bool, f64),
) -> bool {
    let mut weights: [BTreeMap<u32, f64>; 2] = [BTreeMap::new(), BTreeMap::new()];
    for (o, (side, w)) in obs.iter().zip(phase_sides(obs, clusters, use_meth)) {
        *weights[side].entry(o.decomp.allele_bp).or_insert(0.0) += w;
    }
    match (unique_mode(&weights[0]), unique_mode(&weights[1])) {
        (Some((bp0, s0)), Some((bp1, s1))) => bp0 == bp1 && s0.min(s1) >= min_share,
        _ => false,
    }
}
