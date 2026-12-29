//! Somatic refit of a long-read het split: with two expanded alleles and a wide somatic spread,
//! the tech sd (growing with length) lets the longer cluster's tails steal the shorter allele's
//! upper reads (somhet HiFi 200/600 called 159). Wide splits are refitted with each cluster
//! scored at its own robust spread, or at one pooled spread when both are wide.

use super::{ClusterParams, SortedObs, SpanningLongObs, run_single_em_start, tech_unit_sd};
use crate::genotype::types::{AssayMode, TechMode};
use crate::num::u32_to_f64;

/// First value whose cumulative weight reaches `q * w_sum` (the last value if none, `0` if empty).
fn weighted_quantile(pairs: impl Iterator<Item = (f64, f64)>, w_sum: f64, q: f64) -> f64 {
    let mut pairs: Vec<(f64, f64)> = pairs.collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    sorted_weighted_quantile(pairs.into_iter(), w_sum, q)
}

/// [`weighted_quantile`] of pairs already in ascending value order.
pub(super) fn sorted_weighted_quantile(
    pairs: impl Iterator<Item = (f64, f64)>,
    w_sum: f64,
    q: f64,
) -> f64 {
    let (mut acc, mut last) = (0.0_f64, 0.0_f64);
    for (u, w) in pairs {
        (acc, last) = (acc + w, u);
        if acc >= q * w_sum {
            break;
        }
    }
    last
}

/// Robust unit sd (`1.4826 * weighted MAD`) of the reads around the cluster centre.
fn own_spread(obs: &[SpanningLongObs], weights: &[f64], mu: f64) -> f64 {
    let w_sum: f64 = weights.iter().sum::<f64>().max(1e-6);
    let dev = obs
        .iter()
        .zip(weights)
        .map(|(o, &w)| ((u32_to_f64(o.decomp.repcn) - mu).abs(), w));
    1.4826 * weighted_quantile(dev, w_sum, 0.5)
}

/// How the `EM` scores a cluster's unit counts.
#[derive(Clone, Copy)]
pub(super) enum Spread {
    /// The length-scaled tech sd (germline).
    Tech,
    /// Each cluster at its own robust spread around its upper median.
    Own,
    /// Both at one robust spread pooled around their medians: each cluster's own spread comes
    /// from the reads the split gave it, so the cluster owning the contested reads widens and
    /// takes more (somhet HiFi 200/600 both sd 100: three 429-449 reads went short, 249/637).
    Pooled,
}

/// The cluster scored at its own robust spread, never tighter than the tech sd.
fn with_own_spread(
    obs: &[SpanningLongObs],
    weights: &[f64],
    cl: ClusterParams,
    tech: TechMode,
) -> ClusterParams {
    let sd = own_spread(obs, weights, cl.mu_units).max(tech_unit_sd(cl.mu_units, tech));
    ClusterParams {
        unit_sd: Some(sd),
        ..cl
    }
}

/// Weighted median unit count of a cluster.
fn weighted_median(obs: &[SpanningLongObs], w: &[f64]) -> f64 {
    let w_sum: f64 = w.iter().sum::<f64>().max(1e-6);
    let units = obs.iter().map(|o| u32_to_f64(o.decomp.repcn));
    weighted_quantile(units.zip(w.iter().copied()), w_sum, 0.5)
}

/// The two clusters (responsibilities `r0`, `r1`) scored as `spread` says.
pub(super) fn with_spread(
    obs: &[SpanningLongObs],
    (r0, r1): (&[f64], &[f64]),
    (c0, c1): (ClusterParams, ClusterParams),
    (tech, spread): (TechMode, Spread),
) -> (ClusterParams, ClusterParams) {
    match spread {
        Spread::Tech => (c0, c1),
        Spread::Own => (
            with_own_spread(obs, r0, c0, tech),
            with_own_spread(obs, r1, c1, tech),
        ),
        Spread::Pooled => {
            let (m0, m1) = (weighted_median(obs, r0), weighted_median(obs, r1));
            let dev = obs
                .iter()
                .zip(r0.iter().zip(r1))
                .flat_map(|(o, (&w0, &w1))| {
                    let u = u32_to_f64(o.decomp.repcn);
                    [((u - m0).abs(), w0), ((u - m1).abs(), w1)]
                });
            let w_sum = (r0.iter().sum::<f64>() + r1.iter().sum::<f64>()).max(1e-6);
            let sd = 1.4826 * weighted_quantile(dev, w_sum, 0.5);
            let at = |cl: ClusterParams, mu: f64| ClusterParams {
                mu_units: mu,
                unit_sd: Some(sd.max(tech_unit_sd(mu, tech))),
                ..cl
            };
            (at(c0, m0), at(c1, m1))
        }
    }
}

/// Whether a fitted cluster is wider than `ratio` times its tech sd.
fn is_wide(cl: &ClusterParams, tech: TechMode, ratio: f64) -> bool {
    cl.unit_sd.unwrap_or(0.0) > ratio * tech_unit_sd(cl.mu_units, tech)
}

/// Whether the wider cluster holds a read past the narrower one's centre (`mu_units`, its 0.58
/// weighted quantile), on the far side from its own: in one dimension two alleles split the
/// reads into two runs, not nested ones.
fn wraps(
    obs: &[SpanningLongObs],
    resp: &[f64],
    (c0, c1): (&ClusterParams, &ClusterParams),
) -> bool {
    let wide_is_c0 = c0.unit_sd.unwrap_or(0.0) > c1.unit_sd.unwrap_or(0.0);
    let (narrow, wide) = if wide_is_c0 { (c1, c0) } else { (c0, c1) };
    let (above, mu) = (wide.mu_units > narrow.mu_units, narrow.mu_units);
    obs.iter().zip(resp).any(|(o, &r)| {
        let u = u32_to_f64(o.decomp.repcn);
        (r >= 0.5) == wide_is_c0 && if above { u < mu } else { u > mu }
    })
}

/// The het split's responsibilities, refitted from themselves when either cluster is wider than
/// `ratio` times its tech sd: each at its own spread, or at a pooled one when both stay wide;
/// otherwise (germline) unchanged.
pub(super) fn refit_wide_split(
    so: SortedObs<'_>,
    resp: Vec<f64>,
    mode: (TechMode, AssayMode),
    (use_meth, ratio): (bool, f64),
) -> Vec<f64> {
    let (tech, obs) = (mode.0, so.obs);
    let r_comp: Vec<f64> = resp.iter().map(|r| 1.0 - r).collect();
    let wide = [&resp, &r_comp].into_iter().any(|w| {
        let mu = weighted_median(obs, w);
        own_spread(obs, w, mu) > ratio * tech_unit_sd(mu, tech)
    });
    if !wide {
        return resp;
    }
    // From the tech-sd split itself: fresh starts settle on a wide cluster that swallows a
    // tight allele (somhet ONT 286/450 called 287/373).
    let em = |spread| run_single_em_start(so, resp.clone(), mode, (use_meth, spread));
    let (_, mut refit, mut c0, mut c1) = em(Spread::Own);
    // Whether a cluster is tight shows only after the refit: the tech split cuts anywhere.
    // A wide cluster wrapping round the tight one ran away instead: its own spread grew with
    // each tail it took, the tight one shrank to the tech sd (ws-26c, somspreadhifi 201/593
    // sweep-0004: the 8 long reads plus the short allele's tails were sized near 413).
    let both_wide = is_wide(&c0, tech, ratio) && is_wide(&c1, tech, ratio);
    if both_wide || wraps(obs, &refit, (&c0, &c1)) {
        (_, refit, c0, c1) = em(Spread::Pooled);
    }
    let narrow = c0.unit_sd.unwrap_or(0.0).min(c1.unit_sd.unwrap_or(0.0));
    // Centres closer than the narrower spread are one allele, not a split (ONT 256/398: 340/340).
    if (c0.mu_units - c1.mu_units).abs() < narrow {
        resp
    } else {
        refit
    }
}
