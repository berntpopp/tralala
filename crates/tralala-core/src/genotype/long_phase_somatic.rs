//! Somatic refit of a long-read het split: with two expanded alleles and a wide somatic spread,
//! the tech sd (growing with length) lets the longer cluster's tails steal the shorter allele's
//! upper reads (somhet HiFi 200/600 called 159). Wide splits are refitted with each cluster
//! scored at its own robust spread.

use super::{ClusterParams, SpanningLongObs, run_single_em_start, tech_unit_sd};
use crate::genotype::types::{AssayMode, TechMode};
use crate::num::u32_to_f64;

/// First value whose cumulative weight reaches `q * w_sum` (the last value if none, `0` if empty).
pub(super) fn weighted_quantile(
    pairs: impl Iterator<Item = (f64, f64)>,
    w_sum: f64,
    q: f64,
) -> f64 {
    let mut pairs: Vec<(f64, f64)> = pairs.collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut acc = 0.0_f64;
    for &(u, w) in &pairs {
        acc += w;
        if acc >= q * w_sum {
            return u;
        }
    }
    pairs.last().map_or(0.0, |x| x.0)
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

/// The cluster scored at its own robust spread, never tighter than the tech sd.
pub(super) fn with_own_spread(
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

/// The het split's responsibilities, refitted from themselves with each cluster at its own
/// spread when either cluster is wider than `ratio` times its tech sd; otherwise
/// (germline) unchanged.
pub(super) fn refit_wide_split(
    obs: &[SpanningLongObs],
    resp: Vec<f64>,
    mode: (TechMode, AssayMode),
    (use_meth, ratio): (bool, f64),
) -> Vec<f64> {
    let tech = mode.0;
    let r_comp: Vec<f64> = resp.iter().map(|r| 1.0 - r).collect();
    let wide = [&resp, &r_comp].into_iter().any(|w| {
        let w_sum: f64 = w.iter().sum::<f64>().max(1e-6);
        let units = obs.iter().map(|o| u32_to_f64(o.decomp.repcn));
        let mu = weighted_quantile(units.zip(w.iter().copied()), w_sum, 0.5);
        own_spread(obs, w, mu) > ratio * tech_unit_sd(mu, tech)
    });
    if !wide {
        return resp;
    }
    // From the tech-sd split itself: fresh starts settle on a wide cluster that swallows a
    // tight allele (somhet ONT 286/450 called 287/373).
    let (_, refit, c0, c1) = run_single_em_start(obs, resp.clone(), mode, (use_meth, true));
    let narrow = c0.unit_sd.unwrap_or(0.0).min(c1.unit_sd.unwrap_or(0.0));
    // Centres closer than the narrower spread are one allele, not a split (ONT 256/398: 340/340).
    if (c0.mu_units - c1.mu_units).abs() < narrow {
        resp
    } else {
        refit
    }
}
