//! Adaptive (Abramson) kernel density for the per-locus insert-size histogram.
//!
//! A few hundred local pairs leave the insert tail sparse; a fixed narrow kernel turns each
//! lone long fragment into a spike, so a small allele-length shift swings that fragment's
//! likelihood by orders of magnitude. A Silverman pilot sets the body bandwidth and each
//! sample widens by `sqrt(g / pilot(x))`, clamped to `[h0, 8 h0]`.

use crate::num::{f64_to_u32_clamped, usize_to_f64};

/// Minimum pilot bandwidth in bp (the former fixed kernel).
const MIN_BANDWIDTH_BP: f64 = 6.0;
/// Upper clamp on a sample's bandwidth, as a multiple of the pilot bandwidth.
const MAX_WIDEN: f64 = 8.0;

/// Smoothed, unnormalized density over `0..=max_ins` from a weighted histogram.
pub(crate) fn adaptive_kde(raw: &[f64], max_ins: usize) -> Vec<f64> {
    let samples: Vec<(usize, f64)> = raw
        .iter()
        .enumerate()
        .take(max_ins + 1)
        .skip(1)
        .filter(|&(_, &w)| w > 0.0)
        .map(|(x, &w)| (x, w))
        .collect();
    let h0 = silverman_bandwidth(&samples);
    let pilot = pilot_at_samples(&samples, h0);
    let sw: f64 = samples.iter().map(|s| s.1).sum();
    let ln_g = samples
        .iter()
        .zip(&pilot)
        .map(|(s, &p)| s.1 * p.max(1e-300).ln())
        .sum::<f64>()
        / sw;
    let g = ln_g.exp();
    let widths: Vec<f64> = pilot
        .iter()
        .map(|&p| (h0 * (g / p.max(1e-300)).sqrt()).clamp(h0, MAX_WIDEN * h0))
        .collect();
    kde(&samples, &widths, max_ins)
}

/// Fixed-bandwidth pilot density evaluated at the sample points only (`O(n * 3 h0)`).
fn pilot_at_samples(samples: &[(usize, f64)], h0: f64) -> Vec<f64> {
    let reach = 3.0 * h0;
    let norm = 1.0 / (h0 * (2.0 * std::f64::consts::PI).sqrt());
    samples
        .iter()
        .enumerate()
        .map(|(i, &(x, _))| {
            let xf = usize_to_f64(x);
            let near = |s: &&(usize, f64)| (usize_to_f64(s.0) - xf).abs() <= reach;
            let up = samples[i..].iter().take_while(near);
            let down = samples[..i].iter().rev().take_while(near);
            up.chain(down)
                .map(|&(y, w)| {
                    let z = (usize_to_f64(y) - xf) / h0;
                    w * norm * (-0.5 * z * z).exp()
                })
                .sum()
        })
        .collect()
}

/// `0.9 * min(sd, IQR / 1.34) * n_eff^(-1/5)`, floored at [`MIN_BANDWIDTH_BP`].
fn silverman_bandwidth(samples: &[(usize, f64)]) -> f64 {
    let sw: f64 = samples.iter().map(|s| s.1).sum();
    let sw2: f64 = samples.iter().map(|s| s.1 * s.1).sum();
    if sw <= 0.0 {
        return MIN_BANDWIDTH_BP;
    }
    let mean = samples
        .iter()
        .map(|&(x, w)| usize_to_f64(x) * w)
        .sum::<f64>()
        / sw;
    let var = samples
        .iter()
        .map(|&(x, w)| w * (usize_to_f64(x) - mean).powi(2))
        .sum::<f64>()
        / sw;
    let quantile = |q: f64| {
        let mut acc = 0.0;
        samples
            .iter()
            .find(|s| {
                acc += s.1;
                acc >= q * sw
            })
            .map_or(0.0, |s| usize_to_f64(s.0))
    };
    let iqr = quantile(0.75) - quantile(0.25);
    let spread = if iqr > 0.0 {
        var.sqrt().min(iqr / 1.34)
    } else {
        var.sqrt()
    };
    let n_eff = (sw * sw / sw2.max(1e-300)).max(1.0);
    (0.9 * spread * n_eff.powf(-0.2)).max(MIN_BANDWIDTH_BP)
}

/// Gaussian KDE with per-sample bandwidth `widths[i]` (3 h reach); each sample keeps mass `w`.
fn kde(samples: &[(usize, f64)], widths: &[f64], max_ins: usize) -> Vec<f64> {
    let mut out = vec![0.0_f64; max_ins + 1];
    for (&(x, w), &h) in samples.iter().zip(widths) {
        let norm = w / (h * (2.0 * std::f64::consts::PI).sqrt());
        let reach = f64_to_u32_clamped((3.0 * h).ceil()) as usize;
        let lo = x.saturating_sub(reach).max(1);
        let hi = x.saturating_add(reach).min(max_ins);
        for (t, slot) in out.iter_mut().enumerate().take(hi + 1).skip(lo) {
            let z = (usize_to_f64(t) - usize_to_f64(x)) / h;
            *slot += norm * (-0.5 * z * z).exp();
        }
    }
    out
}
