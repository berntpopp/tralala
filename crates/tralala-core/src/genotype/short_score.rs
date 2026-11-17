//! The tuple log-likelihood of the short-read genotyper ([`super`]).

use super::{GridPoint, ModelTables, short_lower_bound};
use crate::genotype::gc_bias::gc_bias_laplace::{Eval, Mat, laplace};
use crate::genotype::gc_bias::{Basis, FITTED, MAX_KNOTS, is_fitted, log_bias};
use crate::num::{ln_neg_binomial_pmf, u64_to_f64, usize_to_f64};

/// Log-likelihood of a genotype tuple; a tuple holding an allele with fragment-`GC` bias
/// (`gc_bias`) is scored by its Laplace marginal over the bias curve.
pub(super) fn score_genotype_tuple(indices: &[usize], tbl: &ModelTables) -> f64 {
    let biased = indices.iter().any(|&i| tbl.points[i].bias.is_some());
    match tbl.bias.filter(|_| biased) {
        Some(shape) => {
            let fixed = fitted_part(indices, tbl);
            laplace(shape, |x| score_eval(indices, tbl, (&fixed.0, fixed.1), x))
        }
        None => score_plain(indices, tbl),
    }
}

fn score_plain(indices: &[usize], tbl: &ModelTables) -> f64 {
    let p = &tbl.params;
    let inv_p = 1.0 / usize_to_f64(indices.len().max(1));
    let mut ln_prob = 0.0_f64;

    for idx in indices {
        ln_prob += p.branch_prior_weight * tbl.points[*idx].ln_prior;
    }
    let (s, first_airr) = short_lower_bound::tuple_irr_scale(indices, tbl);
    for (f_i, &frd) in tbl.frd_rates.iter().enumerate() {
        let k = if f_i >= first_airr { s } else { 1.0 };
        let mut sum_rate = frd;
        for &g_i in indices {
            sum_rate = k.mul_add(tbl.points[g_i].frag_rates[f_i], sum_rate);
        }
        ln_prob += (sum_rate * inv_p).max(1e-300).ln();
    }

    let total_lambda: f64 = indices
        .iter()
        .map(|&g_i| (s - 1.0).mul_add(tbl.points[g_i].irr_lambda, tbl.points[g_i].big_lambda))
        .sum();
    let phi = p.gamma_poisson_phi;
    let inv_phi = 1.0 / phi;
    let n_loc_f = usize_to_f64(tbl.n_local);
    ln_prob += n_loc_f * usize_to_f64(indices.len()).ln();
    ln_prob -= (n_loc_f + inv_phi) * (1.0 + phi * total_lambda).ln();

    for (m_i, &k_irr) in tbl.pirr_counts.iter().enumerate() {
        let mut mu_m = p.irr_background_mean;
        for &g_i in indices {
            mu_m = s.mul_add(tbl.points[g_i].motif_mu_irr[m_i], mu_m);
        }
        if k_irr > 0 || mu_m > p.irr_background_mean + 1e-6 {
            ln_prob += ln_neg_binomial_pmf(k_irr, mu_m, phi);
        }
    }
    ln_prob
}

/// A sum `Q(x) = sum c · exp(log b(x))` with its gradient and Hessian over the first `k` knots.
struct Sum {
    v: f64,
    d: [f64; MAX_KNOTS],
    d2: Mat,
    k: usize,
    /// Some term carries a bias (else the derivatives are zero).
    biased: bool,
}

impl Sum {
    const fn new(v: f64, k: usize) -> Self {
        Self {
            v,
            d: [0.0; MAX_KNOTS],
            d2: [[0.0; MAX_KNOTS]; MAX_KNOTS],
            k,
            biased: false,
        }
    }

    /// Adds `c · exp(log b)` of `basis` at `x`; returns the term.
    fn add(&mut self, c: f64, basis: &Basis, x: &[f64]) -> f64 {
        if is_fitted(basis) {
            self.v += c;
            return c;
        }
        self.biased = true;
        let t = c * log_bias(basis, x).exp();
        self.v += t;
        for &(i, w) in basis.iter().filter(|b| b.1 > 0.0) {
            self.d[i] += t * w;
            for &(j, u) in basis.iter().filter(|b| b.1 > 0.0) {
                self.d2[i][j] += t * w * u;
            }
        }
        t
    }

    /// Adds `F(Q)` to `acc` by the chain rule, given `F(Q)`, `F'(Q)`, `F''(Q)`.
    fn chain(&self, acc: &mut Eval, (val, d1, d2): (f64, f64, f64)) {
        acc.f += val;
        if !self.biased {
            return;
        }
        for i in 0..self.k {
            acc.g[i] += d1 * self.d[i];
            for j in 0..self.k {
                acc.h[i][j] += (d2 * self.d[i]).mul_add(self.d[j], d1 * self.d2[i][j]);
            }
        }
    }
}

/// `(rate, basis)` of point `pt` for local fragment `f_i` (fitted without bias).
fn frag_term(pt: &GridPoint, f_i: usize) -> (f64, &Basis) {
    let b = pt.bias.as_ref().map_or(&FITTED, |b| &b.frag[f_i]);
    (pt.frag_rates[f_i], b)
}

/// `(biased fragments, prior + log-rates of the others)`: the part of [`score_eval`] that
/// does not depend on the bias.
fn fitted_part(indices: &[usize], tbl: &ModelTables) -> (Vec<usize>, f64) {
    let p = &tbl.params;
    let inv_p = 1.0 / usize_to_f64(indices.len().max(1));
    let mut fixed: f64 = (indices.iter())
        .map(|&i| p.branch_prior_weight * tbl.points[i].ln_prior)
        .sum();
    let (s, first_airr) = short_lower_bound::tuple_irr_scale(indices, tbl);
    let mut live = Vec::new();
    for (f_i, &frd) in tbl.frd_rates.iter().enumerate() {
        if indices
            .iter()
            .any(|&g| !is_fitted(frag_term(&tbl.points[g], f_i).1))
        {
            live.push(f_i);
            continue;
        }
        let k = if f_i >= first_airr { s } else { 1.0 };
        let rate = (indices.iter()).fold(frd, |a, &g| k.mul_add(tbl.points[g].frag_rates[f_i], a));
        fixed += (rate * inv_p).max(1e-300).ln();
    }
    (live, fixed)
}

/// [`score_plain`] at the bias factors `curve`, with its gradient and Hessian; `fixed`: the
/// biased fragments and the rest's [`fitted_part`].
fn score_eval(
    indices: &[usize],
    tbl: &ModelTables,
    (live, fixed): (&[usize], f64),
    curve: &[f64; MAX_KNOTS],
) -> Eval {
    let dims = tbl.bias.map_or(0, |b| b.0);
    let inv_p = 1.0 / usize_to_f64(indices.len().max(1));
    let mut acc = Eval::flat(fixed);
    let (scale, first_airr) = short_lower_bound::tuple_irr_scale(indices, tbl);
    for &f_i in live {
        let kf = if f_i >= first_airr { scale } else { 1.0 };
        let mut rate = Sum::new(tbl.frd_rates[f_i], dims);
        for &g in indices {
            let (r, basis) = frag_term(&tbl.points[g], f_i);
            rate.add(kf * r, basis, curve);
        }
        let v = rate.v * inv_p;
        if v > 1e-300 {
            let inv = 1.0 / rate.v;
            rate.chain(&mut acc, (v.ln(), inv, -inv * inv));
        } else {
            acc.f += 1e-300_f64.ln();
        }
    }
    add_count_term(&mut acc, (indices, tbl), (scale, dims), curve);
    add_pure_terms(&mut acc, (indices, tbl), (scale, dims), curve);
    acc
}

/// The Gamma-Poisson count of local fragments.
fn add_count_term(
    acc: &mut Eval,
    (indices, tbl): (&[usize], &ModelTables),
    (scale, dims): (f64, usize),
    curve: &[f64; MAX_KNOTS],
) {
    let phi = tbl.params.gamma_poisson_phi;
    let n_loc = usize_to_f64(tbl.n_local);
    let mut lam = Sum::new(0.0, dims);
    for &g in indices {
        let pt = &tbl.points[g];
        match &pt.bias {
            Some(bias) => {
                for (basis, rate) in &bias.lambda {
                    lam.add(*rate, basis, curve);
                }
                lam.add((scale - 1.0) * pt.irr_lambda, &bias.airr, curve);
            }
            None => lam.v += (scale - 1.0).mul_add(pt.irr_lambda, pt.big_lambda),
        }
    }
    let den = phi.mul_add(lam.v, 1.0);
    let val = n_loc * usize_to_f64(indices.len()).ln() - (n_loc + 1.0 / phi) * den.ln();
    let num = n_loc.mul_add(phi, 1.0);
    lam.chain(acc, (val, -num / den, num * phi / (den * den)));
}

/// The pooled pure in-repeat pairs (negative binomial per motif).
fn add_pure_terms(
    acc: &mut Eval,
    (indices, tbl): (&[usize], &ModelTables),
    (scale, dims): (f64, usize),
    curve: &[f64; MAX_KNOTS],
) {
    let p = &tbl.params;
    let phi = p.gamma_poisson_phi;
    for (m_i, &k_irr) in tbl.pirr_counts.iter().enumerate() {
        let mut mu = Sum::new(p.irr_background_mean, dims);
        for &g in indices {
            let pt = &tbl.points[g];
            let basis = pt.bias.as_ref().map_or(&FITTED, |b| &b.pure);
            mu.add(scale * pt.motif_mu_irr[m_i], basis, curve);
        }
        if k_irr > 0 || mu.v > p.irr_background_mean + 1e-6 {
            let (kk, den) = (u64_to_f64(k_irr), phi.mul_add(mu.v, 1.0));
            let d1 = kk / mu.v - kk.mul_add(phi, 1.0) / den;
            let d2 = -kk / (mu.v * mu.v) + kk.mul_add(phi, 1.0) * phi / (den * den);
            mu.chain(acc, (ln_neg_binomial_pmf(k_irr, mu.v, phi), d1, d2));
        }
    }
}
