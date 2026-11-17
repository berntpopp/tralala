//! Laplace marginal of a tuple's log-likelihood over the `GC` bias curve ([`super`]).
//!
//! Damped Newton from the fitted curve (`x = 0`) to the posterior mode, then
//! `ln L(x*) - x*'Px*/2 + ln det P / 2 - ln det(P - H) / 2` (`P`: random-walk prior precision,
//! `H`: Hessian of `ln L`). Deterministic: fixed start, fixed iteration cap. The last two of
//! the `k` dimensions are the anchored and the pure in-repeat factors, the others the curve's
//! knots.

use super::MAX_KNOTS;

/// A `K x K` matrix (`K <= MAX_KNOTS`).
pub(crate) type Mat = [[f64; MAX_KNOTS]; MAX_KNOTS];

/// `ln L`, its gradient and Hessian at a curve.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Eval {
    pub(crate) f: f64,
    pub(crate) g: [f64; MAX_KNOTS],
    pub(crate) h: Mat,
}

impl Eval {
    /// `ln L = f` with zero derivatives.
    pub(crate) const fn flat(f: f64) -> Self {
        Self {
            f,
            g: [0.0; MAX_KNOTS],
            h: [[0.0; MAX_KNOTS]; MAX_KNOTS],
        }
    }
}

/// Precision and `ln det` of the prior: a random walk `x_1 ~ N(0, s^2)`,
/// `x_i - x_(i-1) ~ N(0, s^2)` over the `k - 2` curve knots, and the anchored and the pure
/// in-repeat factors `N(0, (k - 2) s^2)` on their own (the curve's sd at its last knot).
fn prior_precision(dims: usize, sd: f64) -> (Mat, f64) {
    let mut prec = [[0.0; MAX_KNOTS]; MAX_KNOTS];
    let inv = 1.0 / (sd * sd);
    let knots = dims.saturating_sub(2);
    let var_irr = crate::num::usize_to_f64(knots.max(1)) * sd * sd;
    for i in 0..dims {
        prec[i][i] = match i {
            i if i >= knots => 1.0 / var_irr,
            i if i + 1 < knots => 2.0 * inv,
            _ => inv,
        };
        if i + 1 < knots {
            prec[i][i + 1] = -inv;
            prec[i + 1][i] = -inv;
        }
    }
    let ln_det = (-2.0 * crate::num::usize_to_f64(knots)).mul_add(
        sd.ln(),
        -crate::num::usize_to_f64(dims - knots) * var_irr.ln(),
    );
    (prec, ln_det)
}

/// Cholesky factor of the leading `k x k` block and its `ln det`, `None` unless positive definite.
fn cholesky(mat: &Mat, k: usize) -> Option<(Mat, f64)> {
    let mut low = [[0.0; MAX_KNOTS]; MAX_KNOTS];
    let mut ln_det = 0.0;
    for i in 0..k {
        for j in 0..=i {
            let acc: f64 = (0..j).map(|m| low[i][m] * low[j][m]).sum();
            if i == j {
                let diag = mat[i][i] - acc;
                if diag <= 1e-12 || !diag.is_finite() {
                    return None;
                }
                low[i][i] = diag.sqrt();
                ln_det += 2.0 * low[i][i].ln();
            } else {
                low[i][j] = (mat[i][j] - acc) / low[j][j];
            }
        }
    }
    Some((low, ln_det))
}

/// Solves `L L' y = b`.
fn solve(low: &Mat, k: usize, rhs: &[f64; MAX_KNOTS]) -> [f64; MAX_KNOTS] {
    let mut sol = [0.0; MAX_KNOTS];
    for i in 0..k {
        let acc: f64 = (0..i).map(|m| low[i][m] * sol[m]).sum();
        sol[i] = (rhs[i] - acc) / low[i][i];
    }
    for i in (0..k).rev() {
        let acc: f64 = (i + 1..k).map(|m| low[m][i] * sol[m]).sum();
        sol[i] = (sol[i] - acc) / low[i][i];
    }
    sol
}

/// `P - H`, damped by `damp · P` (always positive definite for a large enough `damp`).
fn neg_hessian(p: &Mat, h: &Mat, k: usize, damp: f64) -> Mat {
    let mut a = [[0.0; MAX_KNOTS]; MAX_KNOTS];
    for i in 0..k {
        for j in 0..k {
            a[i][j] = (1.0 + damp).mul_add(p[i][j], -h[i][j]);
        }
    }
    a
}

/// The first positive-definite damping of `P - H` and its factor.
fn damped_factor(p: &Mat, h: &Mat, k: usize) -> (Mat, f64) {
    let mut damp = 0.0;
    for _ in 0..12 {
        if let Some(f) = cholesky(&neg_hessian(p, h, k, damp), k) {
            return f;
        }
        damp = if damp == 0.0 { 1.0 } else { damp * 10.0 };
    }
    cholesky(p, k).unwrap_or(([[0.0; MAX_KNOTS]; MAX_KNOTS], 0.0))
}

/// `ln L(x) - x'Px/2`.
fn objective(e: &Eval, p: &Mat, x: &[f64; MAX_KNOTS], k: usize) -> f64 {
    let quad: f64 = (0..k)
        .map(|i| x[i] * (0..k).map(|j| p[i][j] * x[j]).sum::<f64>())
        .sum();
    0.5f64.mul_add(-quad, e.f)
}

/// The Laplace marginal of `ln L` over `dims` factors (curve step sd `sd`, see
/// [`prior_precision`]), from at most `iters` Newton steps.
pub(crate) fn laplace(
    (dims, sd, iters): (usize, f64, usize),
    mut eval: impl FnMut(&[f64; MAX_KNOTS]) -> Eval,
) -> f64 {
    let (prec, ln_det_p) = prior_precision(dims, sd);
    let mut curve = [0.0; MAX_KNOTS];
    let mut cur = eval(&curve);
    for _ in 0..iters {
        let (low, _) = damped_factor(&prec, &cur.h, dims);
        let mut grad = cur.g;
        for (i, g) in grad.iter_mut().enumerate().take(dims) {
            *g -= (0..dims).map(|j| prec[i][j] * curve[j]).sum::<f64>();
        }
        let delta = solve(&low, dims, &grad);
        let Some((next, ev, step)) = line_search((&curve, &cur), &delta, (&prec, dims), &mut eval)
        else {
            break;
        };
        (curve, cur) = (next, ev);
        if delta.iter().take(dims).all(|d| (step * d).abs() < 1e-4) {
            break;
        }
    }
    let neg_h = neg_hessian(&prec, &cur.h, dims, 0.0);
    let ln_det_a = cholesky(&neg_h, dims).map_or(ln_det_p, |f| f.1);
    0.5f64.mul_add(ln_det_p - ln_det_a, objective(&cur, &prec, &curve, dims))
}

/// Backtracking: the first of steps `1, 1/2, ..., 1/16` along `delta` that does not lower the
/// objective, with its evaluation and step.
fn line_search(
    (x, e): (&[f64; MAX_KNOTS], &Eval),
    delta: &[f64; MAX_KNOTS],
    (p, k): (&Mat, usize),
    eval: &mut impl FnMut(&[f64; MAX_KNOTS]) -> Eval,
) -> Option<([f64; MAX_KNOTS], Eval, f64)> {
    let base = objective(e, p, x, k);
    let mut step = 1.0_f64;
    for _ in 0..5 {
        let mut xn = *x;
        for i in 0..k {
            xn[i] = step.mul_add(delta[i], x[i]);
        }
        let en = eval(&xn);
        if objective(&en, p, &xn, k) >= base - 1e-9 {
            return Some((xn, en, step));
        }
        step *= 0.5;
    }
    None
}

#[cfg(test)]
mod tests {
    use super::{Eval, MAX_KNOTS, laplace};

    /// A Gaussian `ln L` makes the Laplace marginal exact: `ln L = -a (x - m)^2 / 2` under
    /// `x ~ N(0, s^2)` integrates to `-(a m^2) / (2 (1 + a s^2)) - ln(1 + a s^2) / 2`.
    #[test]
    fn gaussian_likelihood_is_exact() {
        let (a, m, s) = (40.0, 0.7, 0.4);
        // One curve knot plus the two in-repeat factors; the likelihood sees the pure one only.
        let eval_pure = |x: &[f64; MAX_KNOTS]| {
            let mut e = Eval::flat(-0.5 * a * (x[2] - m).powi(2));
            e.g[2] = -a * (x[2] - m);
            e.h[2][2] = -a;
            e
        };
        let got = laplace((3, s, 20), eval_pure);
        let v = a * s * s;
        let want = -(a * m * m) / (2.0 * (1.0 + v)) - 0.5 * (1.0 + v).ln();
        assert!((got - want).abs() < 1e-6, "{got} vs {want}");
        // An uninformative likelihood leaves ln L (the prior integrates to one).
        let flat = laplace((4, s, 20), |_| Eval::flat(-3.0));
        assert!((flat + 3.0).abs() < 1e-9, "{flat}");
    }
}
