//! Numeric cast helpers and pure log-space statistical primitives.

use crate::error::CoreError;

const HALF_LN_TWO_PI: f64 = 0.918_938_533_204_672_8;
const LANCZOS_G: f64 = 7.0;
const LANCZOS_COEFFS: [f64; 9] = [
    0.999_999_999_999_809_9,
    676.520_368_121_885_1,
    -1_259.139_216_722_402_8,
    771.323_428_777_653_1,
    -176.615_029_162_140_6,
    12.507_343_278_686_905,
    -0.138_571_095_265_720_12,
    9.984_369_578_019_572e-6,
    1.505_632_735_149_311_6e-7,
];

/// Converts `usize` to `f64` in one audited place.
#[inline]
#[must_use]
#[expect(
    clippy::cast_precision_loss,
    reason = "genomic counts and lengths fit well within 53-bit f64 mantissa scale"
)]
pub const fn usize_to_f64(x: usize) -> f64 {
    x as f64
}

/// Converts `u64` to `f64` in one audited place.
#[inline]
#[must_use]
#[expect(
    clippy::cast_precision_loss,
    reason = "depth and read counts fit within f64 dynamic range"
)]
pub const fn u64_to_f64(x: u64) -> f64 {
    x as f64
}

/// Converts `u32` to `f64` losslessly.
#[inline]
#[must_use]
pub const fn u32_to_f64(x: u32) -> f64 {
    x as f64
}

/// Converts `i64` to `f64` in one audited place.
#[inline]
#[must_use]
#[expect(
    clippy::cast_precision_loss,
    reason = "genomic coordinate deltas fit within f64 dynamic range"
)]
pub const fn i64_to_f64(x: i64) -> f64 {
    x as f64
}

/// Rounds and clamps a finite `f64` into `[0, u32::MAX]`, mapping `NaN` or negatives to `0`.
#[inline]
#[must_use]
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "explicitly clamped to [0.0, f64::from(u32::MAX)] after NaN guard"
)]
pub fn f64_to_u32_clamped(x: f64) -> u32 {
    if x.is_nan() || x <= 0.0 {
        return 0;
    }
    let max = f64::from(u32::MAX);
    if x >= max {
        return u32::MAX;
    }
    x.round() as u32
}

/// Computes `ln(exp(a) + exp(b))` without overflow or underflow.
#[inline]
#[must_use]
pub fn ln_add_exp(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        return f64::NAN;
    }
    let hi = a.max(b);
    let lo = a.min(b);
    if hi.is_infinite() {
        return hi;
    }
    hi + (lo - hi).exp().ln_1p()
}

/// Computes `ln(sum_i exp(xs[i]))` without overflow or underflow.
#[must_use]
pub fn logsumexp(xs: &[f64]) -> f64 {
    let mut max_val = f64::NEG_INFINITY;
    for &x in xs {
        if x.is_nan() {
            return f64::NAN;
        }
        if x > max_val {
            max_val = x;
        }
    }
    if max_val.is_infinite() {
        return max_val;
    }
    let sum_exp: f64 = xs.iter().map(|&x| (x - max_val).exp()).sum();
    max_val + sum_exp.ln()
}

/// Computes `ln(exp(a) - exp(b))` for `a >= b` with full cancellation-free precision.
pub fn ln_sub_exp(a: f64, b: f64) -> Result<f64, CoreError> {
    if a.is_nan() || b.is_nan() || a < b {
        return Err(CoreError::NumericDomain(format!(
            "ln_sub_exp requires finite-ordered a >= b, got a={a}, b={b}"
        )));
    }
    if a.is_infinite() && a.is_sign_positive() && b.is_infinite() && b.is_sign_positive() {
        return Err(CoreError::NumericDomain(
            "ln_sub_exp(+inf, +inf) is indeterminate".to_owned(),
        ));
    }
    if a <= b {
        return Ok(f64::NEG_INFINITY);
    }
    if b.is_infinite() && b.is_sign_negative() {
        return Ok(a);
    }
    if a.is_infinite() && a.is_sign_positive() {
        return Ok(f64::INFINITY);
    }
    let diff = b - a;
    if diff > -std::f64::consts::LN_2 {
        Ok(a + (-diff.exp_m1()).ln())
    } else {
        Ok(a + (-diff.exp()).ln_1p())
    }
}

/// Computes `ln(Gamma(x))` for `x > 0` via a 9-term Lanczos approximation.
#[must_use]
pub fn ln_gamma(x: f64) -> f64 {
    if x.is_nan() || x <= 0.0 {
        return f64::NAN;
    }
    if x.is_infinite() {
        return f64::INFINITY;
    }
    if x < 0.5 {
        let sin_pi_x = (std::f64::consts::PI * x).sin().abs();
        if sin_pi_x <= 0.0 {
            return f64::INFINITY;
        }
        return std::f64::consts::PI.ln() - sin_pi_x.ln() - ln_gamma(1.0 - x);
    }

    let z = x - 1.0;
    let mut acc = LANCZOS_COEFFS[0];
    for (idx, &coeff) in LANCZOS_COEFFS.iter().enumerate().skip(1) {
        acc += coeff / (z + usize_to_f64(idx));
    }
    let t = z + LANCZOS_G + 0.5;
    (z + 0.5).mul_add(t.ln(), HALF_LN_TWO_PI - t) + acc.ln()
}

/// Computes `ln P(K = k | lambda)` for a Poisson random variable.
#[must_use]
pub fn ln_poisson_pmf(k: u64, lambda: f64) -> f64 {
    if lambda.is_nan() || lambda < 0.0 {
        return f64::NAN;
    }
    if lambda <= 0.0 {
        return if k == 0 { 0.0 } else { f64::NEG_INFINITY };
    }
    if k == 0 {
        return -lambda;
    }
    let kf = u64_to_f64(k);
    kf.mul_add(lambda.ln(), -lambda) - ln_gamma(kf + 1.0)
}

fn rising_log_ratio(k: u64, phi: f64) -> f64 {
    let kf = u64_to_f64(k);
    if kf * phi <= 5e-3 {
        let km1 = kf - 1.0;
        let s1 = 0.5 * kf * km1;
        let s2 = km1 * kf * (2.0 * kf - 1.0) / 6.0;
        let s3 = s1 * s1;
        let s4 = km1 * kf * (2.0 * kf - 1.0) * (3.0 * kf * kf - 3.0 * kf - 1.0) / 30.0;
        let p2 = phi * phi;
        return phi * s1 - 0.5 * p2 * s2 + (p2 * phi / 3.0) * s3 - 0.25 * (p2 * p2) * s4;
    }
    let r = 1.0 / phi;
    ln_gamma(kf + r) - ln_gamma(r) - kf * r.ln()
}

/// Computes `ln P(K = k | mean, phi)` for a Negative Binomial (`Var = mean + phi * mean^2`).
///
/// Smoothly reduces to `ln_poisson_pmf(k, mean)` when `overdispersion_phi <= 1e-12`.
#[must_use]
pub fn ln_neg_binomial_pmf(k: u64, mean: f64, overdispersion_phi: f64) -> f64 {
    if mean.is_nan() || overdispersion_phi.is_nan() || mean < 0.0 || overdispersion_phi < 0.0 {
        return f64::NAN;
    }
    if mean <= 0.0 {
        return if k == 0 { 0.0 } else { f64::NEG_INFINITY };
    }
    if overdispersion_phi <= 1e-12 {
        return ln_poisson_pmf(k, mean);
    }
    let ln1p_phi_mu = (overdispersion_phi * mean).ln_1p();
    let zero_term = -ln1p_phi_mu / overdispersion_phi;
    if k == 0 {
        return zero_term;
    }
    let kf = u64_to_f64(k);
    rising_log_ratio(k, overdispersion_phi) + kf * (mean.ln() - ln1p_phi_mu) - ln_gamma(kf + 1.0)
        + zero_term
}

/// Computes `ln P(K = k | n, p)` for a Binomial random variable.
#[must_use]
pub fn ln_binomial_pmf(k: u64, n: u64, p: f64) -> f64 {
    if p.is_nan() || !(0.0..=1.0).contains(&p) {
        return f64::NAN;
    }
    if k > n {
        return f64::NEG_INFINITY;
    }
    if p <= 0.0 {
        return if k == 0 { 0.0 } else { f64::NEG_INFINITY };
    }
    if p >= 1.0 {
        return if k == n { 0.0 } else { f64::NEG_INFINITY };
    }
    let kf = u64_to_f64(k);
    let nf = u64_to_f64(n);
    let ln_comb = ln_gamma(nf + 1.0) - ln_gamma(kf + 1.0) - ln_gamma(nf - kf + 1.0);
    ln_comb + kf.mul_add(p.ln(), (nf - kf) * (-p).ln_1p())
}

/// Computes exact upper-tail log-probability `ln P(Bin(n, p0) >= k)` via log-anchored
/// ratio recurrence without underflow even at `< 1e-500`.
///
/// Returns `None` when `k > n` or `p0` is outside `0.0..1.0`.
#[must_use]
pub fn exact_binomial_tail_ln(k: u64, n: u64, p0: f64) -> Option<f64> {
    if k > n || p0.is_nan() || !(0.0..1.0).contains(&p0) {
        return None;
    }
    if k == 0 {
        return Some(0.0);
    }
    if p0 <= 0.0 {
        return Some(f64::NEG_INFINITY);
    }
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "0 <= (n + 1) * p0 <= n + 1; clamped to n"
    )]
    let mode = ((u64_to_f64(n.saturating_add(1)) * p0).floor() as u64).min(n);
    let anchor = k.max(mode);
    let ln_anchor = ln_binomial_pmf(anchor, n, p0);
    let odds = p0 / (1.0 - p0);
    let mut sum = 1.0_f64;

    let mut term = 1.0_f64;
    for j in anchor..n {
        term *= (u64_to_f64(n - j) / u64_to_f64(j + 1)) * odds;
        sum += term;
        if term < 1e-16 * sum {
            break;
        }
    }
    if k < anchor {
        let inv_odds = (1.0 - p0) / p0;
        let mut down = 1.0_f64;
        for j in (k..anchor).rev() {
            down *= (u64_to_f64(j + 1) / u64_to_f64(n - j)) * inv_odds;
            sum += down;
            if down < 1e-16 * sum {
                break;
            }
        }
    }
    Some((ln_anchor + sum.ln()).min(0.0))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn approx_eq(a: f64, b: f64, tol: f64) -> bool {
        if a.to_bits() == b.to_bits() {
            return true;
        }
        (a - b).abs() <= tol
    }

    #[test]
    fn cast_helpers_behave_accurately_and_clamp_bounds() {
        assert!(approx_eq(usize_to_f64(42), 42.0, 1e-15));
        assert!(approx_eq(u64_to_f64(10_000), 10_000.0, 1e-15));
        assert!(approx_eq(u32_to_f64(99), 99.0, 1e-15));
        assert!(approx_eq(i64_to_f64(-125), -125.0, 1e-15));
        assert_eq!(f64_to_u32_clamped(f64::NAN), 0);
        assert_eq!(f64_to_u32_clamped(-5.2), 0);
        assert_eq!(f64_to_u32_clamped(14.6), 15);
        assert_eq!(f64_to_u32_clamped(1e18), u32::MAX);
    }

    #[test]
    fn ln_add_exp_and_logsumexp_handle_extremes_and_neg_infinity() {
        assert_eq!(
            ln_add_exp(f64::NEG_INFINITY, f64::NEG_INFINITY).to_bits(),
            f64::NEG_INFINITY.to_bits()
        );
        assert!(approx_eq(ln_add_exp(f64::NEG_INFINITY, -3.5), -3.5, 1e-15));
        assert!(approx_eq(
            ln_add_exp(-1000.0, -1000.0),
            -1000.0 + 2.0_f64.ln(),
            1e-13
        ));
        assert!(approx_eq(
            ln_add_exp(1000.0, 1000.0),
            1000.0 + 2.0_f64.ln(),
            1e-13
        ));
        assert!(ln_add_exp(f64::NAN, 1.0).is_nan());

        assert_eq!(logsumexp(&[]).to_bits(), f64::NEG_INFINITY.to_bits());
        assert_eq!(
            logsumexp(&[f64::NEG_INFINITY, f64::NEG_INFINITY]).to_bits(),
            f64::NEG_INFINITY.to_bits()
        );
        assert!(logsumexp(&[0.0, f64::NAN]).is_nan());
        let vals = [-20_000.0, -20_001.0, -20_002.0];
        let expected = -20_000.0 + (1.0 + (-1.0_f64).exp() + (-2.0_f64).exp()).ln();
        assert!(approx_eq(logsumexp(&vals), expected, 1e-13));
    }

    #[test]
    fn ln_sub_exp_handles_close_operands_and_domain_errors() {
        assert!(ln_sub_exp(-5.0, -4.0).is_err());
        assert!(ln_sub_exp(f64::NAN, 0.0).is_err());
        assert!(ln_sub_exp(f64::INFINITY, f64::INFINITY).is_err());
        assert_eq!(
            ln_sub_exp(-7.0, -7.0).unwrap().to_bits(),
            f64::NEG_INFINITY.to_bits()
        );
        assert!(approx_eq(
            ln_sub_exp(3.0, f64::NEG_INFINITY).unwrap(),
            3.0,
            1e-15
        ));
        assert!(approx_eq(
            ln_sub_exp(10.0, 2.0).unwrap(),
            (10.0_f64.exp() - 2.0_f64.exp()).ln(),
            1e-13
        ));

        let b = 1.0_f64;
        let delta = 2.0_f64.powi(-30);
        let a = b + delta;
        let analytical = b + (delta * (1.0 + delta * (0.5 + delta / 6.0))).ln();
        assert!(approx_eq(ln_sub_exp(a, b).unwrap(), analytical, 1e-14));
    }

    #[test]
    fn ln_gamma_matches_exact_factorials_and_half_integers() {
        assert!(ln_gamma(0.0).is_nan());
        assert!(ln_gamma(-2.5).is_nan());
        let mut fact = 1.0_f64;
        for n in 1..=20_u32 {
            if n > 1 {
                fact *= u32_to_f64(n - 1);
            }
            let exact = fact.ln();
            let got = ln_gamma(u32_to_f64(n));
            assert!(
                approx_eq(got, exact, 1e-12),
                "n={n}: got={got}, exact={exact}"
            );
        }
        assert!(approx_eq(
            ln_gamma(0.5),
            0.5 * std::f64::consts::PI.ln(),
            1e-13
        ));
        assert!(approx_eq(
            ln_gamma(0.25) + ln_gamma(0.75),
            (std::f64::consts::PI * 2.0_f64.sqrt()).ln(),
            1e-12
        ));
    }

    #[test]
    fn poisson_pmf_normalizes_and_handles_zero_rate() {
        let lambda = 12.5;
        let lse_pois = logsumexp(
            &(0..120)
                .map(|k| ln_poisson_pmf(k, lambda))
                .collect::<Vec<_>>(),
        );
        assert!(approx_eq(lse_pois, 0.0, 1e-12));
        assert!(approx_eq(ln_poisson_pmf(0, 0.0), 0.0, 1e-15));
        assert_eq!(
            ln_poisson_pmf(3, 0.0).to_bits(),
            f64::NEG_INFINITY.to_bits()
        );
        assert!(ln_poisson_pmf(1, -1.0).is_nan());
    }

    #[test]
    fn neg_binomial_pmf_matches_exact_rising_sum_across_counts_and_overdispersions() {
        for &phi in &[0.05_f64, 1e-4, 1e-7] {
            for &k in &[255_u64, 256, 257, 300, 10_000] {
                let mean = u64_to_f64(k) * 0.9;
                let exact_rising: f64 = (0..k).map(|j| (u64_to_f64(j) * phi).ln_1p()).sum();
                let kf = u64_to_f64(k);
                let ln1p_phi_mu = (phi * mean).ln_1p();
                let zero_term = -ln1p_phi_mu / phi;
                let expected =
                    exact_rising + kf * (mean.ln() - ln1p_phi_mu) - ln_gamma(kf + 1.0) + zero_term;
                let got = ln_neg_binomial_pmf(k, mean, phi);
                assert!(
                    approx_eq(got, expected, 1e-9),
                    "k={k}, phi={phi}: got={got}, expected={expected}"
                );
            }
        }
    }

    #[test]
    fn neg_binomial_pmf_normalizes_and_reduces_smoothly_to_poisson() {
        let mean = 25.0;
        let phi = 0.08;
        let lse_nb = logsumexp(
            &(0..300)
                .map(|k| ln_neg_binomial_pmf(k, mean, phi))
                .collect::<Vec<_>>(),
        );
        assert!(approx_eq(lse_nb, 0.0, 1e-10));
        for &tiny_phi in &[1e-9, 1e-12, 0.0] {
            let nb = ln_neg_binomial_pmf(31, mean, tiny_phi);
            let pois = ln_poisson_pmf(31, mean);
            assert!(
                approx_eq(nb, pois, 1e-6),
                "phi={tiny_phi}: nb={nb}, pois={pois}"
            );
        }
        assert!(approx_eq(ln_neg_binomial_pmf(0, 0.0, 0.05), 0.0, 1e-15));
        assert!(approx_eq(
            ln_neg_binomial_pmf(0, 10.0, 0.1),
            -2.0_f64.ln() / 0.1,
            1e-13
        ));
        assert_eq!(
            ln_neg_binomial_pmf(2, 0.0, 0.05).to_bits(),
            f64::NEG_INFINITY.to_bits()
        );
        assert!(ln_neg_binomial_pmf(1, -1.0, 0.1).is_nan());
    }

    #[test]
    fn exact_binomial_tail_ln_matches_logsumexp_and_resists_extreme_underflow() {
        assert_eq!(exact_binomial_tail_ln(5, 4, 0.1), None);
        assert_eq!(exact_binomial_tail_ln(1, 4, -0.1), None);
        assert_eq!(exact_binomial_tail_ln(1, 4, 1.0), None);
        assert_eq!(exact_binomial_tail_ln(1, 4, f64::NAN), None);
        assert_eq!(exact_binomial_tail_ln(0, 100, 0.001), Some(0.0));
        assert_eq!(
            exact_binomial_tail_ln(2, 10, 0.0).map(f64::to_bits),
            Some(f64::NEG_INFINITY.to_bits())
        );

        let n = 120_u64;
        for &p0 in &[1e-3_f64, 0.05, 0.35] {
            for &k in &[1_u64, 4, 15, 60, 120] {
                let tail_terms: Vec<f64> = (k..=n).map(|j| ln_binomial_pmf(j, n, p0)).collect();
                let expected = logsumexp(&tail_terms);
                let got = exact_binomial_tail_ln(k, n, p0).unwrap();
                assert!(
                    approx_eq(got, expected, 1e-11),
                    "k={k}, p0={p0}: got={got}, expected={expected}"
                );
            }
        }

        // Deep tail < 1e-500 (ln_p ~ -1850) must stay finite and accurate without underflow
        let deep = exact_binomial_tail_ln(300, 400, 1e-3).unwrap();
        let deep_pmf = ln_binomial_pmf(300, 400, 1e-3);
        assert!(deep.is_finite() && deep < -1_150.0);
        assert!(approx_eq(deep, deep_pmf, 1e-3));
    }

    #[test]
    fn binomial_pmf_and_10000x_depth_stress_do_not_underflow() {
        let n = 40;
        let p = 0.37;
        let lse_bin = logsumexp(
            &(0..=n)
                .map(|k| ln_binomial_pmf(k, n, p))
                .collect::<Vec<_>>(),
        );
        assert!(approx_eq(lse_bin, 0.0, 1e-12));
        assert_eq!(
            ln_binomial_pmf(41, 40, 0.5).to_bits(),
            f64::NEG_INFINITY.to_bits()
        );
        assert!(approx_eq(ln_binomial_pmf(0, 40, 0.0), 0.0, 1e-15));
        assert!(approx_eq(ln_binomial_pmf(40, 40, 1.0), 0.0, 1e-15));
        assert!(ln_binomial_pmf(1, 2, 1.5).is_nan());

        let pois_10k = ln_poisson_pmf(10_000, 10_000.0);
        let nb_10k = ln_neg_binomial_pmf(10_000, 10_000.0, 0.05);
        let nb_10k_tiny_phi = ln_neg_binomial_pmf(10_000, 10_000.0, 1e-9);
        let bin_10k = ln_binomial_pmf(2_500, 10_000, 0.25);
        assert!(pois_10k.is_finite() && (-20.0..0.0).contains(&pois_10k));
        assert!(nb_10k.is_finite() && (-20.0..0.0).contains(&nb_10k));
        assert!(approx_eq(nb_10k_tiny_phi, pois_10k, 1e-4));
        assert!(bin_10k.is_finite() && (-20.0..0.0).contains(&bin_10k));
    }
}
