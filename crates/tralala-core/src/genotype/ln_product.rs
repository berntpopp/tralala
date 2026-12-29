//! Log-likelihood of many independent factors with few `ln` calls.

use crate::num::ln_neg_binomial_pmf;

/// Smallest factor a likelihood takes: an impossible fragment or pair costs `ln(1e-300)`, not `-inf`.
const MIN_FACTOR: f64 = 1e-300;

/// `sum(ln(max(x, 1e-300)))` over the pushed factors `x`: they multiply up and `ln` is taken
/// only when the product nears the ends of `f64`'s range, so most cost one multiply, not one
/// `ln`. Every factor keeps its own floor.
pub(super) struct LnProduct {
    sum: f64,
    prod: f64,
}

impl LnProduct {
    /// Product and factors stay in `LO..=HI`, so one more multiply neither under- nor overflows.
    const LO: f64 = 1e-150;
    const HI: f64 = 1e150;

    /// Starts at the log-likelihood `ln`.
    pub(super) const fn from_ln(ln: f64) -> Self {
        Self { sum: ln, prod: 1.0 }
    }

    #[inline]
    pub(super) fn push(&mut self, x: f64) {
        if (Self::LO..=Self::HI).contains(&x) {
            self.prod *= x;
            if !(Self::LO..=Self::HI).contains(&self.prod) {
                self.sum += self.prod.ln();
                self.prod = 1.0;
            }
        } else {
            self.sum += x.max(MIN_FACTOR).ln();
        }
    }

    pub(super) fn ln(self) -> f64 {
        self.sum + self.prod.ln()
    }
}

/// Log-probability of `k` in-repeat pairs where the genotype and the background predict `mu`.
pub(super) fn ln_irr_count(k: u64, mu: f64, phi: f64) -> f64 {
    ln_neg_binomial_pmf(k, mu.max(MIN_FACTOR), phi)
}

#[cfg(test)]
mod tests {
    use super::{LnProduct, ln_irr_count};

    /// Without a background (`irr_background_mean` 0) a pair no allele explains scored `-inf`
    /// under every genotype, and the posterior was `NaN`.
    #[test]
    fn an_unexplained_pair_without_background_stays_finite() {
        let unexplained = ln_irr_count(1, 0.0, 0.04);
        assert!(
            unexplained.is_finite() && unexplained < -600.0,
            "{unexplained}"
        );
        assert!(ln_irr_count(1, 0.05, 0.04) > -5.0);
    }

    fn both(xs: &[f64]) -> (f64, f64) {
        let mut acc = LnProduct::from_ln(-2.5);
        for &x in xs {
            acc.push(x);
        }
        let plain: f64 = xs.iter().map(|x| x.max(1e-300).ln()).sum();
        (acc.ln(), -2.5 + plain)
    }

    /// Runs of tiny, huge, zero, subnormal and out-of-range factors, in orders that would under-
    /// or overflow a plain product: each keeps its own `1e-300` floor.
    #[test]
    fn equals_the_sum_of_floored_lns() {
        let sets: [Vec<f64>; 8] = [
            Vec::new(),
            vec![0.0; 40],
            vec![1e-12; 5_000],
            vec![3.0e7; 5_000],
            vec![1e-300, 1e300, 0.0, 1e-310, 0.5, 1e200, 1e-200],
            vec![1e-150, 1e-150, 1e150, 1e150, 1e150],
            vec![1e-3, f64::NAN, 2.0],
            (1..3_000_u32).map(|i| 1.7 / f64::from(i)).collect(),
        ];
        for xs in sets {
            let (got, want) = both(&xs);
            assert!(got.is_finite(), "{got} for {:?}", xs.first());
            assert!(
                (got - want).abs() <= 1e-12 * want.abs().max(1.0),
                "{got} vs {want} for {:?}",
                xs.first()
            );
        }
        let (got, _) = both(&[f64::INFINITY]);
        assert!(got.is_infinite() && got > 0.0);
    }
}
