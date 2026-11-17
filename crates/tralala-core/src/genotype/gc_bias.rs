//! Fragment-`GC` bias outside the fitted `GC` range (`WS-3Z`, knobs in `"gc_dropout"`).
//!
//! The flank windows fit the coverage of fragments up to their own `GC`; a `GC`-rich (or
//! `GC`-poor) repeat makes the fragments over it more extreme than any window, where the bias
//! is not identified and differs by library (real `HG002` 0.85 -> 0.85, 1.0 -> 0.64; `ReSeq2`
//! 0.85 -> 1.43). There a fragment's rate carries a latent log factor (`bias_sigma_per_decile`
//! sets the priors), per class of fragment that holds more repeat than a read:
//! - spanning pairs: a curve `log b(g)` over the fragment `GC` `g` of each pair at its implied
//!   insert, `0` at the fitted edge, linear between knots one decile apart towards the motif's
//!   `GC`, a Gaussian random walk over the knots (fragment length shapes it: a short template
//!   over a long repeat is more extreme);
//! - anchored and pure in-repeat fragments: one factor each, `N(0, knots · sd^2)` (the curve's
//!   sd at the motif), so their counts no longer size an allele (deepirr: only `GC >= 0.95`
//!   drops, real `HG002` 0.9 -> 0.71 but 1.0 -> 0.64).
//!
//! Enclosing and partial reads hold at most a read of repeat and stay fitted. A genotype tuple
//! is scored by its Laplace marginal over the factors ([`gc_bias_laplace`]), so an allele is
//! confident only if the evidence agrees across the bias range.

use std::collections::BTreeMap;

use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::gc_dropout::GcDropoutParams;
use crate::num::{f64_to_u32_clamped, i64_to_f64, u32_to_f64, usize_to_f64};

#[path = "gc_bias_laplace.rs"]
pub(crate) mod gc_bias_laplace;

/// Most knots of the curve (`GC` deciles past the edge).
pub(crate) const MAX_KNOTS: usize = 10;

/// Most curve knots (the last two dimensions are the in-repeat factors).
const MAX_CURVE_KNOTS: usize = MAX_KNOTS - 2;

/// `log b = w0 · x[i0] + w1 · x[i1]` over the knot values `x` (zero weights: fitted).
pub(crate) type Basis = [(usize, f64); 2];

/// A fitted fragment (`log b = 0`).
pub(crate) const FITTED: Basis = [(0, 0.0), (0, 0.0)];

/// The fitted edge towards the motif's `GC` and the knots past it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct GcFit {
    /// Fitted edge on the motif's side (the highest fitted `GC` for a `GC`-rich motif).
    pub(crate) edge: f64,
    /// `+1` for a motif above the fitted range, `-1` below.
    pub(crate) dir: f64,
    /// Knots past the edge (`0`: the motif's `GC` is fitted, no bias).
    pub(crate) knots: usize,
    /// `GC` of the motif (pure in-repeat fragments).
    pub(crate) motif_gc: f64,
    /// `GC` of the `bias_flank_bp` flank bases on each side of the repeat.
    pub(crate) flank_gc: f64,
}

impl GcFit {
    /// The fit from the window deciles seen (`(lo, hi)` bins of 0.1, each half a decile wide),
    /// capped by `bias_fitted_gc_min` / `bias_fitted_gc_max`.
    pub(crate) fn new(
        seen: (usize, usize),
        (motif_gc, flank_gc): (f64, f64),
        p: &GcDropoutParams,
    ) -> Self {
        let edge_of = |b: usize, d: f64| usize_to_f64(b).mul_add(0.1, d);
        let hi = edge_of(seen.1, 0.05).min(p.bias_fitted_gc_max);
        let lo = edge_of(seen.0, -0.05).max(p.bias_fitted_gc_min);
        let (edge, dir) = if motif_gc > hi { (hi, 1.0) } else { (lo, -1.0) };
        let past = ((motif_gc - edge) * dir).max(0.0);
        let knots = f64_to_u32_clamped(past.mul_add(10.0, -1e-9).ceil()) as usize;
        Self {
            edge,
            dir,
            knots: knots.min(MAX_CURVE_KNOTS),
            motif_gc,
            flank_gc,
        }
    }

    /// The curve's basis at fragment `GC` `gc`.
    pub(crate) fn basis(&self, gc: f64) -> Basis {
        let k = self.knots;
        let u = ((gc - self.edge) * self.dir * 10.0).min(usize_to_f64(k));
        if k == 0 || u <= 0.0 {
            return FITTED;
        }
        let j = f64_to_u32_clamped(u.floor()) as usize;
        let t = u - usize_to_f64(j);
        match j {
            0 => [(0, t), (0, 0.0)],
            j if j >= k => [(k - 1, 1.0), (0, 0.0)],
            j => [(j - 1, 1.0 - t), (j, t)],
        }
    }

    /// `GC` of a fragment of `frag_bp` holding `repeat_bp` of repeat, the rest flank.
    pub(crate) fn frag_gc(&self, repeat_bp: f64, frag_bp: f64) -> f64 {
        let f = frag_bp.max(1.0);
        let r = repeat_bp.clamp(0.0, f);
        r.mul_add(self.motif_gc, (f - r) * self.flank_gc) / f
    }

    /// The basis of a fragment of `frag_bp` holding `repeat_bp` of repeat.
    pub(crate) fn frag_basis(&self, repeat_bp: f64, frag_bp: f64) -> Basis {
        self.basis(self.frag_gc(repeat_bp, frag_bp))
    }
}

/// Whether `basis` is fitted (`log b = 0` everywhere).
pub(crate) fn is_fitted(basis: &Basis) -> bool {
    basis.iter().all(|t| t.1 <= 0.0)
}

/// `log b` of `basis` at knot values `x`.
pub(crate) fn log_bias(basis: &Basis, x: &[f64]) -> f64 {
    (basis.iter())
        .filter(|t| t.1 > 0.0)
        .map(|&(i, w)| w * x[i])
        .sum()
}

/// Per grid point: the basis of each local fragment's rate, of its pure and anchored
/// in-repeat rates, and its integrated rate as `(basis, rate)` terms.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct PointBias {
    pub(crate) frag: Vec<Basis>,
    pub(crate) pure: Basis,
    pub(crate) airr: Basis,
    pub(crate) lambda: Vec<(Basis, f64)>,
}

/// `(big_lambda, irr_lambda)` of a point and the reference length of its locus.
pub(crate) type PointLambdas = (f64, f64, i64);

/// The bias of an allele of `len_bp`, `None` when every fragment of it is fitted (or the
/// model is off, or reads are single-end: no fragment length to place the repeat in).
pub(crate) fn point_bias(
    len_bp: u32,
    frags: &ClassifiedFragments,
    profile: &SampleProfile,
    (big_lambda, irr_lambda, ref_bp): PointLambdas,
) -> Option<PointBias> {
    let p = &profile.short_model.gc_dropout;
    let on = profile.is_paired_end && p.bias_sigma_per_decile > 0.0;
    let fit = profile.gc_fit.filter(|f| on && f.knots > 0)?;
    let (len, x_bar) = (u32_to_f64(len_bp), profile.insert_mean.max(1.0));
    // Enclosing and partial reads carry at most a read of repeat: fitted `GC`. (Their rates past
    // the read length are floors, which a free bias would turn into support.)
    let mut frag = vec![FITTED; frags.enclosing.len()];
    frag.extend(
        frags
            .spanning_pairs
            .iter()
            .map(|f| fit.frag_basis(len, i64_to_f64(f.obs_ref_span + i64::from(len_bp) - ref_bp))),
    );
    frag.extend(frags.flanking_partials.iter().map(|_| FITTED));
    // In-repeat fragments get their own factors (`gc_bias_laplace`): an allele's size follows
    // from their placements, not from how many a `GC` near the motif's lets through.
    let in_repeat = |i: usize| -> Basis { [(fit.knots + i, 1.0), (0, 0.0)] };
    let airr = if is_fitted(&fit.frag_basis(len.min(x_bar), x_bar)) {
        FITTED
    } else {
        in_repeat(0)
    };
    frag.extend(frags.anchored_irrs.iter().map(|_| airr));
    let pure = if is_fitted(&fit.basis(fit.motif_gc)) {
        FITTED
    } else {
        in_repeat(1)
    };
    if is_fitted(&pure) && is_fitted(&airr) && frag.iter().all(is_fitted) {
        return None;
    }
    let lambda = lambda_terms(len_bp, (&fit, profile), (big_lambda, irr_lambda), airr);
    Some(PointBias {
        frag,
        pure,
        airr,
        lambda,
    })
}

/// The integrated rate as `(basis, rate)` terms: spanning templates by insert (`GC` in steps
/// of 0.005), the other local classes (fitted), anchored `IRR`s.
fn lambda_terms(
    len_bp: u32,
    (fit, profile): (&GcFit, &SampleProfile),
    (big_lambda, irr_lambda): (f64, f64),
    airr: Basis,
) -> Vec<(Basis, f64)> {
    let len = u32_to_f64(len_bp);
    let min_span = len_bp as usize + 2 * profile.short_model.min_anchor_bp;
    let span = profile.rho * profile.expected_spanning_positions(min_span);
    let other = (big_lambda - span - irr_lambda).max(0.0);
    let mut by_gc: BTreeMap<u32, f64> = BTreeMap::new();
    profile.for_each_spanning_position(min_span, |x, w| {
        let gc = fit.frag_gc(len, usize_to_f64(x));
        *by_gc
            .entry(f64_to_u32_clamped((gc * 200.0).round()))
            .or_insert(0.0) += w;
    });
    let mut terms: Vec<(Basis, f64)> = (by_gc.into_iter())
        .map(|(g, w)| (fit.basis(u32_to_f64(g) / 200.0), profile.rho * w))
        .collect();
    terms.extend([(FITTED, other), (airr, irr_lambda)]);
    terms
}

#[cfg(test)]
mod tests {
    use super::{FITTED, GcFit, log_bias};
    use crate::genotype::gc_dropout::GcDropoutParams;

    #[test]
    fn the_curve_is_zero_inside_and_piecewise_linear_past_the_fit() {
        let p = GcDropoutParams::default();
        // C9: flank deciles 3..8 seen, fit capped at 0.8; GGGGCC 1.0, flank 0.6.
        let fit = GcFit::new((3, 8), (1.0, 0.6), &p);
        assert!((fit.edge - p.bias_fitted_gc_max).abs() < 1e-12 && fit.knots == 2);
        assert_eq!(fit.basis(0.7), FITTED);
        let x = [0.5, -1.0];
        assert!((log_bias(&fit.basis(0.85), &x) - 0.25).abs() < 1e-9);
        assert!((log_bias(&fit.basis(0.95), &x) - -0.25).abs() < 1e-9);
        assert!((log_bias(&fit.basis(1.0), &x) - -1.0).abs() < 1e-9);
        // 13 GGGGCC units in a 450 bp fragment stay fitted; 50 units (300 bp) do not.
        assert_eq!(fit.frag_basis(78.0, 450.0), FITTED);
        assert_ne!(fit.frag_basis(300.0, 450.0), FITTED);
        // A GC-poor motif extrapolates downwards; one inside the fit has no knots.
        let at = GcFit::new((3, 8), (0.0, 0.4), &p);
        assert!(at.dir < 0.0 && at.knots == 3 && at.basis(0.1) != FITTED);
        assert_eq!(GcFit::new((3, 8), (0.67, 0.6), &p).knots, 0);
    }
}
