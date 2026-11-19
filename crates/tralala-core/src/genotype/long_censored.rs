//! Sizing an expansion no long read spans from its right-censored reads (`"long_censored"`).

use serde::{Deserialize, Serialize};

use super::{CensoredLongObs, MIN_CENSORED_TAIL_BP, hpd_from_candidates};
use crate::catalog::LocusSpec;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::types::CalledAllele;
use crate::num::{f64_to_u32_clamped, ln_poisson_pmf, u32_to_f64, usize_to_f64};

/// The `"long_censored"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct LongCensoredParams {
    /// Share of the censored tails' mean spacing added past the longest tail (`1.0`). With `n`
    /// read ends spread evenly over an allele of `L` bp, the longest falls `(L - 150) / (n + 1)`
    /// short, so `max + (max - 150) / n` is unbiased (ws-12e: the longest tail called C9orf72
    /// sim expansions 12-51 % short). `0` keeps the longest tail, the pre-ws-12e size.
    pub gap_scale: f64,
}

impl LongCensoredParams {
    /// The defaults.
    pub const DEFAULT: Self = Self { gap_scale: 1.0 };

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(self) -> [(&'static str, bool); 1] {
        [("long_censored.gap_scale >= 0", self.gap_scale >= 0.0)]
    }

    /// Units past the longest tail (`max_bp`, one of `n` tails) the allele most likely ends.
    fn gap_units(self, max_bp: u32, n: usize, unit_bp: u32) -> u32 {
        let spread = (f64::from(max_bp) - usize_to_f64(MIN_CENSORED_TAIL_BP)).max(0.0);
        let gap_bp = self.gap_scale * spread / usize_to_f64(n.max(1));
        f64_to_u32_clamped((gap_bp / u32_to_f64(unit_bp.max(1))).round())
    }
}

impl Default for LongCensoredParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// `(units, ln L)` of the expansion sizes from the longest censored read (`max_u` units,
/// `max_bp` bp) up: no spanning read, and `n` censored reads, at the sample's depth.
fn size_grid(
    (max_u, max_bp, n): (u32, u32, usize),
    unit_bp: u32,
    profile: &SampleProfile,
    ploidy: usize,
) -> (Vec<u32>, Vec<f64>) {
    let r_long = profile.mean_read_len.max(1_000.0);
    let hap_rate = (profile.flank_depth / (r_long * usize_to_f64(ploidy.max(1)))).max(1e-4);
    let hi_u = max_u.saturating_mul(4).min(12_000).max(max_u + 100);
    let step = f64_to_u32_clamped(u32_to_f64(hi_u - max_u) / 200.0).max(1);
    let (mut cands, mut lls) = (Vec::new(), Vec::new());
    let mut u = max_u;
    while u <= hi_u {
        let l_bp = f64::from(u.saturating_mul(unit_bp)).max(f64::from(max_bp));
        let exp_span = hap_rate * (r_long - l_bp - 40.0).max(0.0);
        let eff_trunc = l_bp.min(r_long - 20.0).max(150.0);
        let exp_cens = 2.0 * hap_rate * eff_trunc;
        let ll = ln_poisson_pmf(0, exp_span) + ln_poisson_pmf(n as u64, exp_cens)
            - usize_to_f64(n) * eff_trunc.ln();
        cands.push(u);
        lls.push(ll);
        u += step;
    }
    (cands, lls)
}

/// The expanded allele only `censored` (non-empty) reads see: sized past the longest tail by
/// [`LongCensoredParams::gap_scale`], its `CI` the size likelihood's 95 % `HPD` from that tail.
pub(super) fn rescue_censored_allele(
    censored: &[CensoredLongObs],
    locus: &LocusSpec,
    profile: &SampleProfile,
    ploidy: usize,
) -> CalledAllele {
    let max_bp = censored.iter().map(|c| c.tail_bp).max().unwrap_or(300);
    let max_u = censored.iter().map(|c| c.min_units).max().unwrap_or(10);
    let u_bp = locus.primary_motif_len.max(1);
    let gap = profile
        .short_model
        .long_censored
        .gap_units(max_bp, censored.len(), u_bp);
    let best_u = max_u.saturating_add(gap);
    let (cands, lls) = size_grid((max_u, max_bp, censored.len()), u_bp, profile, ploidy);
    let (ci_lo, ci_hi) = hpd_from_candidates(&cands, &lls, best_u);

    let meth_vals: Vec<f64> = censored
        .iter()
        .filter_map(|c| c.cpg_meth.map(|m| f64::from(m.clamp(0.0, 1.0))))
        .collect();
    let cpg_meth = (!meth_vals.is_empty())
        .then(|| meth_vals.iter().sum::<f64>() / usize_to_f64(meth_vals.len()));
    // No read spans a censored allele: a multi-motif split is unknown (empty), never all-first.
    let mc = if locus.motifs_ref_oriented.len() == 1 {
        vec![best_u]
    } else {
        Vec::new()
    };

    CalledAllele {
        repcn: best_u,
        ci_lo: ci_lo.max(max_u).min(best_u),
        ci_hi: ci_hi.max(best_u),
        allele_bp: best_u.saturating_mul(u_bp).max(max_bp),
        motif_counts: mc,
        branch_id: censored[0].branch_id.clone(),
        alt_seq: None,
        class_resolved: false,
        purity: None,
        somatic_sd: None,
        cpg_meth,
        spread: None,
    }
}
