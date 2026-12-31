//! Deterministic multi-start `EM` long-read phaser on lengths, haplotags, methylation and
//! flanking heterozygous `SNV`s (`Opus I4`).

use std::collections::BTreeMap;

use crate::automaton::{DecompositionResult, UnitSpanRecord};
use crate::catalog::{ChromClass, Karyotype, LocusSpec};
use crate::genotype::long::gq::hom_dropout_gq;
use crate::genotype::long_slip_kernel;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{AssayMode, TechMode};
use crate::num::{f64_to_u32_clamped, ln_add_exp, u32_to_f64, usize_to_f64};

#[path = "long_phase_snv.rs"]
mod snv;
pub(crate) use snv::populate_flank_snv_calls;

const MAX_SNV_EM_STARTS: usize = 5;
const EM_ITERATIONS: usize = 24;

/// Extracted spanning long-read repeat slice and phasing features.
#[derive(Debug, Clone)]
pub(crate) struct SpanningLongObs {
    pub(crate) read_idx: usize,
    pub(crate) repeat_seq: Vec<u8>,
    pub(crate) repeat_qual: Vec<u8>,
    pub(crate) decomp: DecompositionResult,
    pub(crate) unit_spans: Vec<UnitSpanRecord>,
    pub(crate) hp: Option<u8>,
    pub(crate) cpg_meth: Option<f32>,
    pub(crate) snv_calls: Vec<Option<u8>>,
    /// The tract length its flank words show ([`crate::genotype::flank_span`]).
    pub(crate) flank_span_bp: Option<u32>,
    /// Its read evidence when enabled ([`crate::genotype::read_evidence`]).
    pub(crate) ev: Option<crate::genotype::read_evidence::ReadEvidence>,
}

/// Output of `K=1` vs `K=2` diploid `EM` phasing on spanning long reads.
#[derive(Debug, Clone)]
pub(crate) struct PhaseAssignment {
    pub(crate) is_heterozygous: bool,
    /// Probability `r_i in [0.0, 1.0]` that spanning read `i` belongs to Haplotype 0.
    pub(crate) resp_h0: Vec<f64>,
    pub(crate) gq: u32,
}

pub(crate) fn tech_unit_sd(units: f64, tech: TechMode) -> f64 {
    let (s0, kappa): (f64, f64) = match tech {
        // HiFi base 0.30 (was 0.45): real HG002 Revio spanning reads hit the exact unit count
        // ~87-90 % (sim realism 2b9ff71), sd ~0.3; 0.45 merged exact 1-unit hets (arm L7).
        TechMode::HiFi | TechMode::ShortRead | TechMode::Auto => (0.30, 0.015),
        TechMode::Ont => (0.60, 0.024),
        TechMode::Clr => (0.95, 0.055),
    };
    s0.hypot(kappa * units.max(1.0))
}

/// Symmetric robust unit-count log-density: Gaussian core, linear tails (arm L1a).
fn unit_ln_pdf(obs_u: f64, mu_u: f64, sd: f64) -> f64 {
    let z = ((obs_u - mu_u) / sd).abs().min(1e4);
    let penalty = if z <= 6.0 {
        0.5 * z * z
    } else {
        18.0 + 6.0 * (z - 6.0)
    };
    -sd.ln() - penalty
}

#[derive(Clone)]
struct ClusterParams {
    weight: f64,
    mu_units: f64,
    modal_branch: usize,
    hp1_prob: f64,
    snv_min_probs: Vec<f64>,
    meth_mean: f64,
    /// Unit sd fitted from the reads (het-vs-hom rescoring); `None` is the tech prior.
    unit_sd: Option<f64>,
}

/// The spanning reads and their indices by ascending unit count (ties in read order): sorted
/// once per locus, not once per cluster and `EM` iteration.
#[derive(Clone, Copy)]
struct SortedObs<'a> {
    obs: &'a [SpanningLongObs],
    by_units: &'a [usize],
}

fn order_by_units(obs: &[SpanningLongObs]) -> Vec<usize> {
    let mut by_units: Vec<usize> = (0..obs.len()).collect();
    by_units.sort_by_key(|&i| obs[i].decomp.repcn);
    by_units
}

/// A cluster's centre: the `0.58` weighted quantile of its unit counts, a little above their median.
fn cluster_center(so: SortedObs<'_>, weights: &[f64], w_sum: f64) -> f64 {
    let sorted = (so.by_units.iter()).map(|&i| (u32_to_f64(so.obs[i].decomp.repcn), weights[i]));
    somatic::sorted_weighted_quantile(sorted, w_sum, 0.58)
}

const fn min_cluster_weight(assay: AssayMode) -> f64 {
    if matches!(assay, AssayMode::Amplicon) {
        0.03
    } else {
        0.08
    }
}

fn fit_cluster(
    so: SortedObs<'_>,
    weights: &[f64],
    num_snvs: usize,
    use_meth: bool,
    assay: AssayMode,
) -> ClusterParams {
    let obs = so.obs;
    let w_sum: f64 = weights.iter().sum::<f64>().max(1e-6);
    let mu_units = cluster_center(so, weights, w_sum);

    let mut branch_w: BTreeMap<usize, f64> = BTreeMap::new();
    let mut hp_1 = 0.5_f64;
    let mut hp_tot = 1.0_f64;
    let mut meth_num = 0.5_f64;
    let mut meth_den = 1.0_f64;
    let mut snv_num = vec![0.5_f64; num_snvs];
    let mut snv_den = vec![1.0_f64; num_snvs];

    for (o, &w) in obs.iter().zip(weights) {
        *branch_w.entry(o.decomp.branch_idx).or_insert(0.0) += w;
        if let Some(hp) = o.hp
            && (hp == 1 || hp == 2)
        {
            hp_tot += w;
            if hp == 1 {
                hp_1 += w;
            }
        }
        if use_meth && let Some(m) = o.cpg_meth {
            meth_num += w * f64::from(m.clamp(0.0, 1.0));
            meth_den += w;
        }
        for (s_i, &call) in o.snv_calls.iter().enumerate() {
            if let Some(allele) = call {
                snv_den[s_i] += w;
                if allele == 1 {
                    snv_num[s_i] += w;
                }
            }
        }
    }
    let modal_branch = branch_w
        .into_iter()
        .max_by(|a, b| a.1.total_cmp(&b.1))
        .map_or(0, |(b, _)| b);
    let snv_min_probs = snv_num
        .into_iter()
        .zip(snv_den)
        .map(|(n, d)| (n / d).clamp(0.02, 0.98))
        .collect();

    let min_w = min_cluster_weight(assay);
    ClusterParams {
        weight: (w_sum / usize_to_f64(obs.len())).clamp(min_w, 1.0 - min_w),
        mu_units,
        modal_branch,
        hp1_prob: (hp_1 / hp_tot).clamp(0.02, 0.98),
        snv_min_probs,
        meth_mean: (meth_num / meth_den).clamp(0.02, 0.98),
        unit_sd: None,
    }
}

fn obs_cluster_ln_prob(
    o: &SpanningLongObs,
    cl: &ClusterParams,
    tech: TechMode,
    use_meth: bool,
) -> f64 {
    let sd = cl
        .unit_sd
        .unwrap_or_else(|| tech_unit_sd(cl.mu_units, tech));
    let mut ll = unit_ln_pdf(u32_to_f64(o.decomp.repcn), cl.mu_units, sd);
    if o.decomp.branch_idx != cl.modal_branch {
        ll -= 4.0;
    }
    add_phase_ln_prob(ll, o, cl, use_meth)
}

/// `ll` plus the haplotag, flank-`SNV` and methylation part of [`obs_cluster_ln_prob`] (blind to
/// length), added in that order.
fn add_phase_ln_prob(mut ll: f64, o: &SpanningLongObs, cl: &ClusterParams, use_meth: bool) -> f64 {
    if let Some(hp) = o.hp {
        if hp == 1 {
            ll += cl.hp1_prob.ln();
        } else if hp == 2 {
            ll += (1.0 - cl.hp1_prob).ln();
        }
    }
    for (s_i, &call) in o.snv_calls.iter().enumerate() {
        if let Some(allele) = call {
            let p1 = cl.snv_min_probs[s_i];
            ll += if allele == 1 {
                p1.ln()
            } else {
                (1.0 - p1).ln()
            };
        }
    }
    if use_meth && let Some(m) = o.cpg_meth {
        let diff = (f64::from(m) - cl.meth_mean) / 0.22;
        ll -= 0.5 * diff * diff;
    }
    ll
}

/// One `EM` run from the responsibilities `resp`. It stops early only at an exact fixed point,
/// where every further iteration would repeat the last.
fn run_single_em_start(
    so: SortedObs<'_>,
    mut resp: Vec<f64>,
    mode: (TechMode, AssayMode),
    (use_meth, spread): (bool, somatic::Spread),
) -> TwoClusters {
    let (tech, assay) = mode;
    let obs = so.obs;
    let n = obs.len();
    let num_snvs = obs.first().map_or(0, |o| o.snv_calls.len());
    let mut r_comp = vec![0.0_f64; n];
    // `spread`: the tech prior, or the somatic refit's own or pooled robust spreads.
    let fit = |r0: &[f64], r1: &[f64]| {
        let cls = (
            fit_cluster(so, r0, num_snvs, use_meth, assay),
            fit_cluster(so, r1, num_snvs, use_meth, assay),
        );
        somatic::with_spread(obs, (r0, r1), cls, (tech, spread))
    };
    for (rc, &r) in r_comp.iter_mut().zip(&resp) {
        *rc = 1.0 - r;
    }
    let (mut c0, mut c1) = fit(&resp, &r_comp);
    let mut total_ll = f64::NEG_INFINITY;
    let weight_prior = mixture_weight_prior(assay);

    for _ in 0..EM_ITERATIONS {
        total_ll = 0.0;
        let ln_w0 = c0.weight.ln();
        let ln_w1 = (1.0 - c0.weight).ln();
        let mut moved = false;
        for (i, o) in obs.iter().enumerate() {
            let l0 = ln_w0 + obs_cluster_ln_prob(o, &c0, tech, use_meth);
            let l1 = ln_w1 + obs_cluster_ln_prob(o, &c1, tech, use_meth);
            let denom = ln_add_exp(l0, l1);
            total_ll += denom;
            let r = (l0 - denom).exp().clamp(1e-4, 1.0 - 1e-4);
            moved |= r.to_bits() != resp[i].to_bits();
            resp[i] = r;
            r_comp[i] = 1.0 - r;
        }
        total_ll += weight_prior * (4.0 * c0.weight * (1.0 - c0.weight)).max(1e-4).ln();
        if !moved {
            break;
        }
        (c0, c1) = fit(&resp, &r_comp);
    }
    (total_ll, resp, c0, c1)
}

const fn mixture_weight_prior(assay: AssayMode) -> f64 {
    if matches!(assay, AssayMode::Amplicon) {
        0.5
    } else {
        2.0
    }
}

/// `K=2` log-likelihood of the reads under fixed clusters, with the `EM` weight prior.
fn mixture_ln_likelihood(
    obs: &[SpanningLongObs],
    (c0, c1): (&ClusterParams, &ClusterParams),
    mode: (TechMode, AssayMode),
    use_meth: bool,
) -> f64 {
    let (tech, assay) = mode;
    let (ln_w0, ln_w1) = (c0.weight.ln(), (1.0 - c0.weight).ln());
    let ll: f64 = obs
        .iter()
        .map(|o| {
            ln_add_exp(
                ln_w0 + obs_cluster_ln_prob(o, c0, tech, use_meth),
                ln_w1 + obs_cluster_ln_prob(o, c1, tech, use_meth),
            )
        })
        .sum();
    ll + mixture_weight_prior(assay) * (4.0 * c0.weight * (1.0 - c0.weight)).max(1e-4).ln()
}

/// Pooled responsibility-weighted RMS of the reads' unit counts around their cluster centres.
fn pooled_unit_rms(obs: &[SpanningLongObs], fits: &[(&ClusterParams, &[f64])]) -> f64 {
    let (mut ss, mut w_sum) = (0.0_f64, 0.0_f64);
    for &(cl, weights) in fits {
        for (o, &w) in obs.iter().zip(weights) {
            ss += w * (u32_to_f64(o.decomp.repcn) - cl.mu_units).powi(2);
            w_sum += w;
        }
    }
    (ss / w_sum.max(1e-6)).sqrt()
}

/// The reads' own unit spread, floored at `min_sd` and capped at the cluster's tech sd.
fn with_fitted_sd(cl: &ClusterParams, rms: f64, tech: TechMode, min_sd: f64) -> ClusterParams {
    let tech_sd = tech_unit_sd(cl.mu_units, tech);
    ClusterParams {
        unit_sd: Some(rms.clamp(min_sd.min(tech_sd), tech_sd)),
        ..cl.clone()
    }
}

/// Rescores `K=1` and `K=2` with the unit sd fitted from the reads when the `K=2` clusters are
/// tighter than the tech prior: two clean modes one unit apart are a het the prior sd (ONT 0.6)
/// lets one centre absorb. `None` keeps the tech-sd likelihoods.
fn tight_cluster_rescore(
    obs: &[SpanningLongObs],
    (c_k1, c0, c1, resp): (&ClusterParams, &ClusterParams, &ClusterParams, &[f64]),
    mode: (TechMode, AssayMode),
    (use_meth, min_sd): (bool, f64),
) -> Option<(f64, f64)> {
    let tech = mode.0;
    // Hard calls, as `supported_split` makes them: soft tech-sd responsibilities smear each read
    // over both centres and inflate the spread.
    let hard: Vec<f64> = resp
        .iter()
        .map(|&r| f64::from(u8::from(r >= 0.5)))
        .collect();
    let r_comp: Vec<f64> = hard.iter().map(|r| 1.0 - r).collect();
    let rms2 = pooled_unit_rms(obs, &[(c0, &hard), (c1, &r_comp)]);
    let tech_floor = tech_unit_sd(c0.mu_units, tech).min(tech_unit_sd(c1.mu_units, tech));
    if rms2 >= tech_floor {
        return None;
    }
    let ones = vec![1.0_f64; obs.len()];
    let rms1 = pooled_unit_rms(obs, &[(c_k1, &ones)]);
    let k1 = with_fitted_sd(c_k1, rms1, tech, min_sd);
    let f0 = with_fitted_sd(c0, rms2, tech, min_sd);
    let f1 = with_fitted_sd(c1, rms2, tech, min_sd);
    let ll1 = obs
        .iter()
        .map(|o| obs_cluster_ln_prob(o, &k1, tech, use_meth))
        .sum();
    Some((ll1, mixture_ln_likelihood(obs, (&f0, &f1), mode, use_meth)))
}

fn build_deterministic_em_starts(obs: &[SpanningLongObs]) -> Vec<Vec<f64>> {
    let mut starts: Vec<Vec<f64>> = Vec::new();

    if obs.iter().any(|o| matches!(o.hp, Some(1 | 2))) {
        starts.push(
            obs.iter()
                .map(|o| match o.hp {
                    Some(1) => 0.95,
                    Some(2) => 0.05,
                    _ => 0.50,
                })
                .collect(),
        );
    }

    let num_snvs = obs.first().map_or(0, |o| o.snv_calls.len());
    for s_i in 0..num_snvs.min(MAX_SNV_EM_STARTS) {
        starts.push(
            obs.iter()
                .map(|o| match o.snv_calls.get(s_i).copied().flatten() {
                    Some(0) => 0.95,
                    Some(1) => 0.05,
                    _ => 0.50,
                })
                .collect(),
        );
    }

    append_length_quantile_starts(obs, &mut starts);
    starts
}

fn append_length_quantile_starts(obs: &[SpanningLongObs], starts: &mut Vec<Vec<f64>>) {
    let n = obs.len();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&i| {
        (
            obs[i].decomp.branch_idx,
            obs[i].decomp.repcn,
            obs[i].decomp.allele_bp,
        )
    });
    let half = n >> 1;
    let mut best_gap_pos = half;
    let mut best_gap = 0_u32;
    for k in 1..n {
        let gap = obs[order[k]]
            .decomp
            .allele_bp
            .saturating_sub(obs[order[k - 1]].decomp.allele_bp);
        if gap > best_gap {
            best_gap = gap;
            best_gap_pos = k;
        }
    }
    let mut splits = vec![best_gap_pos.clamp(1, n - 1), half.max(1)];
    if n >= 8 {
        for q in [n >> 2, n - (n >> 2), n - (n >> 3)] {
            let s = q.clamp(1, n - 1);
            if !splits.contains(&s) {
                splits.push(s);
            }
        }
    }
    // Plus a hard copy (the E-step clamp) of the gap split: from 0.05 a minority under ~4 % of the
    // reads (PCR length bias) never owns its weighted median and collapses into the major allele.
    let hard_gap = (splits[0], 1e-4);
    for (split, lo) in splits.into_iter().map(|s| (s, 0.05)).chain([hard_gap]) {
        let mut r = vec![lo; n];
        for &idx in &order[..split] {
            r[idx] = 1.0 - lo;
        }
        starts.push(r);
    }
}

/// Haplotag, methylation or flank-`SNV` evidence that the two clusters are different haplotypes.
fn clusters_differ_in_phase(c0: &ClusterParams, c1: &ClusterParams, use_meth: bool) -> bool {
    (c0.hp1_prob - c1.hp1_prob).abs() >= 0.55
        || (use_meth && (c0.meth_mean - c1.meth_mean).abs() >= 0.45)
        || c0
            .snv_min_probs
            .iter()
            .zip(&c1.snv_min_probs)
            .any(|(&p0, &p1)| (p0 - p1).abs() >= 0.55)
}

/// `K=2` over `K=1` log-likelihood gain a het needs: `BIC` for the extra cluster and `SNV`
/// parameters, plus 5.5 without phase evidence.
fn bic_threshold(n: usize, num_snvs: usize, has_phase_evidence: bool) -> f64 {
    let extra_df = 2.0 + usize_to_f64(num_snvs) * 0.6;
    0.5 * extra_df * usize_to_f64(n).ln() + if has_phase_evidence { 0.0 } else { 5.5 }
}

/// `GQ` of a het-vs-hom decision `margin` nats from its threshold: 20 plus 4 per nat, the
/// margin capped at 22, and at most the phred chance that the other genotype is right. The
/// thresholds are the prior odds of a hom, so `margin` is the log posterior odds, scaled by
/// `phred_scale` ([`LongGqParams::margin_phred_scale`]; `0`: no such cap): 3 at 0, 9 at 2, 15 at
/// 3.5 nats.
///
/// [`LongGqParams::margin_phred_scale`]: crate::genotype::long::gq::LongGqParams
pub(crate) fn margin_gq(margin: f64, phred_scale: f64) -> u32 {
    let nats = margin.abs().min(22.0);
    let gq = (20 + f64_to_u32_clamped(nats * 4.0)).min(99);
    if phred_scale <= 0.0 {
        return gq;
    }
    let phred = 10.0 * (nats * phred_scale).exp().ln_1p() / std::f64::consts::LN_10;
    gq.min(f64_to_u32_clamped(phred.round()))
}

/// A close split (`!has_phase_evidence`, or phased `|mu0 - mu1| <= 2` that is neither an
/// equal-length sequence het nor a `#95` shared-mode hom) judged by the real-read slip kernel
/// (#106); `None` leaves it to the `BIC` rule.
fn length_only_phase(
    obs: &[SpanningLongObs],
    locus: &LocusSpec,
    k2: &TwoClusters,
    (mode, use_meth, has_phase_evidence): ((TechMode, AssayMode), bool, bool),
    p: &ShortModelParams,
) -> Option<PhaseAssignment> {
    let (c0, c1) = (&k2.2, &k2.3);
    let close_phased = has_phase_evidence
        && (c0.mu_units - c1.mu_units).abs() <= 2.0
        && !equal_units(c0, c1)
        && !modes::shared_majority_mode(obs, (c0, c1), (use_meth, p.long_het_shared_mode_share));
    if (has_phase_evidence && !close_phased) || c0.modal_branch != c1.modal_branch {
        return None;
    }
    let mus = (c0.mu_units, c1.mu_units);
    let mut phase = long_slip_kernel::kernel_phase(obs, locus, (mode, mus, has_phase_evidence), p)?;
    if has_phase_evidence && phase.is_heterozygous {
        phase.resp_h0.clone_from(&k2.1);
    }
    Some(phase)
}

/// `(log-likelihood, responsibilities, cluster 0, cluster 1)` of an `EM` run.
type TwoClusters = (f64, Vec<f64>, ClusterParams, ClusterParams);

/// The one-cluster fit with its log-likelihood, and the best two-cluster `EM` run over the
/// deterministic starts.
fn fit_one_and_two(
    (so, ones): (SortedObs<'_>, &[f64]),
    num_snvs: usize,
    mode: (TechMode, AssayMode),
    use_meth: bool,
) -> (ClusterParams, f64, Option<TwoClusters>) {
    let ((tech, assay), obs) = (mode, so.obs);
    let mut c_k1 = fit_cluster(so, ones, num_snvs, use_meth, assay);
    c_k1.weight = 1.0;
    let ll_k1: f64 = obs
        .iter()
        .map(|o| obs_cluster_ln_prob(o, &c_k1, tech, use_meth))
        .sum();
    let best_k2 = build_deterministic_em_starts(obs)
        .into_iter()
        .map(|init| run_single_em_start(so, init, mode, (use_meth, somatic::Spread::Tech)))
        .reduce(|best, cand| if cand.0 > best.0 { cand } else { best });
    (c_k1, ll_k1, best_k2)
}

/// Log-likelihood ratio of observed soft minor cluster share `w < 0.30` against the `0.30` het
/// boundary: cleanly distinguishes high-depth ~3% stutter from a borderline ~25% 1-unit het
/// without a hard `0.5` responsibility cliff on overlapping ONT/CLR clusters.
fn stutter_veto_margin(resp: &[f64]) -> f64 {
    let n = resp.len();
    let w_sum: f64 = resp.iter().sum();
    let w = (w_sum / usize_to_f64(n.max(1))).clamp(0.0, 1.0);
    let w = w.min(1.0 - w);
    if w >= 0.30 {
        return 0.0;
    }
    let t0 = if w > 0.0 { w * (w / 0.30).ln() } else { 0.0 };
    let t1 = (1.0 - w) * ((1.0 - w) / 0.70).ln();
    usize_to_f64(n) * (t0 + t1).max(0.0)
}

/// Decides `is_heterozygous` and `GQ` for the two-cluster `EM` fit against `K=1`.
fn decide_two_cluster_phase(
    so: SortedObs<'_>,
    (c_k1, ll_k1, (ll_k2, resp, c0, c1)): (&ClusterParams, f64, TwoClusters),
    (mode, use_meth, has_phase_evidence): ((TechMode, AssayMode), bool, bool),
    p: &ShortModelParams,
) -> PhaseAssignment {
    let (obs, tech) = (so.obs, mode.0);
    let n = obs.len();
    let num_snvs = obs[0].snv_calls.len();
    let bic_threshold = bic_threshold(n, num_snvs, has_phase_evidence);
    let (ll_k1, ll_k2) = tight_cluster_rescore(
        obs,
        (c_k1, &c0, &c1, &resp),
        mode,
        (use_meth, p.long_het_min_unit_sd),
    )
    .unwrap_or((ll_k1, ll_k2));
    let delta_ll = ll_k2 - ll_k1;
    let mean_u = f64::midpoint(c0.mu_units, c1.mu_units);
    let min_unit_diff = tech_unit_sd(mean_u, tech).ceil().max(1.0);
    // A close unphased minority is stutter-like noise; a balanced split is a het (gate4-clean:
    // error-free 1-unit HiFi hets were all vetoed). ponytail: 0.30 is a guess; tune on cluster.
    let close =
        c0.modal_branch == c1.modal_branch && (c0.mu_units - c1.mu_units).abs() <= min_unit_diff;
    let close_unphased_noise = !has_phase_evidence && close && c0.weight.min(c1.weight) < 0.30;
    // An unphased cluster below `long_min_allele_reads` (e.g. a single outlier read at 324x)
    // cannot pass `supported_split` and must not crush homozygote GQ via a near-threshold EM fit.
    let c0_hard = resp.iter().filter(|&&r| r >= 0.5).count();
    let hard_minor = c0_hard.min(n - c0_hard);
    let unphased_outlier =
        !has_phase_evidence && hard_minor < usize::try_from(p.long_min_allele_reads).unwrap_or(2);
    let unphased_veto = close_unphased_noise || unphased_outlier;
    // Haplotags and flank SNVs prove two haplotypes, not two lengths (#95).
    let modes_of = (use_meth, p.long_het_shared_mode_share);
    let same_length =
        has_phase_evidence && close && modes::shared_majority_mode(obs, (&c0, &c1), modes_of);
    let is_het = !unphased_veto && !same_length && delta_ll > bic_threshold;
    let one_length = same_length || (has_phase_evidence && equal_units(&c0, &c1));
    let margin = if unphased_veto {
        (bic_threshold - delta_ll)
            .max(0.0)
            .max(stutter_veto_margin(&resp))
    } else {
        delta_ll - bic_threshold
    };
    let gq = decision_gq(margin, one_length, is_het, p);
    let ratio = p.long_phase_somatic_sd_ratio;
    let resp_h0 = is_het.then(|| somatic::refit_wide_split(so, resp, mode, (use_meth, ratio)));
    PhaseAssignment {
        is_heterozygous: is_het,
        resp_h0: resp_h0.unwrap_or_else(|| vec![1.0; n]),
        gq,
    }
}

/// Runs deterministic multi-start `EM` phasing and `BIC` `K=2` vs `K=1` selection (`Opus I4`).
pub(crate) fn phase_diploid_spanning(
    obs: &[SpanningLongObs],
    locus: &LocusSpec,
    sex: Karyotype,
    mode: (TechMode, AssayMode),
    p: &ShortModelParams,
) -> PhaseAssignment {
    let n = obs.len();
    if n < 2 {
        return PhaseAssignment {
            is_heterozygous: false,
            resp_h0: vec![1.0; n],
            gq: if n == 1 {
                25_u32.min(hom_dropout_gq(obs))
            } else {
                0
            },
        };
    }
    // Any karyotype with two or more X copies carries an inactive, methylated X (which part of
    // its pseudoautosomal genes escape).
    let on_x = matches!(
        locus.chrom_class,
        ChromClass::X | ChromClass::Par | ChromClass::SplitParX
    );
    let use_meth = !(on_x && matches!(sex, Karyotype::Xx | Karyotype::Xxy | Karyotype::Xxx));
    let num_snvs = obs[0].snv_calls.len();

    let by_units = order_by_units(obs);
    let so = SortedObs {
        obs,
        by_units: &by_units,
    };
    let ones = vec![1.0_f64; n];
    let (c_k1, ll_k1, best_k2) = fit_one_and_two((so, &ones), num_snvs, mode, use_meth);
    let Some(k2) = best_k2 else {
        return PhaseAssignment {
            is_heterozygous: false,
            resp_h0: ones,
            gq: 40_u32.min(hom_dropout_gq(obs)),
        };
    };
    let has_phase_evidence = clusters_differ_in_phase(&k2.2, &k2.3, use_meth);
    if let Some(phase) = length_only_phase(obs, locus, &k2, (mode, use_meth, has_phase_evidence), p)
    {
        return phase;
    }
    decide_two_cluster_phase(
        so,
        (&c_k1, ll_k1, k2),
        (mode, use_meth, has_phase_evidence),
        p,
    )
}

/// Whether the two clusters are of one branch and centre on the same number of units.
fn equal_units(c0: &ClusterParams, c1: &ClusterParams) -> bool {
    c0.modal_branch == c1.modal_branch && (c0.mu_units - c1.mu_units).abs() < 0.5
}

/// [`margin_gq`] of a two-cluster fit. The margin caps a decision between lengths only: where two
/// proven haplotypes share `one_length`, the gain comes from the flank `SNV`s or haplotags, and
/// that it is near the threshold says nothing against the sizes.
fn decision_gq(margin: f64, one_length: bool, is_het: bool, p: &ShortModelParams) -> u32 {
    if one_length && !is_het {
        return 99;
    }
    let phred_scale = if one_length {
        0.0
    } else {
        p.long_gq.margin_phred_scale
    };
    margin_gq(margin, phred_scale)
}

#[path = "long_phase_modes.rs"]
mod modes;

#[path = "long_phase_somatic.rs"]
mod somatic;

#[cfg(test)]
#[path = "long_phase_tests.rs"]
mod tests;
