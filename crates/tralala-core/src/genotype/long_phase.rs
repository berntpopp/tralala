//! Flanking heterozygous `SNV` pileup and deterministic multi-start `EM` long-read phaser (`Opus I4`).

use std::collections::BTreeMap;

use crate::automaton::{DecompositionResult, UnitSpanRecord};
use crate::catalog::{ChromClass, Karyotype, LocusSpec};
use crate::genotype::types::{AssayMode, LocusRefContext, RawReadRecord, TechMode};
use crate::num::{f64_to_u32_clamped, ln_add_exp, u32_to_f64, usize_to_f64};
use crate::seq::base_to_2bit;

const MAX_PHASE_SNVS: usize = 8;
const MAX_SNV_EM_STARTS: usize = 5;
const EM_ITERATIONS: usize = 24;
const FLANK_PILEUP_RADIUS_BP: u64 = 20_000;

/// Per-site `(forward, reverse)` read counts indexed by 2-bit base.
type StrandCounts = ([u32; 4], [u32; 4]);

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
}

/// Output of `K=1` vs `K=2` diploid `EM` phasing on spanning long reads.
#[derive(Debug, Clone)]
pub(crate) struct PhaseAssignment {
    pub(crate) is_heterozygous: bool,
    /// Probability `r_i in [0.0, 1.0]` that spanning read `i` belongs to Haplotype 0.
    pub(crate) resp_h0: Vec<f64>,
    pub(crate) gq: u32,
}

fn is_homopolymer_in_window(gpos: u64, ref_ctx: &LocusRefContext) -> bool {
    if gpos < ref_ctx.win_start0 + 3 || gpos + 4 > ref_ctx.win_end0 {
        return false;
    }
    let idx = usize::try_from(gpos - ref_ctx.win_start0).unwrap_or(0);
    let win = &ref_ctx.ref_window[idx - 3..=idx + 3];
    let center = win[3];
    let left_same = win[..3].iter().rev().take_while(|&&b| b == center).count();
    let right_same = win[4..].iter().take_while(|&&b| b == center).count();
    left_same + 1 + right_same >= 4
}

fn walk_read_flank_bases(
    read: &RawReadRecord,
    excl_bounds: (u64, u64),
    win_bounds: (u64, u64),
) -> Vec<(u64, u8)> {
    let (excl_l, excl_r) = excl_bounds;
    let (min_g, max_g) = win_bounds;
    let mut out = Vec::new();
    if read.is_unmapped() || read.pos0 < 0 || read.cigar_ops.is_empty() {
        return out;
    }
    let mut r_cur = u64::try_from(read.pos0).unwrap_or(0);
    let mut q_cur = 0_usize;

    for &raw in &read.cigar_ops {
        let len = (raw >> 4) as usize;
        let op = raw & 0xF;
        match op {
            0 | 7 | 8 => {
                for off in 0..len {
                    let gp = r_cur + (off as u64);
                    let qp = q_cur + off;
                    let in_flank = gp >= min_g && gp <= max_g && (gp < excl_l || gp >= excl_r);
                    if in_flank
                        && qp < read.seq.len()
                        && read.qual.get(qp).copied().unwrap_or(30) >= 15
                        && let Some(b2) = base_to_2bit(read.seq[qp])
                    {
                        out.push((gp, b2));
                    }
                }
                r_cur += len as u64;
                q_cur += len;
            }
            1 | 4 => q_cur += len,
            2 | 3 => r_cur += len as u64,
            _ => {}
        }
    }
    out
}

fn select_phase_snv_candidates(
    pileup: impl IntoIterator<Item = (u64, StrandCounts)>,
    ref_ctx: &LocusRefContext,
) -> Vec<(u64, u8, u8, u32)> {
    let mut candidates = Vec::new();
    for (gp, (fwd, rev)) in pileup {
        if is_homopolymer_in_window(gp, ref_ctx) {
            continue;
        }
        let cnts = [
            fwd[0] + rev[0],
            fwd[1] + rev[1],
            fwd[2] + rev[2],
            fwd[3] + rev[3],
        ];
        let mut order = [0_u8, 1, 2, 3];
        order.sort_by_key(|&b| std::cmp::Reverse(cnts[usize::from(b)]));
        let (maj_b, min_b) = (order[0], order[1]);
        let (i_maj, i_min) = (usize::from(maj_b), usize::from(min_b));
        let (c_maj, c_min) = (cnts[i_maj], cnts[i_min]);
        let tot = c_maj + c_min;
        let fwd_tot = fwd[i_maj] + fwd[i_min];
        let rev_tot = rev[i_maj] + rev[i_min];
        let strand_ok = !(fwd_tot >= 2 && rev_tot >= 2) || (fwd[i_min] >= 1 && rev[i_min] >= 1);
        if tot >= 6 && c_min >= 3 && strand_ok {
            let maf = u32_to_f64(c_min) / u32_to_f64(tot);
            if (0.20..=0.80).contains(&maf) {
                candidates.push((gp, maj_b, min_b, c_min));
            }
        }
    }
    candidates.sort_by(|a, b| b.3.cmp(&a.3).then_with(|| a.0.cmp(&b.0)));
    candidates.truncate(MAX_PHASE_SNVS);
    candidates
}

/// Dense per-position `(fwd, rev)` base counts starting at genomic `lo`. The span is bounded by
/// the observed (ascending) bases, which `walk_read_flank_bases` already clips to the flank window.
fn dense_strand_pileup(
    reads: &[RawReadRecord],
    obs: &[SpanningLongObs],
    per_obs_bases: &[Vec<(u64, u8)>],
) -> (u64, Vec<StrandCounts>) {
    let first = per_obs_bases.iter().filter_map(|b| b.first());
    let lo = first.map(|p| p.0).min().unwrap_or(0);
    let last = per_obs_bases.iter().filter_map(|b| b.last());
    let hi = last.map(|p| p.0).max().unwrap_or(0);
    let span = usize::try_from(hi.saturating_sub(lo) + 1).unwrap_or(0);
    let mut pileup = vec![([0_u32; 4], [0_u32; 4]); span];
    for (o, bases) in obs.iter().zip(per_obs_bases) {
        let is_rev = reads[o.read_idx].is_reverse();
        for &(gp, b2) in bases {
            let slot = usize::try_from(gp - lo).ok();
            let Some(strands) = slot.and_then(|i| pileup.get_mut(i)) else {
                continue;
            };
            if is_rev {
                strands.1[usize::from(b2)] += 1;
            } else {
                strands.0[usize::from(b2)] += 1;
            }
        }
    }
    (lo, pileup)
}

/// Identifies up to `8` informative heterozygous flank `SNV`s (`minor >= 3`, `MAF in 0.20..=0.80`,
/// and both-strand minor support when both strands cover the site) and populates `obs[i].snv_calls`.
pub(crate) fn populate_flank_snv_calls(
    reads: &[RawReadRecord],
    obs: &mut [SpanningLongObs],
    locus: &LocusSpec,
    ref_ctx: &LocusRefContext,
) {
    if obs.len() < 6 {
        return;
    }
    let excl = (locus.start0.saturating_sub(30), locus.end + 30);
    let win = (
        locus.start0.saturating_sub(FLANK_PILEUP_RADIUS_BP),
        locus.end + FLANK_PILEUP_RADIUS_BP,
    );

    // Each read's bases come out strictly ascending in `gp` (CIGAR walk), so `binary_search`
    // replaces the former per-read `BTreeMap`.
    let per_obs_bases: Vec<Vec<(u64, u8)>> = obs
        .iter()
        .map(|o| walk_read_flank_bases(&reads[o.read_idx], excl, win))
        .collect();
    let (lo, pileup) = dense_strand_pileup(reads, obs, &per_obs_bases);
    // Ascending `gp`, covered sites only: the exact key order of the former `BTreeMap`.
    let covered = (lo..)
        .zip(pileup)
        .filter(|(_, (f, r))| f.iter().chain(r).any(|&c| c > 0));
    let candidates = select_phase_snv_candidates(covered, ref_ctx);

    for (o, bases) in obs.iter_mut().zip(&per_obs_bases) {
        o.snv_calls = candidates
            .iter()
            .map(|&(gp, maj_b, min_b, _)| {
                match bases
                    .binary_search_by_key(&gp, |p| p.0)
                    .ok()
                    .map(|i| bases[i].1)
                {
                    Some(b) if b == maj_b => Some(0),
                    Some(b) if b == min_b => Some(1),
                    _ => None,
                }
            })
            .collect();
    }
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
fn unit_ln_pdf(obs_u: f64, mu_u: f64, tech: TechMode) -> f64 {
    let sd = tech_unit_sd(mu_u, tech);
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
}

fn weighted_upper_median(obs: &[SpanningLongObs], weights: &[f64], w_sum: f64) -> f64 {
    let mut pairs: Vec<(f64, f64)> = obs
        .iter()
        .zip(weights)
        .map(|(o, &w)| (u32_to_f64(o.decomp.repcn), w))
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut acc = 0.0_f64;
    for &(u, w) in &pairs {
        acc += w;
        if acc >= 0.58 * w_sum {
            return u;
        }
    }
    pairs.last().map_or(0.0, |x| x.0)
}

const fn min_cluster_weight(assay: AssayMode) -> f64 {
    if matches!(assay, AssayMode::Amplicon) {
        0.03
    } else {
        0.08
    }
}

fn fit_cluster(
    obs: &[SpanningLongObs],
    weights: &[f64],
    num_snvs: usize,
    use_meth: bool,
    assay: AssayMode,
) -> ClusterParams {
    let w_sum: f64 = weights.iter().sum::<f64>().max(1e-6);
    let mu_units = weighted_upper_median(obs, weights, w_sum);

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
    }
}

fn obs_cluster_ln_prob(
    o: &SpanningLongObs,
    cl: &ClusterParams,
    tech: TechMode,
    use_meth: bool,
) -> f64 {
    let mut ll = unit_ln_pdf(u32_to_f64(o.decomp.repcn), cl.mu_units, tech);
    if o.decomp.branch_idx != cl.modal_branch {
        ll -= 4.0;
    }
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

fn run_single_em_start(
    obs: &[SpanningLongObs],
    mut resp: Vec<f64>,
    mode: (TechMode, AssayMode),
    use_meth: bool,
) -> (f64, Vec<f64>, ClusterParams, ClusterParams) {
    let (tech, assay) = mode;
    let n = obs.len();
    let num_snvs = obs.first().map_or(0, |o| o.snv_calls.len());
    let mut r_comp = vec![0.0_f64; n];
    let mut c0 = fit_cluster(obs, &resp, num_snvs, use_meth, assay);
    for (rc, &r) in r_comp.iter_mut().zip(&resp) {
        *rc = 1.0 - r;
    }
    let mut c1 = fit_cluster(obs, &r_comp, num_snvs, use_meth, assay);
    let mut total_ll = f64::NEG_INFINITY;
    let weight_prior = if matches!(assay, AssayMode::Amplicon) {
        0.5
    } else {
        2.0
    };

    for _ in 0..EM_ITERATIONS {
        total_ll = 0.0;
        let ln_w0 = c0.weight.ln();
        let ln_w1 = (1.0 - c0.weight).ln();
        for (i, o) in obs.iter().enumerate() {
            let l0 = ln_w0 + obs_cluster_ln_prob(o, &c0, tech, use_meth);
            let l1 = ln_w1 + obs_cluster_ln_prob(o, &c1, tech, use_meth);
            let denom = ln_add_exp(l0, l1);
            total_ll += denom;
            resp[i] = (l0 - denom).exp().clamp(1e-4, 1.0 - 1e-4);
            r_comp[i] = 1.0 - resp[i];
        }
        total_ll += weight_prior * (4.0 * c0.weight * (1.0 - c0.weight)).max(1e-4).ln();
        c0 = fit_cluster(obs, &resp, num_snvs, use_meth, assay);
        c1 = fit_cluster(obs, &r_comp, num_snvs, use_meth, assay);
    }
    (total_ll, resp, c0, c1)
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

/// Runs deterministic multi-start `EM` phasing and `BIC` `K=2` vs `K=1` selection (`Opus I4`).
pub(crate) fn phase_diploid_spanning(
    obs: &[SpanningLongObs],
    locus: &LocusSpec,
    sex: Karyotype,
    mode: (TechMode, AssayMode),
) -> PhaseAssignment {
    let (tech, assay) = mode;
    let n = obs.len();
    if n < 2 {
        return PhaseAssignment {
            is_heterozygous: false,
            resp_h0: vec![1.0; n],
            gq: if n == 1 { 25 } else { 0 },
        };
    }
    // Any karyotype with two or more X copies carries an inactive, methylated X.
    let use_meth = !(locus.chrom_class == ChromClass::X
        && matches!(sex, Karyotype::Xx | Karyotype::Xxy | Karyotype::Xxx));
    let num_snvs = obs[0].snv_calls.len();

    let ones = vec![1.0_f64; n];
    let mut c_k1 = fit_cluster(obs, &ones, num_snvs, use_meth, assay);
    c_k1.weight = 1.0;
    let ll_k1: f64 = obs
        .iter()
        .map(|o| obs_cluster_ln_prob(o, &c_k1, tech, use_meth))
        .sum();

    let starts = build_deterministic_em_starts(obs);
    let mut best_k2: Option<(f64, Vec<f64>, ClusterParams, ClusterParams)> = None;
    for init in starts {
        let cand = run_single_em_start(obs, init, (tech, assay), use_meth);
        if best_k2.as_ref().is_none_or(|b| cand.0 > b.0) {
            best_k2 = Some(cand);
        }
    }
    let Some((ll_k2, resp, c0, c1)) = best_k2 else {
        return PhaseAssignment {
            is_heterozygous: false,
            resp_h0: ones,
            gq: 40,
        };
    };

    let has_phase_evidence = (c0.hp1_prob - c1.hp1_prob).abs() >= 0.55
        || (use_meth && (c0.meth_mean - c1.meth_mean).abs() >= 0.45)
        || c0
            .snv_min_probs
            .iter()
            .zip(&c1.snv_min_probs)
            .any(|(&p0, &p1)| (p0 - p1).abs() >= 0.55);

    let extra_df = 2.0 + usize_to_f64(num_snvs) * 0.6;
    let bic_threshold =
        0.5 * extra_df * usize_to_f64(n).ln() + if has_phase_evidence { 0.0 } else { 5.5 };
    let delta_ll = ll_k2 - ll_k1;
    let mean_u = f64::midpoint(c0.mu_units, c1.mu_units);
    let min_unit_diff = tech_unit_sd(mean_u, tech).ceil().max(1.0);
    // A close unphased minority is stutter-like noise; a balanced split is a het (gate4-clean:
    // error-free 1-unit HiFi hets were all vetoed). ponytail: 0.30 is a guess; tune on cluster.
    let minor = c0.weight.min(c1.weight);
    let close_unphased_noise = !has_phase_evidence
        && c0.modal_branch == c1.modal_branch
        && (c0.mu_units - c1.mu_units).abs() <= min_unit_diff
        && minor < 0.30;

    let is_het = !close_unphased_noise && delta_ll > bic_threshold;
    let margin = (delta_ll - bic_threshold).abs().min(22.0);
    let gq = (20 + f64_to_u32_clamped(margin * 4.0)).min(99);

    PhaseAssignment {
        is_heterozygous: is_het,
        resp_h0: if is_het { resp } else { ones },
        gq,
    }
}

#[cfg(test)]
#[path = "long_phase_tests.rs"]
mod tests;
