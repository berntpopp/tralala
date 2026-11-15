//! Exact Gamma-Poisson marked point-process short-read genotyper (`Opus C1, C2, C3, I3, M1-M3`).

use std::collections::BTreeMap;

use crate::automaton::DecompScratch;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::{
    AnchoredIrrFrag, ClassifiedFragments, EnclosingFrag, FlankingPartialFrag, SpanningPairFrag,
    reconcile_and_classify_short_capped, scale_ultra_deep_cn_inputs,
};
use crate::genotype::short_grid::{
    ActiveBranch, build_unit_grid, group_irr_buckets, hpd_95_interval, materialize_short_allele,
    refine_unit_sets, select_active_branches, stutter_probs_7,
};
use crate::genotype::types::{AssayMode, LocusCall, LocusJob, sort_coupled_alleles};
use crate::num::{f64_to_u32_clamped, ln_neg_binomial_pmf, logsumexp, u32_to_f64, usize_to_f64};
use crate::repeat_mut::evaluate_short_locus_mut;

const GAMMA_POISSON_PHI: f64 = 0.04;
const IRR_BG_EPS0: f64 = 0.05;
const MIN_ANCHOR_BP: usize = 10;
/// Soft floor on alleles shorter than a read's observed repeat bases (design §4.5 D1): a
/// wrongly anchored far flank (Illumina 3' errors) must not rule the true allele out.
const SHORT_FLOOR_EPS: f64 = 0.05;

/// Allocated external `PairedIrr` counts and capture efficiency for one locus (`Opus C5, M3`).
#[derive(Debug, Clone, Default)]
pub(crate) struct AllocatedIrrEvidence {
    pub(crate) extra_counts: BTreeMap<Vec<u8>, u32>,
    pub(crate) capture_efficiency: f64,
}

#[derive(Debug, Clone)]
struct GridPoint {
    repcn: u32,
    len_bp: u32,
    branch_idx: usize,
    ln_prior: f64,
    big_lambda: f64,
    frag_rates: Vec<f64>,
    motif_mu_irr: Vec<f64>,
}

fn frd_background_rate(mapq: u8, rho: f64) -> f64 {
    let pi_frd = 10.0_f64.powf(-f64::from(mapq) / 10.0).clamp(1e-5, 0.5);
    (2.0 * rho * pi_frd * 1e-2).max(1e-12)
}

fn enclosing_point_rate(
    f: &EnclosingFrag,
    repcn: u32,
    branch: &ActiveBranch,
    profile: &SampleProfile,
    locus_ref_bp: i64,
) -> f64 {
    let (obs_c, rel_fit) = if let Some(b_idx) = branch.branch_idx {
        let Some((c_b, ln_b)) = f.branch_decomps.get(b_idx).and_then(|x| *x) else {
            return 0.0;
        };
        let mut max_ln = f.best_decomp.ln_likelihood;
        for entry in f.branch_decomps.iter().flatten() {
            max_ln = max_ln.max(entry.1);
        }
        (c_b, (ln_b - max_ln).clamp(-35.0, 0.0).exp())
    } else if f.best_decomp.branch_id == branch.branch_id {
        (f.best_decomp.repcn, 1.0)
    } else {
        (f.best_decomp.repcn, 1e-6)
    };

    let delta = i64::from(obs_c) - i64::from(repcn);
    let stutter = if (-3..=3).contains(&delta) {
        let probs = stutter_probs_7(repcn, branch.min_counted_units, profile.pcr);
        probs[usize::try_from(delta + 3).unwrap_or(3)]
    } else {
        let excess = u32_to_f64(u32::try_from(delta.unsigned_abs()).unwrap_or(10) - 3);
        1e-5 * (-1.4 * excess).exp()
    };

    let cand_bp = branch.len_bp(obs_c).unwrap_or(obs_c * branch.unit_bp);
    let max_encl_bp = f
        .eff_read_len
        .saturating_sub(2 * f.min_anchor_bp)
        .saturating_add(4);
    let obs_indicator = if cand_bp <= max_encl_bp { 1.0 } else { 0.02 };
    let ins_factor = f.outer_ref_span.map_or(1.0, |span| {
        let l_c = i64::from(branch.len_bp(repcn).unwrap_or(cand_bp));
        profile.insert_prob(span + l_c - locus_ref_bp).max(1e-7)
    });
    2.0 * profile.rho * rel_fit * stutter * obs_indicator * ins_factor
}

fn spanning_point_rate(
    f: &SpanningPairFrag,
    len_bp: u32,
    profile: &SampleProfile,
    locus_ref_bp: i64,
) -> f64 {
    let implied_x = f.obs_ref_span + i64::from(len_bp) - locus_ref_bp;
    let floor = if len_bp + 6 < f.min_repeat_bp {
        SHORT_FLOOR_EPS
    } else {
        1.0
    };
    floor * profile.rho * profile.insert_prob(implied_x)
}

fn flanking_partial_point_rate(
    f: &FlankingPartialFrag,
    repcn: u32,
    branch: &ActiveBranch,
    profile: &SampleProfile,
) -> f64 {
    let branch_pen = if branch.branch_idx.is_none() && f.branch_id != branch.branch_id {
        1e-3
    } else {
        1.0
    };
    // Mixed unit lengths (DM2 CAGG/CA): a unit count is not a length, so bound in bp.
    let (have, need, step) = if branch.has_mixed_unit_lengths() {
        let len = branch.len_bp(repcn).unwrap_or(0);
        (len, f.overhang_bp, branch.unit_bp.max(1))
    } else {
        (repcn, f.min_units, 1)
    };
    if have >= need {
        2.0 * profile.rho * branch_pen
    } else if have + step >= need {
        0.45 * 2.0 * profile.rho * branch_pen
    } else {
        2.0 * profile.rho * branch_pen * SHORT_FLOOR_EPS
    }
}

fn anchored_irr_point_rate(
    f: &AnchoredIrrFrag,
    len_bp: u32,
    branch: &ActiveBranch,
    profile: &SampleProfile,
) -> f64 {
    if !branch.matches_motif(&f.canonical_motif) {
        return 1e-9;
    }
    let anchor_pad = u32::try_from(MIN_ANCHOR_BP.saturating_sub(1)).unwrap_or(9);
    let lo = (f.anchor_dist_bp.saturating_add(f.irr_repeat_bp)) as usize;
    let hi = (f
        .anchor_dist_bp
        .saturating_add(len_bp)
        .saturating_add(anchor_pad)) as usize;
    let mass = profile.insert_mass_range(lo, hi);
    2.0 * profile.rho * profile.gc_ratio * mass
}

fn integrated_local_rate(len_bp: u32, unit_bp: u32, profile: &SampleProfile) -> f64 {
    let r_bp = f64_to_u32_clamped(profile.mean_read_len).max(50) as usize;
    let l_u = len_bp as usize;
    let u_bp = (unit_bp as usize).max(1);
    let min_span = l_u + 2 * MIN_ANCHOR_BP;
    let max_part = l_u.min(r_bp.saturating_sub(MIN_ANCHOR_BP));

    if !profile.is_paired_end {
        let single_encl = r_bp.saturating_sub(min_span - 1);
        let part_pos = (max_part + 1).saturating_sub(u_bp);
        return profile.rho * 2.0 * usize_to_f64(single_encl + part_pos);
    }

    let cross_both = profile.expected_spanning_positions(min_span);
    let lambda_part = if max_part >= u_bp {
        let lo = profile.expected_spanning_positions(u_bp + MIN_ANCHOR_BP);
        let hi = profile.expected_spanning_positions(max_part + MIN_ANCHOR_BP + 1);
        2.0 * (lo - hi).max(0.0)
    } else {
        0.0
    };
    let lambda_airr = if l_u >= r_bp {
        let all_x = profile.expected_spanning_positions(r_bp + MIN_ANCHOR_BP);
        // Clamped: each bp of allele turns ~1 spanning into ~2 IRR positions; gc < 0.5 would
        // make a longer hidden allele cheaper (#21.2).
        2.0 * profile.gc_ratio.max(0.5) * (all_x - cross_both).max(0.0)
    } else {
        0.0
    };
    profile.rho * (cross_both + lambda_part + lambda_airr)
}

struct ModelTables {
    points: Vec<GridPoint>,
    frd_rates: Vec<f64>,
    pirr_counts: Vec<u64>,
    n_local: usize,
}

/// Paired `IRR`s come only from the sample-wide pool allocation: local pure pairs carry no
/// locus information and were pooled by `deconvolve_global_irr_pool` (issue #25).
fn combine_paired_irrs(alloc: &AllocatedIrrEvidence) -> (Vec<Vec<u8>>, Vec<u64>) {
    let motifs: Vec<Vec<u8>> = alloc.extra_counts.keys().cloned().collect();
    let counts: Vec<u64> = alloc.extra_counts.values().map(|&c| u64::from(c)).collect();
    (motifs, counts)
}

fn build_frd_vector(frags: &ClassifiedFragments, rho: f64) -> Vec<f64> {
    let mut frd_rates = Vec::with_capacity(frags.local_count());
    for e in &frags.enclosing {
        frd_rates.push(frd_background_rate(e.mapq, rho) * 0.01);
    }
    for s in &frags.spanning_pairs {
        frd_rates.push(frd_background_rate(s.mapq, rho));
    }
    for p in &frags.flanking_partials {
        frd_rates.push(frd_background_rate(p.mapq, rho));
    }
    for a in &frags.anchored_irrs {
        frd_rates.push(frd_background_rate(a.anchor_mapq, rho));
    }
    frd_rates
}

fn build_single_grid_point(
    state: (usize, u32, u32),
    branch: &ActiveBranch,
    frags: &ClassifiedFragments,
    profile: &SampleProfile,
    irr_ctx: (&[u64], f64, i64),
) -> GridPoint {
    let (b_i, c, len_bp) = state;
    let (bucket_masks, eta, l_ref_i) = irr_ctx;
    let mut frag_rates = Vec::with_capacity(frags.local_count());
    for e in &frags.enclosing {
        frag_rates.push(enclosing_point_rate(e, c, branch, profile, l_ref_i));
    }
    for s in &frags.spanning_pairs {
        frag_rates.push(spanning_point_rate(s, len_bp, profile, l_ref_i));
    }
    for p in &frags.flanking_partials {
        frag_rates.push(flanking_partial_point_rate(p, c, branch, profile));
    }
    for a in &frags.anchored_irrs {
        frag_rates.push(anchored_irr_point_rate(a, len_bp, branch, profile));
    }
    let bit = if b_i < 63 { 1_u64 << b_i } else { 0 };
    let k_match = bucket_masks.iter().filter(|&&mk| (mk & bit) != 0).count();
    let per_bucket = if profile.is_paired_end && k_match > 0 {
        profile.gc_ratio * profile.rho * eta * profile.expected_excess_span(len_bp)
            / usize_to_f64(k_match)
    } else {
        0.0
    };
    let motif_mu_irr = bucket_masks
        .iter()
        .map(|&mk| if (mk & bit) != 0 { per_bucket } else { 0.0 })
        .collect();
    GridPoint {
        repcn: c,
        len_bp,
        branch_idx: b_i,
        ln_prior: branch.ln_prior,
        big_lambda: integrated_local_rate(len_bp, branch.unit_bp, profile),
        frag_rates,
        motif_mu_irr,
    }
}

fn build_model_tables(
    unit_sets: &[Vec<u32>],
    branches: &[ActiveBranch],
    frags: &ClassifiedFragments,
    profile: &SampleProfile,
    irr_env: (&AllocatedIrrEvidence, u64),
) -> ModelTables {
    let (alloc, locus_ref_bp) = irr_env;
    let (obs_motifs, obs_counts) = combine_paired_irrs(alloc);
    let (bucket_masks, pirr_counts) = group_irr_buckets(branches, &obs_motifs, &obs_counts);
    let frd_rates = build_frd_vector(frags, profile.rho);
    let l_ref_i = i64::try_from(locus_ref_bp).unwrap_or(0);
    let eta = if alloc.capture_efficiency > 0.0 {
        alloc.capture_efficiency
    } else {
        1.0
    };
    let mut points = Vec::new();
    for (b_i, branch) in branches.iter().enumerate() {
        for &c in &unit_sets[b_i] {
            if let Some(len_bp) = branch.len_bp(c) {
                points.push(build_single_grid_point(
                    (b_i, c, len_bp),
                    branch,
                    frags,
                    profile,
                    (&bucket_masks, eta, l_ref_i),
                ));
            }
        }
    }
    points.sort_by_key(|p| (p.repcn, p.len_bp, p.branch_idx));
    ModelTables {
        points,
        frd_rates,
        pirr_counts,
        n_local: frags.local_count(),
    }
}

fn score_genotype_tuple(indices: &[usize], tbl: &ModelTables) -> f64 {
    let inv_p = 1.0 / usize_to_f64(indices.len().max(1));
    let mut ln_prob = 0.0_f64;

    for idx in indices {
        ln_prob += 0.15 * tbl.points[*idx].ln_prior;
    }
    for (f_i, &frd) in tbl.frd_rates.iter().enumerate() {
        let mut sum_rate = frd;
        for &g_i in indices {
            sum_rate += tbl.points[g_i].frag_rates[f_i];
        }
        ln_prob += (sum_rate * inv_p).max(1e-300).ln();
    }

    let total_lambda: f64 = indices.iter().map(|&g_i| tbl.points[g_i].big_lambda).sum();
    let inv_phi = 1.0 / GAMMA_POISSON_PHI;
    let n_loc_f = usize_to_f64(tbl.n_local);
    ln_prob += n_loc_f * usize_to_f64(indices.len()).ln();
    ln_prob -= (n_loc_f + inv_phi) * (1.0 + GAMMA_POISSON_PHI * total_lambda).ln();

    for (m_i, &k_irr) in tbl.pirr_counts.iter().enumerate() {
        let mut mu_m = IRR_BG_EPS0;
        for &g_i in indices {
            mu_m += tbl.points[g_i].motif_mu_irr[m_i];
        }
        if k_irr > 0 || mu_m > IRR_BG_EPS0 + 1e-6 {
            ln_prob += ln_neg_binomial_pmf(k_irr, mu_m, GAMMA_POISSON_PHI);
        }
    }
    ln_prob
}

struct PosteriorSummary {
    map_indices: Vec<usize>,
    order_marginals: Vec<BTreeMap<u32, f64>>,
    sum_marginal: Option<BTreeMap<u32, f64>>,
    gq: u32,
}

fn solve_haploid(tbl: &ModelTables) -> PosteriorSummary {
    let m = tbl.points.len();
    let scores: Vec<f64> = (0..m).map(|i| score_genotype_tuple(&[i], tbl)).collect();
    let lse = logsumexp(&scores);
    let mut best_i = 0_usize;
    let mut marg = BTreeMap::new();
    for (i, &s) in scores.iter().enumerate() {
        if s > scores[best_i] {
            best_i = i;
        }
        let p = (s - lse).exp();
        *marg.entry(tbl.points[i].repcn).or_insert(0.0) += p;
    }
    let map_p = marg.get(&tbl.points[best_i].repcn).copied().unwrap_or(1.0);
    let gq = f64_to_u32_clamped((-10.0 * (1.0 - map_p).clamp(1e-10, 1.0).log10()).round()).min(99);
    PosteriorSummary {
        map_indices: vec![best_i],
        order_marginals: vec![marg],
        sum_marginal: None,
        gq,
    }
}

fn solve_diploid(tbl: &ModelTables) -> PosteriorSummary {
    let m = tbl.points.len();
    let mut pairs: Vec<(usize, usize, f64)> = Vec::with_capacity((m * (m + 1)) >> 1);
    let mut best_idx = 0_usize;
    for i in 0..m {
        for j in i..m {
            let s = score_genotype_tuple(&[i, j], tbl);
            let is_better = if pairs.is_empty() {
                true
            } else {
                let (bi, bj, bs) = pairs[best_idx];
                if (s - bs).abs() <= 1e-6 {
                    let gap_cur = tbl.points[j].repcn.abs_diff(tbl.points[i].repcn);
                    let gap_best = tbl.points[bj].repcn.abs_diff(tbl.points[bi].repcn);
                    gap_cur < gap_best || (gap_cur == gap_best && s > bs)
                } else {
                    s > bs
                }
            };
            if is_better {
                best_idx = pairs.len();
            }
            pairs.push((i, j, s));
        }
    }
    let all_scores: Vec<f64> = pairs.iter().map(|x| x.2).collect();
    let lse = logsumexp(&all_scores);
    let mut marg1: BTreeMap<u32, f64> = BTreeMap::new();
    let mut marg2: BTreeMap<u32, f64> = BTreeMap::new();
    let mut sum_marg: BTreeMap<u32, f64> = BTreeMap::new();
    let mut exact_pair_prob = 0.0_f64;
    let (bi, bj, _) = pairs[best_idx];
    let map_c = (tbl.points[bi].repcn, tbl.points[bj].repcn);

    for &(i, j, s) in &pairs {
        let p = (s - lse).exp();
        let c1 = tbl.points[i].repcn;
        let c2 = tbl.points[j].repcn;
        *marg1.entry(c1).or_insert(0.0) += p;
        *marg2.entry(c2).or_insert(0.0) += p;
        *sum_marg.entry(c1.saturating_add(c2)).or_insert(0.0) += p;
        if (c1, c2) == map_c {
            exact_pair_prob += p;
        }
    }
    let gq =
        f64_to_u32_clamped((-10.0 * (1.0 - exact_pair_prob).clamp(1e-10, 1.0).log10()).round())
            .min(99);
    PosteriorSummary {
        map_indices: vec![bi, bj],
        order_marginals: vec![marg1, marg2],
        sum_marginal: Some(sum_marg),
        gq,
    }
}

fn solve_triploid(tbl: &ModelTables) -> PosteriorSummary {
    let single = solve_haploid(tbl);
    let mut ranked: Vec<usize> = (0..tbl.points.len()).collect();
    ranked.sort_by(|&a, &b| {
        let pa = single.order_marginals[0]
            .get(&tbl.points[a].repcn)
            .copied()
            .unwrap_or(0.0);
        let pb = single.order_marginals[0]
            .get(&tbl.points[b].repcn)
            .copied()
            .unwrap_or(0.0);
        pb.total_cmp(&pa)
    });
    ranked.truncate(28);
    ranked.sort_unstable();

    let mut triples: Vec<(usize, usize, usize, f64)> = Vec::new();
    let mut best_t = 0_usize;
    for (ai, &i) in ranked.iter().enumerate() {
        for (aj, &j) in ranked.iter().enumerate().skip(ai) {
            for &k in ranked.iter().skip(aj) {
                let s = score_genotype_tuple(&[i, j, k], tbl);
                if triples.is_empty() || s > triples[best_t].3 {
                    best_t = triples.len();
                }
                triples.push((i, j, k, s));
            }
        }
    }
    let lse = logsumexp(&triples.iter().map(|x| x.3).collect::<Vec<_>>());
    let (bi, bj, bk, _) = triples[best_t];
    // Indices ascend and points sort by repcn, so this tuple is the sorted repeat-count triple.
    let rc = |i: usize, j: usize, k: usize| {
        (
            tbl.points[i].repcn,
            tbl.points[j].repcn,
            tbl.points[k].repcn,
        )
    };
    let mut margs = vec![BTreeMap::new(); 3];
    let mut map_p = 0.0_f64;
    for &(i, j, k, s) in &triples {
        let p = (s - lse).exp();
        *margs[0].entry(tbl.points[i].repcn).or_insert(0.0) += p;
        *margs[1].entry(tbl.points[j].repcn).or_insert(0.0) += p;
        *margs[2].entry(tbl.points[k].repcn).or_insert(0.0) += p;
        if rc(i, j, k) == rc(bi, bj, bk) {
            map_p += p;
        }
    }
    let gq = f64_to_u32_clamped((-10.0 * (1.0 - map_p).clamp(1e-10, 1.0).log10()).round()).min(99);
    PosteriorSummary {
        map_indices: vec![bi, bj, bk],
        order_marginals: margs,
        sum_marginal: None,
        gq,
    }
}

fn solve_by_ploidy(ploidy: usize, tbl: &ModelTables) -> PosteriorSummary {
    match ploidy {
        1 => solve_haploid(tbl),
        2 => solve_diploid(tbl),
        _ => solve_triploid(tbl),
    }
}

struct RidgeSummary {
    is_ridge: bool,
    capture_lb: bool,
    sum_repcn_ci: Option<(u32, u32, u32)>,
    both_alleles_ge: Option<u32>,
    allele_cis: Vec<(u32, u32)>,
}

fn build_supra_ridge_summary(
    is_ridge: bool,
    capture_lb: bool,
    ridge_cut: f64,
    ctx: (
        &PosteriorSummary,
        &ModelTables,
        &[ActiveBranch],
        &BTreeMap<u32, f64>,
    ),
) -> RidgeSummary {
    let (post, fine_tbl, branches, sum_marg) = ctx;
    let pt0 = &fine_tbl.points[post.map_indices[0]];
    let pt1 = &fine_tbl.points[post.map_indices[1]];
    let sum_est = pt0.repcn.saturating_add(pt1.repcn);
    let (s_lo, s_hi) = hpd_95_interval(sum_marg, sum_est);
    let (m0_lo, _) = hpd_95_interval(&post.order_marginals[0], pt0.repcn);
    let b0 = &branches[pt0.branch_idx];
    let fixed_bp =
        f64::from(b0.uncounted_bp.saturating_add(b0.counted_fixed_bp)) + f64::from(b0.bp_offset);
    let ridge_u = b0.min_counted_units.saturating_add(f64_to_u32_clamped(
        (ridge_cut - fixed_bp).max(0.0) / u32_to_f64(b0.unit_bp.max(1)),
    ));
    let min_floor = m0_lo.min(ridge_u).min(pt0.repcn).max(b0.min_counted_units);
    let ci0_hi = (s_hi.saturating_add(1) >> 1).max(min_floor);
    let ci1_lo = s_lo >> 1;
    let ci1_hi = s_hi.saturating_sub(min_floor).max(ci1_lo);
    RidgeSummary {
        is_ridge,
        capture_lb,
        sum_repcn_ci: Some((sum_est, s_lo, s_hi)),
        both_alleles_ge: Some(min_floor),
        allele_cis: vec![(min_floor, ci0_hi), (ci1_lo, ci1_hi)],
    }
}

fn compute_ridge_and_cis(
    ploidy: usize,
    post: &PosteriorSummary,
    fine_tbl: &ModelTables,
    branches: &[ActiveBranch],
    ctx: (&SampleProfile, bool),
) -> RidgeSummary {
    let (profile, unbridged) = ctx;
    let span_lim = if unbridged {
        profile.insert_mean
    } else {
        (profile.insert_mean + 2.0 * profile.insert_sd)
            .min(usize_to_f64(profile.max_insert).max(profile.mean_read_len))
    };
    let ridge_cut = (span_lim - 2.0 * usize_to_f64(MIN_ANCHOR_BP)).max(profile.mean_read_len);
    let min_map_bp = post
        .map_indices
        .iter()
        .map(|&idx| fine_tbl.points[idx].len_bp)
        .min()
        .unwrap_or(0);
    let max_map_bp = post
        .map_indices
        .iter()
        .map(|&idx| fine_tbl.points[idx].len_bp)
        .max()
        .unwrap_or(0);
    let both_supra = f64::from(min_map_bp) > ridge_cut;
    let capture_lb = profile.assay == AssayMode::Capture && f64::from(max_map_bp) > ridge_cut;
    let is_ridge = ploidy >= 2 && (both_supra || capture_lb);
    if both_supra
        && post.map_indices.len() == 2
        && let Some(sum_marg) = &post.sum_marginal
    {
        return build_supra_ridge_summary(
            is_ridge,
            capture_lb,
            ridge_cut,
            (post, fine_tbl, branches, sum_marg),
        );
    }
    let allele_cis = post
        .map_indices
        .iter()
        .enumerate()
        .map(|(slot, &g_idx)| {
            hpd_95_interval(&post.order_marginals[slot], fine_tbl.points[g_idx].repcn)
        })
        .collect();
    RidgeSummary {
        is_ridge,
        capture_lb,
        sum_repcn_ci: None,
        both_alleles_ge: None,
        allele_cis,
    }
}

fn solve_two_stage_posterior(
    ploidy: usize,
    branches: &[ActiveBranch],
    frags: &ClassifiedFragments,
    profile: &SampleProfile,
    ctx: (&AllocatedIrrEvidence, u64, u64),
) -> (ModelTables, PosteriorSummary) {
    let (alloc, ref_bp, total_pirr) = ctx;
    let pirr_f = f64::from(u32::try_from(total_pirr).unwrap_or(u32::MAX));
    let coarse_sets: Vec<Vec<u32>> = branches
        .iter()
        .map(|b| build_unit_grid(b, frags, profile, pirr_f, ref_bp))
        .collect();
    let coarse_tbl = build_model_tables(&coarse_sets, branches, frags, profile, (alloc, ref_bp));
    let coarse_post = solve_by_ploidy(ploidy, &coarse_tbl);
    let map_pts: Vec<(usize, u32)> = coarse_post
        .map_indices
        .iter()
        .map(|&idx| {
            (
                coarse_tbl.points[idx].branch_idx,
                coarse_tbl.points[idx].repcn,
            )
        })
        .collect();
    let fine_sets = refine_unit_sets(
        &coarse_sets,
        branches,
        &map_pts,
        &coarse_post.order_marginals,
    );
    let fine_tbl = build_model_tables(&fine_sets, branches, frags, profile, (alloc, ref_bp));
    let post = solve_by_ploidy(ploidy, &fine_tbl);
    (fine_tbl, post)
}

/// Runs the exact Gamma-Poisson short-read genotyper for `ploidy` in `0..=3`.
pub(crate) fn genotype_short_locus(
    job: &LocusJob<'_>,
    profile: &SampleProfile,
    alloc: &AllocatedIrrEvidence,
) -> LocusCall {
    if job.ploidy == 0 {
        return job.empty_call();
    }
    let mut scratch = DecompScratch::new();
    let (frags, thin_ratio) = reconcile_and_classify_short_capped(
        job.reads,
        job.locus,
        job.ref_ctx,
        profile,
        &mut scratch,
    );
    let (cn_prof, cn_alloc) = scale_ultra_deep_cn_inputs(profile, alloc, thin_ratio);
    let branches = select_active_branches(job.locus, &frags);
    let (_, pirr_counts_all) = combine_paired_irrs(&cn_alloc);
    let total_pirr: u64 = pirr_counts_all.iter().sum();
    let (fine_tbl, post) = solve_two_stage_posterior(
        job.ploidy,
        &branches,
        &frags,
        &cn_prof,
        (&cn_alloc, job.locus.ref_len_bp(), total_pirr),
    );
    let unbridged = frags.enclosing.is_empty() && frags.spanning_pairs.is_empty();
    let ridge = compute_ridge_and_cis(
        job.ploidy,
        &post,
        &fine_tbl,
        &branches,
        (&cn_prof, unbridged),
    );

    let mut alleles = Vec::with_capacity(job.ploidy);
    for (slot, &g_idx) in post.map_indices.iter().enumerate() {
        let pt = &fine_tbl.points[g_idx];
        alleles.push(materialize_short_allele(
            job.locus,
            &branches[pt.branch_idx],
            (pt.repcn, ridge.allele_cis[slot]),
            &frags,
            &mut scratch,
        ));
    }
    sort_coupled_alleles(&mut alleles);
    let second =
        (alleles.len() == 2 && alleles[0].repcn != alleles[1].repcn).then(|| alleles[1].repcn);
    let low_support =
        post.gq <= 5 && total_pirr == 0 && second.is_some_and(|c| !frags.supports_units(c));

    let rmut = evaluate_short_locus_mut(
        job.locus,
        job.reads,
        &alleles,
        job.ploidy,
        (profile.assay, profile.pcr),
    );
    let counts = frags.to_evidence_counts(total_pirr);
    let mut call = job.finish_call(alleles, (post.gq, ridge.is_ridge), rmut, counts);
    call.sum_repcn_ci = ridge.sum_repcn_ci;
    call.both_alleles_ge = ridge.both_alleles_ge;
    call.capture_lower_bound = ridge.capture_lb;
    call.low_support = low_support;
    call
}

#[cfg(test)]
#[path = "short_tests.rs"]
mod tests;
