//! Exact Gamma-Poisson marked point-process short-read genotyper (`Opus C1, C2, C3, I3, M1-M3`).

use std::collections::{BTreeMap, BTreeSet};

use crate::automaton::{
    DecompScratch, FrameshiftCall, FrameshiftConfig, FrameshiftFragment, FrameshiftIndex,
};
use crate::catalog::LocusSpec;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::{
    AnchoredIrrFrag, ClassifiedFragments, EnclosingFrag, FlankingPartialFrag, SpanningPairFrag,
    reconcile_and_classify_short,
};
use crate::genotype::short_grid::{
    ActiveBranch, build_unit_grid, materialize_short_allele, select_active_branches,
    stutter_probs_7,
};
use crate::genotype::types::{
    AssayMode, EvidenceCounts, LocusCall, LocusJob, PcrMode, RawReadRecord, sort_coupled_alleles,
};
use crate::num::{f64_to_u32_clamped, ln_neg_binomial_pmf, logsumexp, u32_to_f64, usize_to_f64};

const GAMMA_POISSON_PHI: f64 = 0.04;
const IRR_BG_EPS0: f64 = 0.05;
const MIN_ANCHOR_BP: usize = 10;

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
    if len_bp + 6 < f.min_repeat_bp {
        return 1e-11;
    }
    let implied_x = f.obs_ref_span + i64::from(len_bp) - locus_ref_bp;
    profile.rho * profile.insert_prob(implied_x)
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
    if repcn >= f.min_units {
        2.0 * profile.rho * branch_pen
    } else {
        let diff = i32::try_from((f.min_units - repcn).min(12)).unwrap_or(12);
        2.0 * profile.rho * branch_pen * 0.02 * 0.15_f64.powi(diff)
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
    let lo = (f.anchor_dist_bp.saturating_add(f.irr_read_len)) as usize;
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
    let min_span = l_u + 2 * MIN_ANCHOR_BP;

    let cross_both = if profile.is_paired_end {
        let span_pairs = profile.expected_spanning_positions(min_span);
        let single_encl = r_bp.saturating_sub(min_span - 1);
        span_pairs.max(2.0 * usize_to_f64(single_encl))
    } else {
        usize_to_f64(r_bp.saturating_sub(min_span - 1)) * 2.0
    };

    let max_part = l_u.min(r_bp.saturating_sub(MIN_ANCHOR_BP));
    let part_pos = (max_part + 1).saturating_sub(unit_bp as usize);
    let lambda_part = 2.0 * usize_to_f64(part_pos);

    let lambda_airr = if profile.is_paired_end && l_u >= r_bp {
        let all_x = profile.expected_spanning_positions(r_bp + MIN_ANCHOR_BP);
        let excess_above_l = profile.expected_spanning_positions(min_span);
        2.0 * profile.gc_ratio * (all_x - excess_above_l).max(0.0)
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

fn combine_paired_irrs(
    frags: &ClassifiedFragments,
    alloc: &AllocatedIrrEvidence,
) -> (Vec<Vec<u8>>, Vec<u64>) {
    let has_expansion_anchor = !frags.anchored_irrs.is_empty()
        || frags.enclosing.len() < 2
        || frags.flanking_partials.iter().any(|p| p.overhang_bp >= 75)
        || !frags.spanning_pairs.is_empty();

    let mut map: BTreeMap<Vec<u8>, u64> = BTreeMap::new();
    if has_expansion_anchor {
        for (m, &c) in &frags.local_paired_irrs {
            *map.entry(m.clone()).or_insert(0) += u64::from(c);
        }
        for (m, &c) in &alloc.extra_counts {
            *map.entry(m.clone()).or_insert(0) += u64::from(c);
        }
    }
    let motifs: Vec<Vec<u8>> = map.keys().cloned().collect();
    let counts: Vec<u64> = motifs.iter().map(|m| map[m]).collect();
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
    irr_ctx: (&[Vec<u8>], f64, i64),
) -> GridPoint {
    let (b_i, c, len_bp) = state;
    let (motifs, eta, l_ref_i) = irr_ctx;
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
    let motif_mu_irr = motifs
        .iter()
        .map(|m| {
            if branch.matches_motif(m) && profile.is_paired_end {
                profile.gc_ratio * profile.rho * eta * profile.expected_excess_span(len_bp)
            } else {
                0.0
            }
        })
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
    let (mut motifs, mut pirr_counts) = combine_paired_irrs(frags, alloc);
    for b in branches {
        for cm in &b.canonical_motifs {
            if !motifs.contains(cm) {
                motifs.push(cm.clone());
                pirr_counts.push(0);
            }
        }
    }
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
                    (&motifs, eta, l_ref_i),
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

fn score_genotype_tuple(indices: &[usize], tbl: &ModelTables, profile: &SampleProfile) -> f64 {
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

    if indices.len() == 2 {
        let p1 = &tbl.points[indices[0]];
        let p2 = &tbl.points[indices[1]];
        let span_scale = (profile.insert_sd * 2.0).max(25.0);
        let center = profile.insert_mean - 2.0 * usize_to_f64(MIN_ANCHOR_BP);
        let w1 = ((f64::from(p1.len_bp) - center) / span_scale).clamp(0.0, 1.0);
        let w2 = ((f64::from(p2.len_bp) - center) / span_scale).clamp(0.0, 1.0);
        let diff = f64::from(p2.repcn) - f64::from(p1.repcn);
        let scale = f64::from(p1.repcn + p2.repcn).max(20.0);
        let sym = (1.0 - (diff / scale).powi(2)).max(0.0);
        ln_prob += 0.25 * w1 * w2 * sym;
    }
    ln_prob
}

struct PosteriorSummary {
    map_indices: Vec<usize>,
    order_marginals: Vec<BTreeMap<u32, f64>>,
    gq: u32,
}

fn solve_haploid(tbl: &ModelTables, profile: &SampleProfile) -> PosteriorSummary {
    let m = tbl.points.len();
    let scores: Vec<f64> = (0..m)
        .map(|i| score_genotype_tuple(&[i], tbl, profile))
        .collect();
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
        gq,
    }
}

fn solve_diploid(tbl: &ModelTables, profile: &SampleProfile) -> PosteriorSummary {
    let m = tbl.points.len();
    let mut pairs: Vec<(usize, usize, f64)> = Vec::with_capacity((m * (m + 1)) >> 1);
    let mut best_idx = 0_usize;
    for i in 0..m {
        for j in i..m {
            let s = score_genotype_tuple(&[i, j], tbl, profile);
            if pairs.is_empty() || s > pairs[best_idx].2 {
                best_idx = pairs.len();
            }
            pairs.push((i, j, s));
        }
    }
    let all_scores: Vec<f64> = pairs.iter().map(|x| x.2).collect();
    let lse = logsumexp(&all_scores);
    let mut marg1: BTreeMap<u32, f64> = BTreeMap::new();
    let mut marg2: BTreeMap<u32, f64> = BTreeMap::new();
    let mut exact_pair_prob = 0.0_f64;
    let (bi, bj, _) = pairs[best_idx];
    let map_c = (tbl.points[bi].repcn, tbl.points[bj].repcn);

    for &(i, j, s) in &pairs {
        let p = (s - lse).exp();
        let c1 = tbl.points[i].repcn;
        let c2 = tbl.points[j].repcn;
        *marg1.entry(c1).or_insert(0.0) += p;
        *marg2.entry(c2).or_insert(0.0) += p;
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
        gq,
    }
}

fn solve_triploid(tbl: &ModelTables, profile: &SampleProfile) -> PosteriorSummary {
    let single = solve_haploid(tbl, profile);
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
                let s = score_genotype_tuple(&[i, j, k], tbl, profile);
                if triples.is_empty() || s > triples[best_t].3 {
                    best_t = triples.len();
                }
                triples.push((i, j, k, s));
            }
        }
    }
    let lse = logsumexp(&triples.iter().map(|x| x.3).collect::<Vec<_>>());
    let mut margs = vec![BTreeMap::new(); 3];
    for &(i, j, k, s) in &triples {
        let p = (s - lse).exp();
        *margs[0].entry(tbl.points[i].repcn).or_insert(0.0) += p;
        *margs[1].entry(tbl.points[j].repcn).or_insert(0.0) += p;
        *margs[2].entry(tbl.points[k].repcn).or_insert(0.0) += p;
    }
    let (bi, bj, bk, bs) = triples[best_t];
    let map_p: f64 = (bs - lse).exp();
    let gq = f64_to_u32_clamped((-10.0 * (1.0 - map_p).clamp(1e-10, 1.0).log10()).round()).min(99);
    PosteriorSummary {
        map_indices: vec![bi, bj, bk],
        order_marginals: margs,
        gq,
    }
}

fn solve_by_ploidy(ploidy: usize, tbl: &ModelTables, profile: &SampleProfile) -> PosteriorSummary {
    match ploidy {
        1 => solve_haploid(tbl, profile),
        2 => solve_diploid(tbl, profile),
        _ => solve_triploid(tbl, profile),
    }
}

fn hpd_95_interval(marg: &BTreeMap<u32, f64>, point_est: u32) -> (u32, u32) {
    let entries: Vec<(u32, f64)> = marg.iter().map(|(&c, &p)| (c, p)).collect();
    if entries.is_empty() {
        return (point_est, point_est);
    }
    let mut with_width: Vec<(u32, f64, u32)> = Vec::with_capacity(entries.len());
    for (idx, &(c, p)) in entries.iter().enumerate() {
        let left_gap = if idx > 0 { c - entries[idx - 1].0 } else { 1 };
        let right_gap = if idx + 1 < entries.len() {
            entries[idx + 1].0 - c
        } else {
            left_gap
        };
        let half_w = left_gap.max(right_gap) >> 1;
        let density = p / f64::from(left_gap.min(right_gap).max(1));
        with_width.push((c, density, half_w));
    }
    let mut order: Vec<usize> = (0..entries.len()).collect();
    order.sort_by(|&a, &b| with_width[b].1.total_cmp(&with_width[a].1));

    let mut acc = 0.0_f64;
    let mut lo = point_est;
    let mut hi = point_est;
    for idx in order {
        let (c, _, hw) = with_width[idx];
        lo = lo.min(c.saturating_sub(hw));
        hi = hi.max(c.saturating_add(hw));
        acc += entries[idx].1;
        if acc >= 0.95 {
            break;
        }
    }
    (lo, hi)
}

fn add_neighborhood(set: &mut BTreeSet<u32>, center: u32, radius: u32, min_c: u32) {
    if center < min_c {
        return;
    }
    for d in center.saturating_sub(radius).max(min_c)..=(center + radius) {
        set.insert(d);
    }
}

fn refine_unit_sets(
    coarse_sets: &[Vec<u32>],
    branches: &[ActiveBranch],
    coarse_post: &PosteriorSummary,
    coarse_tbl: &ModelTables,
) -> Vec<Vec<u32>> {
    let mut refined: Vec<BTreeSet<u32>> = coarse_sets
        .iter()
        .map(|v| v.iter().copied().collect())
        .collect();
    for &idx in &coarse_post.map_indices {
        let pt = &coarse_tbl.points[idx];
        let min_c = branches[pt.branch_idx].min_counted_units;
        add_neighborhood(&mut refined[pt.branch_idx], pt.repcn, 15, min_c);
    }
    for marg in &coarse_post.order_marginals {
        for (&c, &p) in marg {
            if p < 0.01 {
                continue;
            }
            for (b_i, b) in branches.iter().enumerate() {
                add_neighborhood(&mut refined[b_i], c, 5, b.min_counted_units);
            }
        }
    }
    for set in &mut refined {
        if set.len() > 260 {
            let v: Vec<u32> = set.iter().copied().collect();
            *set = v.into_iter().step_by(2).collect();
        }
    }
    refined
        .into_iter()
        .map(|s| s.into_iter().collect())
        .collect()
}

/// Evaluates `FrameshiftIndex` on retained reads when `locus` has registered intra-unit variants.
pub(crate) fn evaluate_locus_frameshift(
    locus: &LocusSpec,
    reads: &[RawReadRecord],
    ploidy: usize,
    assay: AssayMode,
    pcr: PcrMode,
) -> Option<FrameshiftCall> {
    if locus.variants.is_empty() || ploidy == 0 {
        return None;
    }
    let fs_idx = FrameshiftIndex::compile(locus)?;
    let retained: Vec<&RawReadRecord> = reads
        .iter()
        .filter(|r| SampleProfile::should_retain_read(r, assay) && !r.is_supplementary())
        .collect();
    let has_both_strands =
        retained.iter().any(|r| r.is_reverse()) && retained.iter().any(|r| !r.is_reverse());
    let frags: Vec<FrameshiftFragment<'_>> = retained
        .iter()
        .map(|r| FrameshiftFragment {
            fragment_id: &r.qname,
            seq: &r.seq,
            quals: &r.qual,
            is_reverse: r.is_reverse(),
        })
        .collect();
    let cfg = FrameshiftConfig {
        is_pcr_amplified: pcr != PcrMode::PcrFree,
        require_strand_balance: has_both_strands,
        ..FrameshiftConfig::default()
    };
    fs_idx.call_frameshift(&frags, ploidy, &cfg)
}

fn detect_biallelic_ridge(
    ploidy: usize,
    post: &PosteriorSummary,
    fine_tbl: &ModelTables,
    profile: &SampleProfile,
) -> (bool, Option<BTreeMap<u32, f64>>) {
    let ridge_cut = (profile.insert_mean + 2.0 * profile.insert_sd
        - 2.0 * usize_to_f64(MIN_ANCHOR_BP))
    .max(profile.mean_read_len);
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
    let is_ridge = ploidy >= 2
        && (f64::from(min_map_bp) > ridge_cut
            || (profile.assay == AssayMode::Capture && f64::from(max_map_bp) > ridge_cut));
    let ridge_marg = if is_ridge && post.order_marginals.len() == 2 {
        let mut combined = BTreeMap::new();
        for marg in &post.order_marginals {
            for (&c, &p) in marg {
                *combined.entry(c).or_insert(0.0) += 0.5 * p;
            }
        }
        Some(combined)
    } else {
        None
    };
    (is_ridge, ridge_marg)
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
    let frags =
        reconcile_and_classify_short(job.reads, job.locus, job.ref_ctx, profile, &mut scratch);
    let branches = select_active_branches(job.locus, &frags);
    let (_, pirr_counts_all) = combine_paired_irrs(&frags, alloc);
    let total_pirr: u64 = pirr_counts_all.iter().sum();
    let ref_bp = job.locus.ref_len_bp();

    let coarse_sets: Vec<Vec<u32>> = branches
        .iter()
        .map(|b| {
            let pirr_f = f64::from(u32::try_from(total_pirr).unwrap_or(u32::MAX));
            build_unit_grid(b, &frags, profile, pirr_f, ref_bp)
        })
        .collect();
    let coarse_tbl = build_model_tables(&coarse_sets, &branches, &frags, profile, (alloc, ref_bp));
    let coarse_post = solve_by_ploidy(job.ploidy, &coarse_tbl, profile);

    let fine_sets = refine_unit_sets(&coarse_sets, &branches, &coarse_post, &coarse_tbl);
    let fine_tbl = build_model_tables(&fine_sets, &branches, &frags, profile, (alloc, ref_bp));
    let post = solve_by_ploidy(job.ploidy, &fine_tbl, profile);
    let (biallelic_ridge, ridge_marg) =
        detect_biallelic_ridge(job.ploidy, &post, &fine_tbl, profile);

    let mut alleles = Vec::with_capacity(job.ploidy);
    for (slot, &g_idx) in post.map_indices.iter().enumerate() {
        let pt = &fine_tbl.points[g_idx];
        let marg = ridge_marg.as_ref().unwrap_or(&post.order_marginals[slot]);
        let ci = hpd_95_interval(marg, pt.repcn);
        alleles.push(materialize_short_allele(
            job.locus,
            &branches[pt.branch_idx],
            (pt.repcn, ci),
            &frags,
            &mut scratch,
        ));
    }
    sort_coupled_alleles(&mut alleles);

    let fs =
        evaluate_locus_frameshift(job.locus, job.reads, job.ploidy, profile.assay, profile.pcr);
    let counts = EvidenceCounts {
        enclosing: u32::try_from(frags.enclosing.len()).unwrap_or(u32::MAX),
        spanning_pairs: u32::try_from(frags.spanning_pairs.len()).unwrap_or(u32::MAX),
        flanking_partial: u32::try_from(frags.flanking_partials.len()).unwrap_or(u32::MAX),
        anchored_irr: u32::try_from(frags.anchored_irrs.len()).unwrap_or(u32::MAX),
        paired_irr: u32::try_from(total_pirr).unwrap_or(u32::MAX),
        censored_long: 0,
    };
    job.finish_call(alleles, (post.gq, biallelic_ridge), fs, counts)
}
