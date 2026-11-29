//! Exact Gamma-Poisson marked point-process short-read genotyper (`Opus C1, C2, C3, I3, M1-M3`).

use std::collections::BTreeMap;

use crate::automaton::DecompScratch;
use crate::catalog::LocusSpec;
use crate::genotype::branch_calib::mixed_unit_calibrated;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::{
    ClassifiedFragments, FlankingPartialFrag, reconcile_and_classify_short_capped,
    scale_ultra_deep_cn_inputs,
};
use crate::genotype::gc_dropout::{IrrDropout, irr_dropout};
use crate::genotype::params::ShortModelParams;
use crate::genotype::posterior::{Posterior as PosteriorSummary, solve_tuples};
use crate::genotype::segment_states::{enclosing_factor, write_state_allele};
use crate::genotype::short_allele::materialize_short_allele;
use crate::genotype::short_grid::{
    ActiveBranch, group_irr_buckets, hpd_95_interval, mark_kmer_branches, select_active_branches,
};
use crate::genotype::short_joint::{BpKernel, joint_states};
use crate::genotype::short_rates::{
    anchored_irr_point_rate, enclosing_point_rate, expected_anchored_irrs, far_flank_bounds_above,
    flanking_partial_point_rate, frd_background_rate, grid_count, integrated_local_rate,
    partial_total_bound, spanning_far_weight, spanning_point_rate, stutter_weight,
};
use crate::genotype::tail_anchor::partial_state_factor;
use crate::genotype::types::{AssayMode, CalledAllele, LocusCall, LocusJob, sort_coupled_alleles};
use crate::genotype::uncounted_states::run_factors;
use crate::genotype::{mc_split, motif_tally, no_reads};
use crate::num::{f64_to_u32_clamped, ln_neg_binomial_pmf, u32_to_f64, usize_to_f64};
use crate::repeat_mut::evaluate_short_locus_mut;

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
    /// The anchored-`IRR` share of `big_lambda` (`gc_dropout` scales it).
    irr_lambda: f64,
    frag_rates: Vec<f64>,
    motif_mu_irr: Vec<f64>,
    /// Per-grammar-segment counts of a motif-switch state (`segment_states`), else 1-D.
    segments: Option<Vec<u32>>,
    /// On a branch with joint `(count, bp)` states (`short_joint`): `len_bp` is part of the state.
    joint: bool,
}

struct ModelTables {
    points: Vec<GridPoint>,
    frd_rates: Vec<f64>,
    pirr_counts: Vec<u64>,
    n_local: usize,
    dropout: Option<IrrDropout>,
    params: ShortModelParams,
    read_len: f64,
    /// `depth_temper` power `min(1, n0 / n)` of the likelihood (`None`: untempered).
    temper: Option<f64>,
}

/// Paired `IRR`s come only from the sample-wide pool allocation: local pure pairs carry no
/// locus information and were pooled by `deconvolve_global_irr_pool` (issue #25).
fn combine_paired_irrs(alloc: &AllocatedIrrEvidence) -> (Vec<Vec<u8>>, Vec<u64>) {
    let motifs: Vec<Vec<u8>> = alloc.extra_counts.keys().cloned().collect();
    let counts: Vec<u64> = alloc.extra_counts.values().map(|&c| u64::from(c)).collect();
    (motifs, counts)
}

fn build_frd_vector(frags: &ClassifiedFragments, profile: &SampleProfile) -> Vec<f64> {
    let enclosing_scale = profile.short_model.enclosing_mismap_scale;
    let mut frd_rates = Vec::with_capacity(frags.local_count());
    for e in &frags.enclosing {
        frd_rates.push(frd_background_rate(e.mapq, profile) * enclosing_scale);
    }
    for s in &frags.spanning_pairs {
        frd_rates.push(frd_background_rate(s.mapq, profile));
    }
    for p in &frags.flanking_partials {
        frd_rates.push(frd_background_rate(p.mapq, profile));
    }
    for a in &frags.anchored_irrs {
        frd_rates.push(frd_background_rate(a.anchor_mapq, profile));
    }
    frd_rates
}

/// Per-fragment rates of one grid point, in `build_frd_vector` order. A segment-vector point
/// scales enclosing and partial reads by their per-segment stutter fit.
fn point_frag_rates(
    (c, len_bp, seg, joint): (u32, u32, Option<&[u32]>, bool),
    branch: &ActiveBranch,
    frags: &ClassifiedFragments,
    profile: &SampleProfile,
    l_ref_i: i64,
) -> Vec<f64> {
    let p = &profile.short_model;
    let stutter = |o: u32, t: u32| stutter_weight(o, t, 0, profile.pcr, p);
    let b_idx = branch.branch_idx.unwrap_or(usize::MAX);
    // A mixed unit-length 1-D state scores its reads' bp too (`short_joint`), once its `len_bp`
    // comes from reads.
    let on = seg.is_none() && (joint || mixed_unit_calibrated(branch, frags));
    let kernel = on.then(|| BpKernel::new(branch, p)).flatten();
    // Run branches score runs and counted repeat (`run_factors`), not the per-segment factors.
    let runs = run_factors(branch, (c, seg), &stutter);
    let seg = seg.filter(|_| runs.is_none());
    let run_f = |i: usize, enc: bool| {
        let v = runs.as_ref().map(|r| if enc { &r.0 } else { &r.1 });
        v.and_then(|v| v.get(i)).copied().unwrap_or(1.0)
    };
    let s0 = stutter_weight(c, c, branch.min_counted_units, profile.pcr, p);
    let bp_fit = |e: &crate::genotype::fragment::EnclosingFrag| {
        let (Some(kn), Some((o, _))) = (&kernel, e.branch_decomps.get(b_idx).copied().flatten())
        else {
            return 1.0;
        };
        let bp = i64::try_from(e.repeat_seq.len()).unwrap_or(i64::MAX);
        kn.fit(i64::from(o) - i64::from(c), bp - i64::from(len_bp), s0)
    };
    let mut frag_rates = Vec::with_capacity(frags.local_count());
    for (i, e) in frags.enclosing.iter().enumerate() {
        // A voting read's stutter is the per-segment product: replace the total's, not add to it.
        let total = |(o, _): (u32, f64)| {
            let o = grid_count(e, o, branch);
            stutter_weight(o, c, branch.min_counted_units, profile.pcr, p)
        };
        let f = seg
            .and_then(|s| enclosing_factor(e, (b_idx, s), &stutter, p))
            .zip(e.branch_decomps.get(b_idx).copied().flatten())
            .map_or(1.0, |(k, d)| k / total(d).max(f64::MIN_POSITIVE));
        let rate = enclosing_point_rate(e, (c, len_bp), branch, profile, l_ref_i);
        frag_rates.push(rate * f * bp_fit(e) * run_f(i, true));
    }
    for s in &frags.spanning_pairs {
        let far = spanning_far_weight(s, len_bp, branch, p);
        let geom = (len_bp, branch.unit_bp, far);
        frag_rates.push(spanning_point_rate(s, geom, profile, l_ref_i));
    }
    for (i, f) in frags.flanking_partials.iter().enumerate() {
        let k = run_f(i, false)
            * seg.map_or(1.0, |s| {
                let total = partial_total_bound(f, (c, len_bp), branch, p);
                partial_state_factor(f, (&branch.branch_id, s, total), &stutter, p)
            });
        frag_rates.push(flanking_partial_point_rate(f, (c, len_bp), branch, profile) * k);
    }
    for a in &frags.anchored_irrs {
        frag_rates.push(anchored_irr_point_rate(a, (c, len_bp), branch, profile));
    }
    frag_rates
}

/// `(branch index, count, length bp, segment vector)` of one grid point.
type GridState = (usize, u32, u32, Option<Vec<u32>>);

fn build_single_grid_point(
    (state, joint): (GridState, bool),
    branch: &ActiveBranch,
    frags: &ClassifiedFragments,
    profile: &SampleProfile,
    irr_ctx: (&[u64], f64, i64),
) -> GridPoint {
    let (b_i, c, len_bp, segments) = state;
    let (bucket_masks, eta, l_ref_i) = irr_ctx;
    let frag_rates = point_frag_rates(
        (c, len_bp, segments.as_deref(), joint),
        branch,
        frags,
        profile,
        l_ref_i,
    );
    let bit = if b_i < 63 { 1_u64 << b_i } else { 0 };
    let k_match = bucket_masks.iter().filter(|&&mk| (mk & bit) != 0).count();
    let per_bucket = if k_match > 0 {
        profile.gc_ratio
            * profile.rho
            * profile.dup_scale
            * eta
            * profile.pure_pair_positions(len_bp)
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
        irr_lambda: expected_anchored_irrs(len_bp, profile),
        frag_rates,
        motif_mu_irr,
        segments,
        joint,
    }
}

/// `(total, segment vector, length bp)` states of an eligible branch, `None` for 1-D.
type SegStates = Option<Vec<SegState>>;
type SegState = (u32, Vec<u32>, u32);
/// `(count, segment vector, length bp)` of a grid point.
type PointState = (u32, Option<Vec<u32>>, u32);

/// A branch's `(count, segment vector, length bp)` states: its segment vectors, else the 1-D
/// grid `totals` plus any joint `(count, bp)` states (`short_joint`; flag: the branch has them).
fn branch_states(
    branch: &ActiveBranch,
    (totals, seg): (&[u32], Option<&[SegState]>),
    frags: &ClassifiedFragments,
    p: &ShortModelParams,
) -> (Vec<PointState>, bool) {
    if let Some(v) = seg {
        let states = v.iter().map(|(c, s, len)| (*c, Some(s.clone()), *len));
        return (states.collect(), false);
    }
    let (joint, phantom) = joint_states(branch, frags, p);
    let one_d = |&c: &u32| branch.len_bp(c).map(|len| (c, None, len));
    let real = |c: &&u32| !phantom.contains(c);
    let mut states: Vec<_> = totals.iter().filter(real).filter_map(one_d).collect();
    for &(c, len) in &joint {
        if !states.iter().any(|s| s.0 == c && s.2 == len) {
            states.push((c, None, len));
        }
    }
    (states, !joint.is_empty())
}

/// `seg_states`: per-branch segment-vector states replacing the 1-D totals (fine pass).
fn build_model_tables(
    branches: &[ActiveBranch],
    (unit_sets, seg_states): (&[Vec<u32>], Option<&[SegStates]>),
    frags: &ClassifiedFragments,
    profile: &SampleProfile,
    irr_env: (&AllocatedIrrEvidence, u64),
) -> ModelTables {
    let (alloc, locus_ref_bp) = irr_env;
    let (obs_motifs, obs_counts) = combine_paired_irrs(alloc);
    let (bucket_masks, pirr_counts) = group_irr_buckets(branches, &obs_motifs, &obs_counts);
    let frd_rates = build_frd_vector(frags, profile);
    let l_ref_i = i64::try_from(locus_ref_bp).unwrap_or(0);
    let eta = if alloc.capture_efficiency > 0.0 {
        alloc.capture_efficiency
    } else {
        1.0
    };
    let mut points = Vec::new();
    for (b_i, branch) in branches.iter().enumerate() {
        let seg = seg_states
            .and_then(|t| t.get(b_i))
            .and_then(Option::as_deref);
        let p = &profile.short_model;
        let (states, joint) = branch_states(branch, (&unit_sets[b_i], seg), frags, p);
        for (c, seg, len_bp) in states {
            points.push(build_single_grid_point(
                ((b_i, c, len_bp, seg), joint),
                branch,
                frags,
                profile,
                (&bucket_masks, eta, l_ref_i),
            ));
        }
    }
    points.sort_by_key(|p| (p.repcn, p.len_bp, p.branch_idx));
    let dropout = irr_dropout(frags, &pirr_counts, profile);
    let mut tbl = ModelTables {
        points,
        frd_rates,
        pirr_counts,
        n_local: frags.local_count(),
        dropout,
        params: profile.short_model,
        read_len: profile.mean_read_len,
        temper: None,
    };
    tbl.temper = (profile.depth_tempered).map(|t| t.class_weight(tbl.temper_reads()));
    let rates = (tbl.points.iter()).map(|pt| (pt.repcn, pt.frag_rates.as_slice()));
    (profile.short_model.read_guard).floor_enclosing(
        &mut tbl.frd_rates,
        frags.enclosing.len(),
        &rates,
    );
    tbl
}

impl ModelTables {
    /// Reads the `depth_temper` power counts: local fragments and pooled `IRR` pairs, whose
    /// negative-binomial terms it tempers too.
    fn temper_reads(&self) -> usize {
        let pooled = usize::try_from(self.pirr_counts.iter().sum::<u64>()).unwrap_or(usize::MAX);
        self.n_local.saturating_add(pooled)
    }
}

fn score_genotype_tuple(indices: &[usize], tbl: &ModelTables) -> f64 {
    let p = &tbl.params;
    let inv_p = 1.0 / usize_to_f64(indices.len().max(1));
    let mut ln_prior = 0.0_f64;
    for idx in indices {
        ln_prior += p.branch_prior_weight * tbl.points[*idx].ln_prior;
    }
    let mut ln_prob = ln_prior;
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
    // A power likelihood: the prior stays, the reads count for `n0` (`depth_temper`).
    tbl.temper
        .map_or(ln_prob, |t| t.mul_add(ln_prob - ln_prior, ln_prior))
}

/// `groups[b]`: the first branch with branch `b`'s motif set. In-repeat reads only see motifs,
/// so classes alike in motifs (`RFC1` reference vs `AAAAG_exp`) share one class mass (#26).
fn solve_by_ploidy(ploidy: usize, tbl: &ModelTables, groups: &[usize]) -> PosteriorSummary {
    solve_tuples(
        tbl.points.len(),
        (ploidy, tbl.params.triploid_top_k),
        |idx| score_genotype_tuple(idx, tbl),
        (
            |i| tbl.points[i].repcn,
            |i| {
                let b = tbl.points[i].branch_idx;
                groups.get(b).copied().unwrap_or(b)
            },
            // #18: a supra-read allele's GQ counts tuples within a fraction of its size.
            |i| {
                let pt = &tbl.points[i];
                let frac = tbl.params.gq_size_tolerance_frac;
                let key = if pt.joint { pt.len_bp } else { 0 };
                if f64::from(pt.len_bp) > tbl.read_len {
                    (
                        f64_to_u32_clamped((frac * f64::from(pt.repcn)).floor()),
                        key,
                    )
                } else {
                    (0, key)
                }
            },
        ),
    )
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
    (profile, unbridged): (&SampleProfile, bool),
) -> RidgeSummary {
    let span_lim = if unbridged {
        profile.insert_mean
    } else {
        (profile.insert_mean + 2.0 * profile.insert_sd)
            .min(usize_to_f64(profile.max_insert).max(profile.mean_read_len))
    };
    let anchor_bp = usize_to_f64(profile.short_model.min_anchor_bp);
    let ridge_cut = (span_lim - 2.0 * anchor_bp).max(profile.mean_read_len);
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
    let both_supra = f64::from(min_map_bp) > ridge_cut
        || short_lower_bound::shorter_median_past(post, fine_tbl, branches, ridge_cut);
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

/// Runs the exact Gamma-Poisson short-read genotyper for `ploidy` in `0..=3`.
/// Reported count and CI for one allele slot: the posterior median of its marginal. Partials
/// ending inside an allele that fits a read with both anchors only bound it from below, which puts the MAP on
/// the longest observed overhang, so such alleles came out short (FMR1 44 called 43). Only het
/// MAP calls (the slots are order statistics, whose medians drift apart on a diffuse
/// homozygote), never past the neighbouring slots, never on the sum ridge.
fn reported_repcn(
    (post, tbl): (&PosteriorSummary, &ModelTables),
    slot: usize,
    (branch, partials): (&ActiveBranch, &[FlankingPartialFrag]),
    ridge: &RidgeSummary,
    (p, read_len): (&ShortModelParams, f64),
) -> (u32, (u32, u32)) {
    let map_cs: Vec<u32> = post
        .map_indices
        .iter()
        .map(|&i| tbl.points[i].repcn)
        .collect();
    let pt = &tbl.points[post.map_indices[slot]];
    let (map_c, (lo, hi)) = (pt.repcn, ridge.allele_cis[slot]);
    // A tail that reads into the far flank at the MAP bounds the allele from above: no median.
    let bound = (pt.len_bp, p.far_flank_bound_min_llr);
    let eligible = !ridge.is_ridge
        && map_cs.iter().any(|&c| c != map_c)
        && f64::from(pt.len_bp) + 2.0 * usize_to_f64(p.min_anchor_bp) <= read_len
        && !far_flank_bounds_above(partials, branch, bound);
    // Only a one-sided posterior is the lower-bound regime: mass below the MAP means the reads
    // also bound the allele from above, and the median overshot (R10: FMR1 41 -> 42, OPDM1 42 -> 43;
    // below-MAP mass .17 / .14 vs .08 / .04 where it fixed FMR1 / FECD3).
    // A near-flat posterior (MAP mass .13, NIID native) lets the median drift 3 units; the
    // fixes had MAP mass .29 / .30.
    let one_sided = |m: &BTreeMap<u32, f64>| {
        m.range(..map_c).map(|(_, &q)| q).sum::<f64>() < p.median_max_below_mass
            && m.get(&map_c).is_some_and(|&q| q >= p.median_min_map_mass)
    };
    let Some(marg) = post
        .order_marginals
        .get(slot)
        .filter(|m| eligible && one_sided(m))
    else {
        return (map_c, (lo, hi));
    };
    let below = map_cs
        .iter()
        .filter(|&&c| c < map_c)
        .max()
        .copied()
        .unwrap_or(0);
    let above = map_cs
        .iter()
        .filter(|&&c| c > map_c)
        .min()
        .copied()
        .unwrap_or(u32::MAX);
    let half = 0.5 * marg.values().sum::<f64>();
    let mut acc = 0.0;
    let median = marg.iter().find_map(|(&c, &p)| {
        acc += p;
        (acc >= half).then_some(c)
    });
    let c = median
        .filter(|&c| c > below && c < above && branch.len_bp(c).is_some())
        .unwrap_or(map_c);
    (c, (lo.min(c), hi.max(c)))
}
/// The posterior's MAP alleles with their reported counts, sequence and `MC`.
fn map_alleles(
    locus: &LocusSpec,
    (post, fine_tbl): (&PosteriorSummary, &ModelTables),
    (branches, frags, ridge): (&[ActiveBranch], &ClassifiedFragments, &RidgeSummary),
    cn_prof: &SampleProfile,
    scratch: &mut DecompScratch,
) -> Vec<CalledAllele> {
    let (mut alleles, partials) = (Vec::new(), &frags.flanking_partials);
    let mut keys = Vec::new();
    for (slot, &g_idx) in post.map_indices.iter().enumerate() {
        let pt = &fine_tbl.points[g_idx];
        let branch = &branches[pt.branch_idx];
        let model = (&cn_prof.short_model, cn_prof.mean_read_len);
        let (c, ci) = reported_repcn((post, fine_tbl), slot, (branch, partials), ridge, model);
        // A motif-switch segment vector is a length too: an equal total of another vector is
        // another allele (`DM2`). Uncounted-run states keep the count's consensus: one read of
        // a run one unit longer can carry a run state (`RUNX2` polyQ).
        let keyed = pt.joint || (pt.segments.is_some() && branch.runs.is_empty());
        let w = (keyed && c == pt.repcn).then_some((pt.len_bp, model.0.joint_bp_merge));
        let fp = (frags, model.0);
        let mut allele = materialize_short_allele(locus, branch, (c, ci, w), fp, scratch);
        let state = (pt.segments.as_deref(), pt.len_bp);
        write_state_allele(&mut allele, locus, branch, state);
        // A supra-read allele has no sequence; its class is known when the evidence is (#26).
        let mass = post.class_mass.get(slot).copied().unwrap_or(0.0);
        allele.class_resolved |= mass >= cn_prof.short_model.class_resolved_min_mass;
        alleles.push(allele);
        keys.push(keyed);
    }
    let p = &cn_prof.short_model;
    motif_tally::apply_partial_tallies(&mut alleles, &keys, locus, frags, p);
    mc_split::split_equal_length_seq(&mut alleles, locus, frags, &p.mc_split, scratch);
    mc_split::split_equal_length_mc(&mut alleles, locus, frags, &p.mc_split, scratch);
    alleles
}

pub(crate) fn genotype_short_locus(
    job: &LocusJob<'_>,
    profile: &SampleProfile,
    alloc: &AllocatedIrrEvidence,
    pre: Option<(ClassifiedFragments, f64)>,
) -> LocusCall {
    genotype_short_locus_windowed(job, profile, alloc, pre).0
}

/// The exact `GQ` of a MAP tuple holding a supra-read per-segment state, else `None`. Its count
/// claims each segment, so a neighbour in #18's size window is another call (RUNX2 38/51 called
/// 38/53 on 39% of the mass, SCA17 29/50 as 29/51 on 67%: both `GQ` 50 in the window).
fn segment_supra_gq(post: &PosteriorSummary, tbl: &ModelTables) -> Option<u32> {
    let supra = |&i: &usize| {
        let pt = tbl.points.get(i);
        pt.is_some_and(|p| p.segments.is_some() && f64::from(p.len_bp) > tbl.read_len)
    };
    post.map_indices.iter().any(supra).then_some(post.gq_exact)
}

/// Caps the call's `GQ` by [`segment_supra_gq`], the thin +-1-unit het cap (ws-9d) and #84's.
fn final_gq(
    call: &mut LocusCall,
    (post, tbl): (&PosteriorSummary, &ModelTables),
    frags: &ClassifiedFragments,
    prof: &SampleProfile,
) {
    call.gq = call.gq.min(segment_supra_gq(post, tbl).unwrap_or(u32::MAX));
    let units: Vec<u32> = (frags.enclosing.iter())
        .map(|e| e.best_decomp.repcn)
        .collect();
    let pg = prof.short_model.pass_gq;
    pg.cap_thin_pm1(call, &units);
    pg.cap_unenclosable(call, prof, frags);
}

/// [`genotype_short_locus`] and the call's #18 size-window `GQ` (before [`segment_supra_gq`]),
/// which `compound_split` takes as the pairing confidence of the whole call.
pub(crate) fn genotype_short_locus_windowed(
    job: &LocusJob<'_>,
    profile: &SampleProfile,
    alloc: &AllocatedIrrEvidence,
    pre: Option<(ClassifiedFragments, f64)>,
) -> (LocusCall, u32) {
    if job.ploidy == 0 {
        return (job.empty_call(), 0);
    }
    let (reads, locus, ref_ctx) = (job.reads, job.locus, job.ref_ctx);
    // A consensus keeps the reference tract's edge partial unit (`(GT)21 G`, #99 as #96).
    let tract = (ref_ctx.ref_bases.get(usize::from(ref_ctx.has_pad_base)..)).unwrap_or(&[]);
    let mut scratch = DecompScratch::new().with_edge_template(tract);
    let (mut frags, thin_ratio) = pre.unwrap_or_else(|| {
        reconcile_and_classify_short_capped(reads, locus, ref_ctx, profile, &mut scratch)
    });
    let (cn_prof, cn_alloc) = scale_ultra_deep_cn_inputs(profile, alloc, thin_ratio);
    let mut branches = select_active_branches(job.locus, &frags, &profile.short_model);
    super::opt_in::drop_unshown(&mut branches, (locus, &frags, &cn_alloc), profile);
    super::opt_in::mark_class_partials(&mut frags, &branches, locus, &profile.short_model);
    mark_kmer_branches(&mut frags, &branches, &profile.short_model);
    let (_, pirr_counts_all) = combine_paired_irrs(&cn_alloc);
    let total_pirr: u64 = pirr_counts_all.iter().sum();
    let (fine_tbl, post, open_bp, ridge, voted) = short_class_guard::solve_guarded(
        (job.ploidy, job.locus),
        (&branches, &frags),
        &cn_prof,
        (&cn_alloc, job.locus.ref_len_bp(), total_pirr),
    );
    let evidence = (branches.as_slice(), &frags, &ridge);
    let mut alleles = map_alleles(locus, (&post, &fine_tbl), evidence, &cn_prof, &mut scratch);
    sort_coupled_alleles(&mut alleles);
    let ctx = (post.map_indices.as_slice(), post.gq, ridge.is_ridge, locus);
    let (gq, mosaic) = short_mosaic::apply_mosaic(&mut alleles, ctx, &fine_tbl);
    let lb = (open_bp, ridge.capture_lb);
    let (gq, open_bp) = no_reads::drop_unenclosed_call(&cn_prof, &frags, lb, (&mut alleles, gq));
    let mode = (profile.assay, profile.pcr, &profile.short_model);
    let rmut = evaluate_short_locus_mut(job, &alleles, mode);
    let qual = (gq, ridge.is_ridge);
    let (mut alleles, qual) = no_reads::gate(&cn_prof, (&frags, total_pirr, job), (alleles, qual));
    let tied = (cn_prof.short_model.paralog_tie).unresolve(&mut alleles, locus, &frags);
    let mut call = job.finish_call(alleles, qual, rmut, frags.to_evidence_counts(total_pirr));
    call.str_flags
        .extend(tied.then(|| super::paralog_tie::PARALOG_UNRESOLVED_FLAG.to_owned()));
    let advisory =
        short_class_guard::partial_class_flags(&call.alleles, voted.as_deref(), (&branches, locus));
    call.str_flags.extend(advisory);
    short_mosaic::write_mosaic(&mut call, mosaic, (locus, &branches));
    call.sum_repcn_ci = ridge.sum_repcn_ci;
    call.both_alleles_ge = ridge.both_alleles_ge;
    call.capture_lower_bound = ridge.capture_lb;
    no_reads::flag_low_support(&mut call, (post.gq_exact, total_pirr), &frags);
    no_reads::flag_thin_evidence(&mut call);
    super::pool_only::capture_not_assessable(&mut call, &cn_prof, (total_pirr, job, &frags));
    short_lower_bound::mark_lower_bound(&mut call, open_bp, &cn_prof);
    super::satellite::flag_call(&mut call, &frags, &cn_prof);
    super::pool_only::flag_call(&mut call, (locus, &cn_alloc), &cn_prof);
    super::read_evidence::short(&mut call, (&frags, &cn_alloc, job), profile);
    let window = call.gq;
    final_gq(&mut call, (&post, &fine_tbl), &frags, &cn_prof);
    (call, window)
}

#[path = "short_lower_bound.rs"]
mod short_lower_bound;

#[path = "short_class_guard.rs"]
mod short_class_guard;
pub use short_class_guard::PARTIAL_CLASS_FLAG;
pub(crate) use short_class_guard::partial_class_meta;
#[path = "short_two_stage.rs"]
mod short_two_stage;
use short_two_stage::solve_two_stage_posterior;
#[path = "short_mosaic.rs"]
mod short_mosaic;

#[cfg(test)]
#[path = "short_tests.rs"]
mod tests;
