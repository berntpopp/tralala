//! Exact Gamma-Poisson marked point-process short-read genotyper (`Opus C1, C2, C3, I3, M1-M3`).

use std::collections::BTreeMap;

use crate::automaton::DecompScratch;
use crate::catalog::LocusSpec;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::flank_span::confirmed_lengths;
use crate::genotype::fragment::{
    ClassifiedFragments, EnclosingFrag, FlankingPartialFrag, reconcile_and_classify_short_capped,
    scale_ultra_deep_cn_inputs,
};
use crate::genotype::ln_product::ln_irr_count;
use crate::genotype::params::ShortModelParams;
use crate::genotype::pass_gq::TailLengths;
use crate::genotype::posterior::{Posterior as PosteriorSummary, solve_tuples};
use crate::genotype::segment_states::write_state_allele;
use crate::genotype::short_allele::materialize_short_allele;
use crate::genotype::short_grid::{
    ActiveBranch, hpd_95_interval, mark_kmer_branches, select_active_branches,
};
use crate::genotype::short_rates::far_flank_bounds_above;
#[cfg(test)]
use crate::genotype::short_rates::{
    flanking_partial_point_rate, integrated_local_rate, spanning_far_weight, spanning_point_rate,
};
use crate::genotype::types::{AssayMode, CalledAllele, LocusCall, LocusJob, sort_coupled_alleles};
use crate::genotype::{mc_split, motif_tally, no_reads};
use crate::num::{f64_to_u32_clamped, u32_to_f64, usize_to_f64};
use crate::repeat_mut::evaluate_short_locus_mut;

/// Allocated external `PairedIrr` counts and capture efficiency for one locus (`Opus C5, M3`).
#[derive(Debug, Clone, Default)]
pub(crate) struct AllocatedIrrEvidence {
    pub(crate) extra_counts: BTreeMap<Vec<u8>, u32>,
    pub(crate) capture_efficiency: f64,
}

impl AllocatedIrrEvidence {
    /// The capture efficiency; unset (`0`) counts every pair.
    pub(super) fn eta(&self) -> f64 {
        let set = self.capture_efficiency > 0.0;
        if set { self.capture_efficiency } else { 1.0 }
    }
}

fn score_genotype_tuple(indices: &[usize], tbl: &ModelTables) -> f64 {
    let p = &tbl.params;
    let mut ln_prior = 0.0_f64;
    for idx in indices {
        ln_prior += p.branch_prior_weight * tbl.points[*idx].ln_prior;
    }
    let (s, first_airr) = short_lower_bound::tuple_irr_scale(indices, tbl);
    let mut ln_prob = short_lower_bound::add_frag_log_prob(ln_prior, indices, tbl, (s, first_airr));

    let total_lambda: f64 = if first_airr == usize::MAX {
        indices.iter().map(|&g_i| tbl.points[g_i].big_lambda).sum()
    } else {
        indices
            .iter()
            .map(|&g_i| (s - 1.0).mul_add(tbl.points[g_i].irr_lambda, tbl.points[g_i].big_lambda))
            .sum()
    };
    let phi = p.gamma_poisson_phi;
    let inv_phi = 1.0 / phi;
    let n_loc_f = usize_to_f64(tbl.n_local);
    ln_prob -= (n_loc_f + inv_phi) * (1.0 + phi * total_lambda).ln();

    for (m_i, &k_irr) in tbl.pirr_counts.iter().enumerate() {
        let mut mu_m = p.irr_background_mean;
        for &g_i in indices {
            mu_m = s.mul_add(tbl.points[g_i].motif_mu_irr[m_i], mu_m);
        }
        if k_irr > 0 || mu_m > p.irr_background_mean + 1e-6 {
            ln_prob += ln_irr_count(k_irr, mu_m, phi);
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
    let map_bp = || {
        post.map_indices
            .iter()
            .map(|&idx| fine_tbl.points[idx].len_bp)
    };
    let (min_map_bp, max_map_bp) = (map_bp().min().unwrap_or(0), map_bp().max().unwrap_or(0));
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
/// Per MAP allele on a branch of one unit length, the length its reads and their flanks agree on
/// ([`confirmed_lengths`]).
fn own_lengths(
    (post, tbl): (&PosteriorSummary, &ModelTables),
    branches: &[ActiveBranch],
    frags: &ClassifiedFragments,
    p: &ShortModelParams,
) -> Vec<Option<u32>> {
    let called: Vec<(usize, u32)> = (post.map_indices.iter())
        .map(|&i| {
            let pt = &tbl.points[i];
            let b = &branches[pt.branch_idx];
            let one_unit = b.branch_idx.filter(|_| !b.has_mixed_unit_lengths());
            (one_unit.unwrap_or(usize::MAX), pt.repcn)
        })
        .collect();
    let votes = |(b_idx, units)| {
        let at = |e: &&EnclosingFrag| {
            let d = e.branch_decomps.get(b_idx).copied().flatten();
            d.is_some_and(|(c, _)| c == units)
        };
        (frags.enclosing.iter().filter(at))
            .filter_map(|e| e.flank_span_bp)
            .collect()
    };
    confirmed_lengths(&called, votes, &p.mc_split)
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
    let own_bp = own_lengths((post, fine_tbl), branches, frags, &cn_prof.short_model);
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
        // The reads' own length, when it is no whole number of units.
        if let Some(bp) = own_bp[slot]
            .filter(|bp| !keyed && (1..branch.unit_bp).contains(&bp.abs_diff(allele.allele_bp)))
        {
            let at = (c, ci, Some((bp, 0)));
            let own = materialize_short_allele(locus, branch, at, fp, scratch);
            if own.alt_seq.is_some() && own.allele_bp == bp {
                allele = own;
            }
        }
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

/// Caps the call's `GQ` by [`segment_supra_gq`], then the `pass_gq` short-read caps and flags.
fn final_gq(
    call: &mut LocusCall,
    (post, tbl): (&PosteriorSummary, &ModelTables),
    frags: &ClassifiedFragments,
    prof: &SampleProfile,
) {
    call.gq = call.gq.min(segment_supra_gq(post, tbl).unwrap_or(u32::MAX));
    prof.short_model
        .pass_gq
        .short_caps(call, prof, (frags, &TailLengths::open(frags)));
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
    // A no-call has no allele these could describe.
    if !call.alleles.is_empty() {
        call.sum_repcn_ci = ridge.sum_repcn_ci;
        call.both_alleles_ge = ridge.both_alleles_ge;
        call.capture_lower_bound = ridge.capture_lb;
    }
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

#[path = "short_tables.rs"]
mod short_tables;
use short_tables::{GridPoint, ModelTables, SegStates, build_model_tables, combine_paired_irrs};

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
