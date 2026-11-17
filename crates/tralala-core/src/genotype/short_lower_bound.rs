//! `WS-3T` lower-bound alleles at an unfitted motif `GC` ([`crate::genotype::gc_dropout`]).

use super::{AllocatedIrrEvidence, ModelTables, PosteriorSummary, solve_two_stage_posterior};
use crate::catalog::LocusSpec;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::gc_dropout::GcDropoutParams;
use crate::genotype::short_grid::ActiveBranch;
use crate::genotype::types::LocusCall;
use crate::num::f64_to_u32_clamped;

/// `(scale, first anchored-IRR fragment)` of a tuple's in-repeat rates: `1` unless the locus
/// profiles its in-repeat efficiency.
pub(super) fn tuple_irr_scale(indices: &[usize], tbl: &ModelTables) -> (f64, usize) {
    let Some(d) = tbl.dropout.filter(|d| d.active) else {
        return (1.0, usize::MAX);
    };
    let expected: f64 = indices
        .iter()
        .map(|&g_i| {
            let pt = &tbl.points[g_i];
            pt.irr_lambda + pt.motif_mu_irr.iter().sum::<f64>()
        })
        .sum();
    (d.scale(expected), d.first_airr)
}

/// Solves the locus. At an unfitted motif `GC` with a called allele longer than the reads, it
/// re-solves with the in-repeat efficiency profiled (missing in-repeat reads uninformative);
/// when the alleles of that fit lack the pure in-repeat pairs that would show the sample keeps
/// pure-repeat templates, the plain call's alleles longer than the reads are lower bounds: it
/// returns the read length.
pub(super) fn solve_short_posterior(
    (ploidy, locus): (usize, &LocusSpec),
    (branches, frags): (&[ActiveBranch], &ClassifiedFragments),
    profile: &SampleProfile,
    ctx: (&AllocatedIrrEvidence, u64, u64),
) -> (ModelTables, PosteriorSummary, Option<u32>) {
    let solve = |prof: &SampleProfile| {
        solve_two_stage_posterior((ploidy, locus), branches, frags, prof, ctx)
    };
    let (tbl, post) = solve(profile);
    let Some(read_bp) = open_allele_bp(&tbl, &post.map_indices, profile) else {
        return (tbl, post, None);
    };
    let mut profiled = profile.clone();
    profiled.gc_profile_irr = true;
    let (p_tbl, p_post) = solve(&profiled);
    let missing = open_allele_bp(&p_tbl, &p_post.map_indices, profile).is_some()
        && pure_pairs_missing(&p_tbl, &p_post.map_indices, profile);
    // The plain call stays: the profiled sizes overshoot at low depth (WGS 30x OPDM 66 -> 116).
    (tbl, post, missing.then_some(read_bp))
}

/// The read length when a called allele is longer than the reads (no read encloses it or
/// reaches its far flank; partial reads only bound it from below), else `None`.
fn open_allele_bp(tbl: &ModelTables, map: &[usize], profile: &SampleProfile) -> Option<u32> {
    tbl.dropout?;
    let read_bp = f64_to_u32_clamped(profile.mean_read_len);
    (map.iter().filter_map(|&i| tbl.points.get(i)))
        .any(|pt| pt.len_bp > read_bp)
        .then_some(read_bp)
}

/// Marks alleles longer than `open_bp` as lower bounds and caps the `GQ`.
pub(super) fn mark_lower_bound(call: &mut LocusCall, open_bp: Option<u32>, p: &GcDropoutParams) {
    if open_bp.is_some() {
        call.lower_bound_bp = open_bp;
        call.gq = call.gq.min(p.lower_bound_max_gq);
    }
}

fn pure_pairs_missing(tbl: &ModelTables, map: &[usize], profile: &SampleProfile) -> bool {
    let rates: Vec<(f64, f64)> = (map.iter().filter_map(|&i| tbl.points.get(i)))
        .map(|pt| (pt.irr_lambda, pt.motif_mu_irr.iter().sum()))
        .collect();
    tbl.dropout
        .is_some_and(|d| d.pure_pairs_missing(&rates, &profile.short_model.gc_dropout))
}
