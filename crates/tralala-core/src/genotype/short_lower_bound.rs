//! `WS-3T` lower-bound alleles at an unfitted motif `GC` ([`crate::genotype::gc_dropout`]).

use super::{AllocatedIrrEvidence, ModelTables, PosteriorSummary, solve_two_stage_posterior};
use crate::catalog::LocusSpec;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::gc_dropout::{GcDropoutParams, PureTest};
use crate::genotype::short_grid::ActiveBranch;
use crate::genotype::types::LocusCall;
use crate::num::{f64_to_u32_clamped, usize_to_f64};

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
/// when nothing bounds that fit's alleles from above ([`bound_missing`]), the plain call's
/// alleles longer than the reads are lower bounds: it returns the read length.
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
    let missing = bound_missing(&p_tbl, &p_post.map_indices, frags, profile);
    // The plain call stays: the profiled sizes overshoot at low depth (WGS 30x OPDM 66 -> 116).
    (tbl, post, missing.then_some(read_bp))
}

/// Whether no evidence bounds the called alleles longer than the reads from above: pure pairs
/// missing where the anchored `IRR`s predict them, or, when too few are predicted to tell, an
/// allele that spanning pairs cannot reach, that none supports, or whose spanning pairs dropped
/// out against the read-length allele's ([`span_unbounded`]).
fn bound_missing(
    tbl: &ModelTables,
    map: &[usize],
    frags: &ClassifiedFragments,
    profile: &SampleProfile,
) -> bool {
    let Some(read_bp) = open_allele_bp(tbl, map, profile) else {
        return false;
    };
    let Some(d) = tbl.dropout else {
        return false;
    };
    let rates: Vec<(f64, f64)> = (map.iter().filter_map(|&i| tbl.points.get(i)))
        .map(|pt| (pt.irr_lambda, pt.motif_mu_irr.iter().sum()))
        .collect();
    match d.pure_pair_test(&rates, &profile.short_model.gc_dropout) {
        PureTest::Shown => false,
        PureTest::Missing => true,
        PureTest::Underpowered => span_unbounded((tbl, map), frags, (profile, read_bp)),
    }
}

/// Whether a called allele longer than the reads lacks a spanning-pair upper bound: past the
/// insert, no supporting pair, or supported by fewer pairs per expected one than
/// `min_span_ratio` of a called read-length allele's (templates holding the long repeat lost).
fn span_unbounded(
    (tbl, map): (&ModelTables, &[usize]),
    frags: &ClassifiedFragments,
    (profile, read_bp): (&SampleProfile, u32),
) -> bool {
    let anchors = 2 * profile.short_model.min_anchor_bp;
    let reach = profile.f99_insert.saturating_sub(anchors as u64);
    let per_expected = |i: usize, len_bp: u32| {
        let expected = profile.rho * profile.expected_spanning_positions(len_bp as usize + anchors);
        usize_to_f64(spanning_support(tbl, (map, i), frags)) / expected.max(1e-9)
    };
    let pts = || {
        map.iter()
            .filter_map(|&i| tbl.points.get(i).map(|pt| (i, pt.len_bp)))
    };
    let short = pts()
        .filter(|p| p.1 <= read_bp)
        .map(|(i, l)| per_expected(i, l));
    let reference = short.fold(0.0_f64, f64::max);
    let min_ratio = profile.short_model.gc_dropout.min_span_ratio;
    pts().filter(|p| p.1 > read_bp).any(|(i, len_bp)| {
        let r = per_expected(i, len_bp);
        u64::from(len_bp) > reach || r <= 0.0 || r < min_ratio * reference
    })
}

/// Spanning pairs the called allele at `idx` fits better than their background and every other
/// called allele.
fn spanning_support(
    tbl: &ModelTables,
    (map, idx): (&[usize], usize),
    frags: &ClassifiedFragments,
) -> usize {
    let first = frags.enclosing.len();
    let Some(pt) = tbl.points.get(idx) else {
        return 0;
    };
    let rate = |p: &super::GridPoint, f: usize| p.frag_rates.get(f).copied().unwrap_or(0.0);
    (first..first + frags.spanning_pairs.len())
        .filter(|&f| {
            let r = rate(pt, f);
            r > tbl.frd_rates.get(f).copied().unwrap_or(0.0)
                && (map.iter().filter(|&&j| j != idx))
                    .all(|&j| tbl.points.get(j).is_none_or(|o| r > rate(o, f)))
        })
        .count()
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
