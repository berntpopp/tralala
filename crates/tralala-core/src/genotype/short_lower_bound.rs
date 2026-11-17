//! `WS-3T` lower-bound alleles at an unfitted motif `GC` ([`crate::genotype::gc_dropout`]).

use super::{AllocatedIrrEvidence, ModelTables, PosteriorSummary, solve_two_stage_posterior};
use crate::catalog::LocusSpec;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::gc_dropout::PureTest;
use crate::genotype::short_grid::ActiveBranch;
use crate::genotype::types::LocusCall;
use crate::num::{f64_to_u32_clamped, u64_to_f64, usize_to_f64};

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
/// when nothing bounds the called alleles from above ([`bound_missing`]), the plain call's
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
    let (mut tbl, mut post) = solve(profile);
    let tempered = depth_tempered(&tbl, &post.map_indices, profile);
    let mut profile = profile;
    if let Some(t_prof) = tempered.as_ref() {
        let (t_tbl, t_post) = solve(t_prof);
        // The temper only saturates `GQ`: a re-solve that moves the call inside the reads is
        // a flip, and the first solve stays.
        if depth_tempered(&t_tbl, &t_post.map_indices, profile).is_some() {
            (tbl, post, profile) = (t_tbl, t_post, t_prof);
        }
    }
    let Some(read_bp) = open_allele_bp(&tbl, &post.map_indices, profile) else {
        return (tbl, post, None);
    };
    let mut profiled = profile.clone();
    profiled.gc_profile_irr = true;
    let (p_tbl, p_post) = solve(&profiled);
    let fit = (&p_tbl, p_post.map_indices.as_slice());
    let missing = bound_missing(fit, frags, (profile, read_bp));
    // The plain call stays: the profiled sizes overshoot at low depth (WGS 30x OPDM 66 -> 116).
    (tbl, post, missing.then_some(read_bp))
}

/// The `depth_temper` re-solve profile when a called allele is past what the reads enclose
/// and the locus has more reads than `n0` (else the power is `1`: nothing to re-solve).
fn depth_tempered(
    tbl: &ModelTables,
    map: &[usize],
    profile: &SampleProfile,
) -> Option<SampleProfile> {
    let p = &profile.short_model;
    let open = (map.iter().filter_map(|&i| tbl.points.get(i)))
        .any(|pt| (p.depth_temper).applies(pt.len_bp, profile.mean_read_len, p.min_anchor_bp));
    let capped = (p.depth_temper).class_weight(tbl.temper_reads()) < 1.0;
    (open && capped).then(|| {
        let mut t = profile.clone();
        t.depth_tempered = Some(p.depth_temper);
        t
    })
}

/// A solved fit: its tables and called grid points.
type Fit<'a> = (&'a ModelTables, &'a [usize]);

/// Spanning-pair evidence of a called allele longer than the reads.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Span {
    /// Past the insert: no pair can span it.
    Unreachable,
    /// Fewer than `min_pure_pairs` spanning pairs expected: they show nothing.
    Underpowered,
    /// Expected, but none or fewer than `min_span_ratio` per expected one support it.
    Depleted,
    /// Spanning pairs support it: it is sized, not a lower bound.
    Supported,
}

/// Whether the profiled fit's alleles longer than the reads are evidence-starved (supported only
/// by `IRR`/flanking reads). Spanning pairs that support every one bound them; otherwise pure
/// pairs missing where the anchored `IRR`s predict them flag any allele not spanning-supported,
/// and with too few predicted to tell, an unreachable or depleted one.
fn bound_missing(
    fit: Fit<'_>,
    frags: &ClassifiedFragments,
    (profile, read_bp): (&SampleProfile, u32),
) -> bool {
    let Some(d) = fit.0.dropout else {
        return false;
    };
    let rates: Vec<(f64, f64)> = (fit.1.iter().filter_map(|&i| fit.0.points.get(i)))
        .map(|pt| (pt.irr_lambda, pt.motif_mu_irr.iter().sum()))
        .collect();
    let spans = long_allele_spans(fit, frags, (profile, read_bp));
    match d.pure_pair_test(&rates, &profile.short_model.gc_dropout) {
        PureTest::Shown => false,
        PureTest::Missing => spans.iter().any(|&s| s != Span::Supported),
        PureTest::Underpowered => {
            (spans.iter()).any(|&s| matches!(s, Span::Unreachable | Span::Depleted))
        }
    }
}

/// [`Span`] of each called allele longer than the reads. Support is per expected spanning pair,
/// against a called read-length allele's when that one is powered too (`GC` dropout capture
/// C9/FMR1 0.08-0.11 of it; 1000x WGS 0.37; 30x WGS >= 1.4), else against one per expected.
fn long_allele_spans(
    (tbl, map): Fit<'_>,
    frags: &ClassifiedFragments,
    (profile, read_bp): (&SampleProfile, u32),
) -> Vec<Span> {
    let p = &profile.short_model;
    let gp = &p.gc_dropout;
    let reach = profile
        .f99_insert
        .saturating_sub(2 * p.min_anchor_bp as u64);
    let pts = || (map.iter()).filter_map(|&i| tbl.points.get(i).map(|pt| (i, pt.len_bp)));
    let powered =
        |len_bp| expected_spanning_pairs(len_bp, profile) >= u64_to_f64(gp.min_pure_pairs);
    let per_expected = |i: usize, len_bp: u32| {
        let support = usize_to_f64(spanning_support(tbl, (map, i), frags));
        support / expected_spanning_pairs(len_bp, profile).max(1e-9)
    };
    let reference = (pts().filter(|&(_, l)| l <= read_bp && powered(l)))
        .map(|(i, l)| per_expected(i, l))
        .reduce(f64::max)
        .unwrap_or(1.0);
    (pts().filter(|p| p.1 > read_bp))
        .map(|(i, len_bp)| {
            let r = per_expected(i, len_bp);
            if u64::from(len_bp) > reach {
                Span::Unreachable
            } else if !powered(len_bp) {
                Span::Underpowered
            } else if r <= 0.0 || r < gp.min_span_ratio * reference {
                Span::Depleted
            } else {
                Span::Supported
            }
        })
        .collect()
}

/// Expected spanning pairs of one allele of `len_bp`: templates whose mates anchor both flanks,
/// less those a mate encloses (filed as enclosing reads, `fragment.rs`).
fn expected_spanning_pairs(len_bp: u32, profile: &SampleProfile) -> f64 {
    let anchors = 2 * profile.short_model.min_anchor_bp;
    let span = profile.expected_spanning_positions(len_bp as usize + anchors);
    let read_bp = f64_to_u32_clamped(profile.mean_read_len) as usize;
    let enclosing = 2 * (read_bp + 1).saturating_sub(len_bp as usize + anchors);
    profile.rho * (span - usize_to_f64(enclosing)).max(0.0)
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

/// Marks alleles longer than `open_bp` as lower bounds, sets their `ci_lo` to the longest repeat
/// a single read shows ([`evidence_units`], never above the call), and caps the `GQ`.
pub(super) fn mark_lower_bound(
    call: &mut LocusCall,
    open_bp: Option<u32>,
    (branches, frags, profile): (&[ActiveBranch], &ClassifiedFragments, &SampleProfile),
) {
    let p = &profile.short_model.gc_dropout;
    let Some(bp) = open_bp else {
        return;
    };
    for a in call.alleles.iter_mut().filter(|a| a.allele_bp > bp) {
        if let Some(b) = branches.iter().find(|b| b.branch_id == a.branch_id) {
            a.ci_lo = a.repcn.min(evidence_units(b, frags));
        }
    }
    call.lower_bound_bp = open_bp;
    call.gq = call.gq.min(p.lower_bound_max_gq);
}

/// Units of the longest repeat one read shows on `branch`: the most units a flanking partial or
/// a spanning pair's tail reaches, at least the branch's fewest (a true lower bound).
fn evidence_units(branch: &ActiveBranch, frags: &ClassifiedFragments) -> u32 {
    let tails = (frags.spanning_pairs.iter()).filter_map(|s| s.far_tail.as_ref().map(|t| &t.0));
    (frags.flanking_partials.iter().chain(tails))
        .filter(|t| t.branch_id == branch.branch_id)
        .map(|t| t.min_units)
        .fold(branch.units_within(0), u32::max)
}
