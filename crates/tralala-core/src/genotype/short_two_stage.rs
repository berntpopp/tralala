//! Two-stage (coarse grid, then refined grid plus segment states) short-read posterior solve.

use std::collections::BTreeSet;

use super::{
    AllocatedIrrEvidence, ModelTables, PosteriorSummary, SegStates, build_model_tables,
    solve_by_ploidy,
};
use crate::catalog::LocusSpec;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::params::ShortModelParams;
use crate::genotype::segment_states::branch_segment_states;
use crate::genotype::short_grid::{ActiveBranch, build_unit_grid, refine_unit_sets};

/// Per-branch segment states near the coarse posterior; a branch whose states miss a coarse
/// allele (an expanded segment no read completes) keeps the 1-D grid.
fn covered_segment_states(
    (locus, branches, frags): (&LocusSpec, &[ActiveBranch], &ClassifiedFragments),
    (seg_totals, fine_sets): (&[Vec<u32>], &[Vec<u32>]),
    map_pts: &[(usize, u32)],
    p: &ShortModelParams,
) -> Vec<SegStates> {
    branches
        .iter()
        .zip(seg_totals.iter().zip(fine_sets))
        .enumerate()
        .map(|(b_i, (b, (t, fine)))| {
            let map_c: Vec<u32> = map_pts.iter().filter(|m| m.0 == b_i).map(|m| m.1).collect();
            branch_segment_states(locus, b, frags, (t, &map_c, fine), p)
        })
        .collect()
}

pub(super) fn solve_two_stage_posterior(
    (ploidy, locus): (usize, &LocusSpec),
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
    let motif_set = |b: &ActiveBranch| b.canonical_motifs.iter().cloned().collect::<BTreeSet<_>>();
    let groups: Vec<usize> = branches
        .iter()
        .map(|b| {
            let m = motif_set(b);
            branches.iter().position(|o| motif_set(o) == m).unwrap_or(0)
        })
        .collect();
    let coarse_tbl = build_model_tables(
        branches,
        (&coarse_sets, None),
        frags,
        profile,
        (alloc, ref_bp),
    );
    let coarse_post = solve_by_ploidy(ploidy, &coarse_tbl, &groups);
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
        &profile.short_model,
    );
    // Segment vectors only near the coarse 1-D posterior: a vector per grid total costs ~30x.
    let empty = vec![Vec::new(); branches.len()];
    let p = &profile.short_model;
    let seg_totals = refine_unit_sets(&empty, branches, &map_pts, &coarse_post.order_marginals, p);
    let seg_states = covered_segment_states(
        (locus, branches, frags),
        (&seg_totals, &fine_sets),
        &map_pts,
        p,
    );
    // A dense coarse grid often gains no points: the fine pass would repeat it exactly.
    if fine_sets == coarse_sets && seg_states.iter().all(Option::is_none) {
        return (coarse_tbl, coarse_post);
    }
    let sets = (fine_sets.as_slice(), Some(seg_states.as_slice()));
    let fine_tbl = build_model_tables(branches, sets, frags, profile, (alloc, ref_bp));
    let post = solve_by_ploidy(ploidy, &fine_tbl, &groups);
    (fine_tbl, post)
}
