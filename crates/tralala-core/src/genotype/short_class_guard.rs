//! Class votes of partials are advisory (ws-28 r4).
//!
//! Partials scored against the classes they tell apart (`opt_in::mark_class_partials`) tell a
//! long allele's class when no read encloses it (SCA1 pure `(CTG)44` in 150 bp reads), but a
//! posterior that uses them also moves lengths, `GQ`, intervals, mosaics and statuses (SCA1
//! se100 pure 46 went `inconclusive` -> `unaffected`, a capture FMR1 call lost
//! `EXPANSION_EVIDENCE`). The call is therefore the vote-free solve, unchanged in every field;
//! the voting solve only labels the alleles, and an allele whose voting label differs from the
//! call's gets the advisory `STR_FLAGS` entry `PARTIAL_CLASS_<CLASS>` ([`partial_class_flags`]).

use super::{
    AllocatedIrrEvidence, ModelTables, PosteriorSummary, RidgeSummary, compute_ridge_and_cis,
    short_lower_bound::{solve_short_posterior, solve_tempered_posterior},
};
use crate::catalog::LocusSpec;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::short_grid::ActiveBranch;
use crate::genotype::types::CalledAllele;

/// Prefix of the advisory flag of a class only partial reads suggest (`PARTIAL_CLASS_PURE`).
pub const PARTIAL_CLASS_FLAG: &str = "PARTIAL_CLASS_";

/// `VCF` header line of the advisory flag `flag` ([`PARTIAL_CLASS_FLAG`] + class).
#[must_use]
pub(crate) fn partial_class_meta(flag: &str) -> String {
    format!(
        "##tralala_str_flag=<ID={flag},Description=\"Advisory: flanking partial reads (reads that do not span the repeat) suggest class {} for an allele the call labels otherwise; the call itself (GT, REPCN, REPCI, GQ, STR_BAND, STR_ZYG) ignores them\">",
        flag.strip_prefix(PARTIAL_CLASS_FLAG).unwrap_or(flag)
    )
}

/// The call's solve: tables, posterior, open length bound, ridge/intervals, and the voting
/// labels (branch of each MAP slot, [`ranked_branches`]) when partials carry class scores.
pub(super) type Solved = (
    ModelTables,
    PosteriorSummary,
    Option<u32>,
    RidgeSummary,
    Option<Vec<usize>>,
);

/// The vote-free solve of `frags` (partial class scores cleared) with its ridge/intervals, and
/// the voting solve's labels when there were scores.
pub(super) fn solve_guarded(
    (ploidy, locus): (usize, &LocusSpec),
    (branches, frags): (&[ActiveBranch], &ClassifiedFragments),
    profile: &SampleProfile,
    ctx: (&AllocatedIrrEvidence, u64, u64),
) -> Solved {
    let solve = |f: &ClassifiedFragments| {
        solve_short_posterior((ploidy, locus), (branches, f), profile, ctx)
    };
    let scored = frags
        .flanking_partials
        .iter()
        .any(|f| !f.class_fit.is_empty());
    let voted = scored.then(|| {
        let (tbl, post, _) =
            solve_tempered_posterior((ploidy, locus), (branches, frags), profile, ctx);
        ranked_branches(&tbl, &post, branches)
    });
    // Only a scored locus needs a vote-free copy; elsewhere `frags` is already vote-free.
    let plain = scored.then(|| {
        let mut plain = frags.clone();
        (plain.flanking_partials.iter_mut()).for_each(|f| f.class_fit.clear());
        plain
    });
    let (tbl, post, open) = solve(plain.as_ref().unwrap_or(frags));
    let unbridged = frags.enclosing.is_empty() && frags.spanning_pairs.is_empty();
    let ridge = compute_ridge_and_cis(ploidy, &post, &tbl, branches, (profile, unbridged));
    (tbl, post, open, ridge, voted)
}

/// Branch of each MAP slot in `(repcn, branch_id)` order, the order [`partial_class_flags`]
/// ranks the called alleles in (equal counts on two classes pair by class, not by slot).
fn ranked_branches(
    tbl: &ModelTables,
    post: &PosteriorSummary,
    branches: &[ActiveBranch],
) -> Vec<usize> {
    let id = |b: usize| branches.get(b).map_or("", |b| b.branch_id.as_str());
    let mut pts: Vec<(u32, usize)> = (post.map_indices.iter())
        .map(|&i| (tbl.points[i].repcn, tbl.points[i].branch_idx))
        .collect();
    pts.sort_by(|a, b| (a.0, id(a.1)).cmp(&(b.0, id(b.1))));
    pts.into_iter().map(|p| p.1).collect()
}

/// `PARTIAL_CLASS_<CLASS>` for each allele (in `(repcn, branch_id)` order) whose voting label differs
/// from its called class, once per class, when either label is an opt-in class: a relabel
/// between two weighted classes (FMR1 `hprc_10A9` / `hprc_10A10A9`, both normal) says
/// nothing clinical.
pub(super) fn partial_class_flags(
    alleles: &[CalledAllele],
    voted: Option<&[usize]>,
    (branches, locus): (&[ActiveBranch], &LocusSpec),
) -> Vec<String> {
    let Some(voted) = voted else {
        return Vec::new();
    };
    let opt_in = |id: &str| (locus.branches.iter()).any(|c| c.id == id && c.opt_in);
    let mut ranked: Vec<&CalledAllele> = alleles.iter().collect();
    ranked.sort_by(|a, b| (a.repcn, &a.branch_id).cmp(&(b.repcn, &b.branch_id)));
    let mut out: Vec<String> = (ranked.iter().zip(voted))
        .filter_map(|(a, &b)| branches.get(b).map(|b| (a, b)))
        .filter(|(a, b)| {
            b.branch_id != a.branch_id && (opt_in(&b.branch_id) || opt_in(&a.branch_id))
        })
        .map(|(_, b)| format!("{PARTIAL_CLASS_FLAG}{}", b.branch_id.to_uppercase()))
        .collect();
    out.sort_unstable();
    out.dedup();
    out
}

#[cfg(test)]
#[path = "short_class_guard_tests.rs"]
mod tests;
