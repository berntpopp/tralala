//! Opt-in (`"weight": 0`) pack classes (ws-17).
//!
//! A weight-0 class carries no prior mass (its `1e-4` floor costs the genotype score only
//! `0.15 ln 1e-4` = -1.4), so it competed on likelihood alone and won wherever its geometry fits
//! length evidence the default cannot: `TBC1D7` `pure_ccg`, one 3-bp unit, took the length of
//! clipped `(CCGCTG)n` capture-artifact partials past the default's 8-unit prefix (real exomes:
//! 4/24-4/39) and one reseq read with a deletion (8x sim: 4/7). It is entertained only when
//! reads show it: enclosing reads or partials decoded on it, or in-repeat pairs of a motif only
//! it has (ws-20).
//! Motif-gated loci (FAME, RFC1) are left to `class_motif`, which already reads classes off
//! motif reads.

use crate::catalog::LocusSpec;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::short::AllocatedIrrEvidence;
use crate::genotype::short_grid::ActiveBranch;
use crate::num::usize_to_f64;

/// Drops the opt-in classes fewer than `opt_in_class_min_reads` reads show.
pub(crate) fn drop_unshown(
    branches: &mut Vec<ActiveBranch>,
    ctx: (&LocusSpec, &ClassifiedFragments, &AllocatedIrrEvidence),
    profile: &SampleProfile,
) {
    let p = &profile.short_model;
    let tol = 1.0 - p.anchored_irr_min_purity;
    retain_shown(branches, ctx, (p.opt_in_class_min_reads, tol));
}

fn retain_shown(
    branches: &mut Vec<ActiveBranch>,
    (locus, frags, alloc): (&LocusSpec, &ClassifiedFragments, &AllocatedIrrEvidence),
    (min, tol): (usize, f64),
) {
    // ws-15 `class_motif` assigns a motif-gated locus's classes from motif reads after the call.
    if locus
        .clinical
        .as_ref()
        .is_some_and(crate::clinical::ClinicalSpec::motif_gated)
    {
        return;
    }
    let opt_in = |b: &ActiveBranch| {
        b.branch_idx
            .and_then(|i| locus.branches.get(i))
            .is_some_and(|c| c.opt_in)
    };
    let regular: Vec<ActiveBranch> = branches.iter().filter(|b| !opt_in(b)).cloned().collect();
    branches.retain(|b| !opt_in(b) || shown_by(b, (&regular, tol), frags, alloc) >= min);
}

/// Reads and in-repeat pairs that show `b`: pairs only in a motif no weighted class matches
/// (ws-20: `CCG` pairs fit `TBC1D7`'s default body as well as `pure_ccg`, and kept it always)
/// and more than `tol` (mismatch share an in-repeat mate passes) off every weighted unit (ws-31).
fn shown_by(
    b: &ActiveBranch,
    (regular, tol): (&[ActiveBranch], f64),
    frags: &ClassifiedFragments,
    alloc: &AllocatedIrrEvidence,
) -> usize {
    let near = |m: &[u8]| {
        let max = tol * usize_to_f64(m.len());
        (regular.iter().flat_map(|r| &r.unit_seqs)).any(|u| usize_to_f64(min_hamming(m, u)) <= max)
    };
    let own =
        |m: &[u8]| b.matches_motif(m) && !regular.iter().any(|r| r.matches_motif(m)) && !near(m);
    // A read shows every class that fits it as well as its best decode: same-motif classes that
    // differ only in length or purity (SCA1 `pure`/`pure_mutable_normal`) tie on such reads.
    let fits_best = |e: &crate::genotype::fragment::EnclosingFrag, i: usize| {
        e.branch_decomps
            .get(i)
            .copied()
            .flatten()
            .is_some_and(|(_, ln)| ln >= e.best_decomp.ln_likelihood)
    };
    let enclosing = (frags.enclosing.iter())
        .filter(|e| b.branch_idx.is_some_and(|i| fits_best(e, i)))
        .count();
    let partials = (frags.flanking_partials.iter())
        .filter(|f| f.branch_id == b.branch_id)
        .count();
    let anchored = (frags.anchored_irrs.iter())
        .filter(|a| own(&a.canonical_motif))
        .count();
    let pooled: u32 = (alloc.extra_counts.iter())
        .filter(|(m, _)| own(m))
        .map(|(_, &c)| c)
        .sum();
    enclosing + partials + anchored + usize::try_from(pooled).unwrap_or(usize::MAX)
}

/// Fewest mismatches between `m` and any rotation of `u` on either strand; `usize::MAX` when
/// the lengths differ (ponytail: a multi-unit motif is not tiled; upgrade if one shows).
fn min_hamming(m: &[u8], u: &[u8]) -> usize {
    if m.len() != u.len() {
        return usize::MAX;
    }
    let rc = crate::seq::revcomp_bytes(u);
    let mism = |s: &[u8], r: usize| {
        (0..m.len())
            .filter(|&i| m[i] != s[(i + r) % s.len()])
            .count()
    };
    (0..u.len())
        .flat_map(|r| [mism(u, r), mism(&rc, r)])
        .min()
        .unwrap_or(usize::MAX)
}

#[cfg(test)]
#[path = "opt_in_tests.rs"]
mod tests;
