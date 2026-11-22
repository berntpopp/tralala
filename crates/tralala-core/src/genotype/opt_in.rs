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
use crate::genotype::fragment::{ClassifiedFragments, FlankingPartialFrag};
use crate::genotype::params::ShortModelParams;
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

/// Scores partials against the classes they tell apart (ws-28), at a locus with an active
/// opt-in class: a tail decoded on branch `X` by `partial_class_min_llr` over an active branch
/// `b` fits `b` by its decode ratio (floored at `branch_mismatch_penalty`), as an enclosing read
/// would, once `partial_class_min_reads` tails of `X` do. A long allele no read encloses (SCA1
/// pure `(CTG)44` in 150 bp reads) then reads its class from tails past where the default is
/// interrupted, and `CAT` tails no longer fit `pure`; a tail short of the interruption fits
/// both and is not scored. The scores only label (advisory `PARTIAL_CLASS_<CLASS>`, ws-28 r4):
/// the call is solved without them. Motif-gated loci are left to `class_motif`.
pub(crate) fn mark_class_partials(
    frags: &mut ClassifiedFragments,
    branches: &[ActiveBranch],
    locus: &LocusSpec,
    p: &ShortModelParams,
) {
    let gated = (locus.clinical.as_ref()).is_some_and(crate::clinical::ClinicalSpec::motif_gated);
    if gated || !branches.iter().any(|b| is_opt_in(b, locus)) {
        return;
    }
    let fits = |f: &FlankingPartialFrag| {
        let ln = |b: &ActiveBranch| b.branch_idx.and_then(|i| f.branch_lns.get(i).copied()?);
        let own = branches.iter().find(|b| b.branch_id == f.branch_id);
        let x = own.and_then(ln)?;
        let mut fit = vec![1.0; locus.branches.len()];
        for b in branches {
            let d = ln(b).map_or(f64::NEG_INFINITY, |l| l - x);
            if let Some(i) = b.branch_idx.filter(|_| d <= -p.partial_class_min_llr) {
                fit[i] = d.exp().max(p.branch_mismatch_penalty);
            }
        }
        fit.iter().any(|&x| x < 1.0).then_some(fit)
    };
    let all: Vec<Option<Vec<f64>>> = frags.flanking_partials.iter().map(fits).collect();
    // Scored tails per active branch (a scored tail's own branch is always active).
    let own = |f: &FlankingPartialFrag| branches.iter().position(|b| b.branch_id == f.branch_id);
    let mut votes = vec![0_usize; branches.len()];
    for (f, _) in frags
        .flanking_partials
        .iter()
        .zip(&all)
        .filter(|(_, v)| v.is_some())
    {
        if let Some(n) = own(f).and_then(|i| votes.get_mut(i)) {
            *n += 1;
        }
    }
    let keep: Vec<bool> = (frags.flanking_partials.iter())
        .map(|f| own(f).is_some_and(|i| votes[i] >= p.partial_class_min_reads))
        .collect();
    for ((f, v), k) in frags.flanking_partials.iter_mut().zip(all).zip(keep) {
        f.class_fit = v.filter(|_| k).unwrap_or_default();
    }
}

fn is_opt_in(b: &ActiveBranch, locus: &LocusSpec) -> bool {
    b.branch_idx
        .and_then(|i| locus.branches.get(i))
        .is_some_and(|c| c.opt_in)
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
    let opt_in = |b: &ActiveBranch| is_opt_in(b, locus);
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
