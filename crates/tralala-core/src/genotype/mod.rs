//! Unified short-read, long-read, and targeted `Amplicon`/`Cas9` repeat genotyping engine.

pub mod amplicon;
mod background;
mod branch_calib;
pub mod calibrate;
mod catalog_mc;
pub mod class_motif;
pub mod compound_split;
pub mod depth_temper;
mod edge_chance;
pub mod expansion_evidence;
mod flank_depth;
pub mod flank_realign;
pub mod fragment;
mod fragment_anchor;
mod fragment_span;
mod gc_dropout;
mod insert_kde;
mod insert_window;
mod irr_robust;
mod locus_timing;
pub mod long;
pub(crate) mod long_phase;
mod mate_merge;
mod mc_split;
mod mosaic_gq;
mod motif_tally;
pub mod no_reads;
mod opt_in;
pub mod params;
mod partial_tail;
pub mod pass_gq;
pub mod pool_only;
pub mod pool_shared;
mod pool_split;
mod posterior;
mod read_bag;
pub mod read_evidence;
pub mod read_guard;
mod repeat_piece;
pub mod satellite;
mod segment_states;
pub mod short;
mod short_allele;
mod short_grid;
mod short_joint;
mod short_rates;
pub mod sink_gate;
mod split;
mod tail_anchor;
pub mod types;
mod uncounted_states;
mod unique_anchor;
mod unit_kmers;
mod weak_anchor;

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use rayon::prelude::*;

pub use calibrate::SampleProfile;
pub use params::ShortModelParams;
pub use read_bag::{HeldLocusInput, HeldRead, LocusSource, ReadBag};
pub use types::{
    AssayMode, CalledAllele, EvidenceCounts, GenotypeConfig, GlobalIrrPool, LocusCall,
    LocusRefContext, OPEN_CI_HI, PcrMode, RawReadRecord, TechMode, UnitSpread,
    sort_coupled_alleles,
};
pub use unit_kmers::short_unit_tuple_kmers;

use crate::automaton::DecompScratch;
use crate::catalog::LocusSpec;
use crate::degenerate::{Families, catalogue_families};
use crate::genotype::fragment::{ClassifiedFragments, reconcile_and_classify_short_capped};
use crate::genotype::pool_split::partition_pool_by_weights;
use crate::genotype::short::{AllocatedIrrEvidence, genotype_short_locus_windowed};
use crate::genotype::types::LocusJob;
use crate::genotype::{amplicon::genotype_amplicon_locus, long::genotype_long_locus};
use crate::num::{f64_to_u32_clamped, usize_to_f64};

/// Bundled per-locus input view for multi-locus `GlobalIrrPool` deconvolution (`Opus C5, M3`).
#[derive(Debug, Clone, Copy)]
pub struct LocusHarvestInput<'a> {
    /// Target locus specification.
    pub locus: &'a LocusSpec,
    /// Reference window and unpatched `VCF` `REF` context.
    pub ref_ctx: &'a LocusRefContext,
    /// Harvested locus + paralog read records.
    pub reads: &'a [RawReadRecord],
}

/// Pass-1 short-read state (profile, classified fragments, thinning ratio) reused by pass 2:
/// the #25 pool needs every locus's anchored IRRs first, which used to classify reads twice.
#[derive(Clone)]
struct ShortPrep {
    profile: SampleProfile,
    frags: ClassifiedFragments,
    thin_ratio: f64,
    /// [`pool_shared::own_pairs`] (ws-8b): the own-read bound of a shared-pool locus.
    own_pairs: BTreeMap<Vec<u8>, u32>,
}

/// `reads` without the off-target ones, which only the amplicon/Cas9 long-read model may use.
fn on_target_reads(reads: &[RawReadRecord]) -> Cow<'_, [RawReadRecord]> {
    if reads.iter().any(|r| r.off_target) {
        Cow::Owned(reads.iter().filter(|r| !r.off_target).cloned().collect())
    } else {
        Cow::Borrowed(reads)
    }
}

fn genotype_locus_internal(
    all: LocusHarvestInput<'_>,
    cfg: &GenotypeConfig,
    alloc: &AllocatedIrrEvidence,
    prep: Option<ShortPrep>,
) -> LocusCall {
    let on_target = on_target_reads(all.reads);
    let inp = LocusHarvestInput {
        reads: &on_target,
        ..all
    };
    let ploidy = inp.locus.ploidy_for_sex(cfg.sex);
    let (profile, pre) = match prep {
        Some(p) => (p.profile, Some((p.frags, p.thin_ratio))),
        None => (
            SampleProfile::calibrate(inp.reads, inp.locus, inp.ref_ctx, ploidy, cfg),
            None,
        ),
    };
    let job = LocusJob {
        locus: inp.locus,
        ref_ctx: inp.ref_ctx,
        reads: inp.reads,
        ploidy,
        sex: cfg.sex,
        max_long_reads: cfg.long_read_cap(profile.assay),
        depth: class_motif::MotifDepth::of(&profile, ploidy),
        class_motif: cfg.short_model.class_motif,
    };
    if matches!(profile.assay, AssayMode::Amplicon | AssayMode::Cas9) {
        if profile.tech.is_long_read() && cfg.short_model.long_off_target_reads {
            let all_job = LocusJob {
                reads: all.reads,
                ..job
            };
            return genotype_amplicon_locus(&all_job, &profile);
        }
        return genotype_amplicon_locus(&job, &profile);
    }
    if profile.tech.is_long_read() {
        return genotype_long_locus(&job, &profile);
    }
    let long_lit = cfg.short_model.split_literal_bp;
    if let Some(call) = compound_split::genotype_split_tracts(inp, (cfg, alloc), &job, long_lit) {
        return call;
    }
    let whole = genotype_short_locus_windowed(&job, &profile, alloc, pre);
    compound_split::resize_compound(inp, (cfg, alloc), (&job, &profile), whole)
}

/// Genotypes a single `LocusSpec` with pre-allocated external `PairedIrr` counts and efficiency.
#[must_use]
pub fn genotype_locus_with_irr_alloc(
    inp: LocusHarvestInput<'_>,
    cfg: &GenotypeConfig,
    extra_irrs: &BTreeMap<Vec<u8>, u32>,
    capture_efficiency: f64,
) -> LocusCall {
    let alloc = AllocatedIrrEvidence {
        extra_counts: extra_irrs.clone(),
        capture_efficiency: capture_efficiency.clamp(0.05, 1.0),
    };
    genotype_locus_internal(inp, cfg, &alloc, None)
}

/// Genotypes a single `LocusSpec`, auto-calibrating platform, assay, `PCR` stutter, and `GC` bias.
#[must_use]
pub fn genotype_locus(
    locus: &LocusSpec,
    ref_ctx: &LocusRefContext,
    reads: &[RawReadRecord],
    cfg: &GenotypeConfig,
    global_irr: Option<&GlobalIrrPool>,
) -> LocusCall {
    let inp = LocusHarvestInput {
        locus,
        ref_ctx,
        reads,
    };
    let pool = global_irr.cloned().unwrap_or_default();
    genotype_batch_with_irr_deconv(&[inp], cfg, &pool)
        .pop()
        .unwrap_or_else(|| genotype_locus_with_irr_alloc(inp, cfg, &BTreeMap::new(), 1.0))
}

type LocalPairs = BTreeMap<Vec<u8>, BTreeSet<Vec<u8>>>;

/// Anchored-`IRR` motif weights (the only placement evidence for pure pairs, issue #25) plus
/// the locus's local pure-pair qnames and its ultra-deep thinning ratio. Both carry the pool
/// label of their own reads under the catalogue `fams` ([`pool_split::read_label`]).
fn initial_locus_motif_weights(
    inp: &LocusHarvestInput<'_>,
    cfg: &GenotypeConfig,
    scratch: &mut DecompScratch,
    fams: &Families,
) -> (BTreeMap<Vec<u8>, f64>, LocalPairs, f64, Option<ShortPrep>) {
    let mut weights = BTreeMap::new();
    let ploidy = inp.locus.ploidy_for_sex(cfg.sex);
    let on_target = on_target_reads(inp.reads);
    let profile = SampleProfile::calibrate(&on_target, inp.locus, inp.ref_ctx, ploidy, cfg);
    // Amplicon/Cas9 pairs stay with that locus: lent to the pool, a same-motif neighbour with one
    // stray anchored IRR would take a full mutation's pairs (the amplicon model never uses them).
    if profile.tech.is_long_read() || matches!(profile.assay, AssayMode::Amplicon | AssayMode::Cas9)
    {
        return (weights, BTreeMap::new(), 1.0, None);
    }
    let (mut frags, thin_ratio) =
        reconcile_and_classify_short_capped(inp.reads, inp.locus, inp.ref_ctx, &profile, scratch);
    let min_extra = cfg
        .short_model
        .sink_gate
        .pure_irr
        .family_min_explained_bases;
    let locals = std::mem::take(&mut frags.local_paired_irrs);
    let locals = pool_split::relabel_local_pairs(locals, inp.reads, fams, min_extra);
    // The io layer keeps a locus's pure pairs out of the pool; an absent locus hands them back.
    if ploidy == 0 {
        return (weights, locals, thin_ratio, None);
    }
    let inv_ratio = 1.0 / thin_ratio.max(1e-6);
    // A satellite locus claims no pool share (`satellite.rs`).
    let claims = if frags.satellite_locus {
        &[][..]
    } else {
        &frags.anchored_irrs[..]
    };
    // An IRR anchored by a repeat-like mate (a mismapped pure read) claims nothing (ws-7y2).
    for a in claims.iter().filter(|a| a.unique_anchor) {
        let label = pool_split::read_label(&a.irr_seq, &a.canonical_motif, fams, min_extra);
        *weights.entry(label).or_insert(0.0) += inv_ratio;
    }
    pool_only::capture_motif_floor(&mut weights, inp.locus, &profile);
    let prep = ShortPrep {
        profile,
        frags,
        thin_ratio,
        own_pairs: pool_shared::own_pairs(&locals, thin_ratio),
    };
    (weights, locals, thin_ratio, Some(prep))
}

/// Adds every locus's local pure pairs to the sample pool, each qname counted once per motif.
fn pool_with_local_pairs(pool: &GlobalIrrPool, locals: &[(LocalPairs, f64)]) -> GlobalIrrPool {
    let mut merged = pool.clone();
    let mut seen: BTreeSet<(&[u8], &[u8])> = BTreeSet::new();
    for (pairs, thin_ratio) in locals {
        for (motif, qnames) in pairs {
            // ponytail: thinned (> 2000 template) loci are scaled back without cross-locus dedup.
            let n = if *thin_ratio < 1.0 {
                f64_to_u32_clamped((usize_to_f64(qnames.len()) / thin_ratio).round())
            } else {
                let fresh = qnames.iter().filter(|q| seen.insert((motif, q))).count();
                u32::try_from(fresh).unwrap_or(u32::MAX)
            };
            let slot = merged.counts_by_motif.entry(motif.clone()).or_insert(0);
            *slot = slot.saturating_add(n);
        }
    }
    merged.counts_by_motif.retain(|_, c| *c > 0);
    merged
}

/// Pass-2 weight from the locus call under `alloc`; reuses the pass-1 `prep` (#42) when given.
fn refine_shared_locus_weight(
    inp: LocusHarvestInput<'_>,
    cfg: &GenotypeConfig,
    (alloc, eta): (&BTreeMap<Vec<u8>, u32>, f64),
    mut wmap: BTreeMap<Vec<u8>, f64>,
    prep: Option<&ShortPrep>,
) -> BTreeMap<Vec<u8>, f64> {
    if wmap.is_empty() {
        return wmap;
    }
    let (call, prof) = if let Some(prep) = prep {
        let alloc = AllocatedIrrEvidence {
            extra_counts: alloc.clone(),
            capture_efficiency: eta.clamp(0.05, 1.0),
        };
        let call = genotype_locus_internal(inp, cfg, &alloc, Some(prep.clone()));
        (call, prep.profile.clone())
    } else {
        let ploidy = inp.locus.ploidy_for_sex(cfg.sex);
        (
            genotype_locus_with_irr_alloc(inp, cfg, alloc, eta),
            SampleProfile::calibrate(inp.reads, inp.locus, inp.ref_ctx, ploidy, cfg),
        )
    };
    let excess_sum: f64 = call
        .alleles
        .iter()
        .map(|a| prof.pure_pair_positions(a.allele_bp))
        .sum();
    let updated = (prof.gc_ratio * prof.rho * prof.dup_scale * eta * excess_sum).max(0.25);
    // #40: keep the locus's anchored-IRR motif proportions; only the total load is refined.
    let anchored: f64 = wmap.values().sum();
    for val in wmap.values_mut() {
        *val *= updated / anchored;
    }
    wmap
}

/// Deconvolves `GlobalIrrPool` across multiple catalog loci via parallel coordinate ascent (`Opus C5, M3`),
/// gating out reference sink loci that lack flank-anchored expansion evidence.
#[must_use]
pub fn deconvolve_global_irr_pool(
    inputs: &[LocusHarvestInput<'_>],
    cfg: &GenotypeConfig,
    pool: &GlobalIrrPool,
) -> Vec<BTreeMap<Vec<u8>, u32>> {
    deconvolve_with_preps(inputs, cfg, (pool, &locus_timing::LocusClock::new(0))).0
}

type Allocs = Vec<BTreeMap<Vec<u8>, u32>>;

/// One refine pass over every locus holding a shared motif; the others keep their whole share
/// whatever their weight, so they are skipped. `last` is the allocation behind `weights`
/// (`None` for pass-1 weights): a locus whose share did not change keeps its weight.
fn refine_shared_weights<S: LocusSource>(
    inputs: &[S],
    cfg: &GenotypeConfig,
    (allocs, last, eta): (&Allocs, Option<&Allocs>, f64),
    weights: &[BTreeMap<Vec<u8>, f64>],
    (preps, shared): (&[Option<ShortPrep>], &BTreeSet<&Vec<u8>>),
) -> Vec<BTreeMap<Vec<u8>, f64>> {
    inputs
        .par_iter()
        .enumerate()
        .zip(allocs)
        .zip(weights)
        .zip(preps)
        .map(|((((i, src), alloc), wmap), prep)| {
            let same = last.is_some_and(|l| l[i] == *alloc);
            if !same && wmap.keys().any(|m| shared.contains(m)) {
                let w = wmap.clone();
                src.with_input(|inp| {
                    refine_shared_locus_weight(inp, cfg, (alloc, eta), w, prep.as_ref())
                })
            } else {
                wmap.clone()
            }
        })
        .collect()
}

/// Iterates `step` (allocation, the one before it -> next allocation) from `start` until it
/// repeats, falls into a 2-cycle, or `max_iters` steps ran.
fn iterate_to_fixed_point(
    start: Allocs,
    max_iters: u32,
    mut step: impl FnMut(&Allocs, Option<&Allocs>) -> Allocs,
) -> Allocs {
    let (mut allocs, mut last) = (start, None);
    for _ in 0..max_iters {
        let next = step(&allocs, last.as_ref());
        if next == allocs {
            break;
        }
        // 2-cycle a -> b -> a: settle on the earlier allocation a (== next), whatever the cap.
        let cycled = last.as_ref() == Some(&next);
        last = Some(std::mem::replace(&mut allocs, next));
        if cycled {
            break;
        }
    }
    allocs
}

type Pass1 = (
    Vec<BTreeMap<Vec<u8>, f64>>,
    (Vec<(LocalPairs, f64)>, Vec<Option<ShortPrep>>),
);

fn deconvolve_with_preps<S: LocusSource>(
    inputs: &[S],
    cfg: &GenotypeConfig,
    (pool, clock): (&GlobalIrrPool, &locus_timing::LocusClock),
) -> (Allocs, Vec<Option<ShortPrep>>) {
    let n = inputs.len();
    if n == 0 {
        return (Vec::new(), Vec::new());
    }
    let fams = &catalogue_families(inputs.iter().map(LocusSource::locus));
    let (mut weights, (locals, preps)): Pass1 = inputs
        .par_iter()
        .enumerate()
        .map_init(DecompScratch::new, |scratch, (i, src)| {
            let w =
                |inp: LocusHarvestInput<'_>| initial_locus_motif_weights(&inp, cfg, scratch, fams);
            let one = || src.with_input(w);
            let (w, pairs, ratio, prep) = clock.time(i, one);
            (w, ((pairs, ratio), prep))
        })
        .unzip();
    crate::phase::mark("genotype pass 1");
    let pool = &pool_with_local_pairs(pool, &locals);
    if pool.counts_by_motif.is_empty() {
        return (vec![BTreeMap::new(); n], preps);
    }
    pool_split::claim_orphan_families(fams, pool, &mut weights);
    let eta = pool.capture_efficiency.clamp(0.05, 1.0);
    // Pure pairs placed at the locus itself are its own: the cap never cuts below them.
    let own = |(pairs, ratio): &(LocalPairs, f64)| {
        usize_to_f64(pairs.values().map(BTreeSet::len).sum()) / ratio.max(1e-6)
    };
    let caps: Vec<Option<f64>> = (preps.iter().zip(&locals))
        .map(|(p, l)| {
            p.as_ref()
                .and_then(|p| source_cap(p, eta))
                .map(|c| c.max(own(l)))
        })
        .collect();
    let bg: Vec<Option<f64>> = (inputs.iter())
        .map(|s| pool_only::capture_background(s.locus(), cfg.assay, &cfg.short_model))
        .collect();
    let split = |w: &[BTreeMap<Vec<u8>, f64>]| {
        pool_split::cap_allocs(partition_pool_by_weights(pool, w), &caps, &bg)
    };
    let allocs = split(&weights);

    let shared: BTreeSet<&Vec<u8>> = pool
        .counts_by_motif
        .keys()
        .filter(|m| weights.iter().filter(|w| w.contains_key(*m)).count() >= 2)
        .collect();
    if shared.is_empty() {
        return (allocs, preps);
    }
    // One refine step stops far from the fixed point when anchored IRRs saturate (GLS 300 vs
    // TCF4 90 both weigh alike in pass 1): iterate call -> expected pure pairs -> split.
    let max_iters = cfg.short_model.shared_pool_max_iters;
    let allocs = iterate_to_fixed_point(allocs, max_iters, |allocs, last| {
        let ctx = (&preps[..], &shared);
        weights = refine_shared_weights(inputs, cfg, (allocs, last, eta), &weights, ctx);
        split(&weights)
    });
    pool_split::dbg_allocs(inputs.iter().map(LocusSource::locus), &weights, &allocs);
    (allocs, preps)
}

/// The pool share a locus can be the source of ([`pool_only::pool_cap`]) by its own anchored
/// `IRR`s (those with a unique anchor, scaled back from thinning).
fn source_cap(prep: &ShortPrep, eta: f64) -> Option<f64> {
    let own = prep
        .frags
        .anchored_irrs
        .iter()
        .filter(|a| a.unique_anchor)
        .count();
    let anchored = usize_to_f64(own) / prep.thin_ratio.max(1e-6);
    pool_only::pool_cap(&prep.profile, anchored, eta)
}

/// Genotypes a batch of loci with automatic `GlobalIrrPool` deconvolution.
#[must_use]
pub fn genotype_batch_with_irr_deconv<S: LocusSource>(
    inputs: &[S],
    cfg: &GenotypeConfig,
    pool: &GlobalIrrPool,
) -> Vec<LocusCall> {
    // ponytail: shared-pool refine steps are untimed (pass 1 + final call only).
    let clock = locus_timing::LocusClock::new(inputs.len());
    let (allocs, preps) = deconvolve_with_preps(inputs, cfg, (pool, &clock));
    crate::phase::mark("IRR alloc+refine");
    let eta = pool.capture_efficiency.clamp(0.05, 1.0);
    let (kept, facts) = (allocs.clone(), pool_shared::prep_facts(&preps));
    let calls = inputs
        .par_iter()
        .enumerate()
        .zip(allocs)
        .zip(preps)
        .map(|(((i, src), extra_counts), prep)| {
            let alloc = AllocatedIrrEvidence {
                extra_counts,
                capture_efficiency: eta,
            };
            let call = |inp: LocusHarvestInput<'_>| genotype_locus_internal(inp, cfg, &alloc, prep);
            clock.time(i, || src.with_input(call))
        })
        .collect();
    crate::phase::mark("final calls");
    clock.report(inputs);
    let calls = pool_shared::flag_shared(inputs, cfg, (&kept, &facts, eta), calls);
    catalog_mc::report(calls, cfg.short_model.catalog_mc)
}

#[cfg(test)]
mod tests {
    use super::pool_split::apportion_counts;
    use std::collections::BTreeMap;

    use super::{
        Allocs, GenotypeConfig, LocusHarvestInput, LocusRefContext, initial_locus_motif_weights,
        iterate_to_fixed_point, refine_shared_locus_weight,
    };
    use crate::automaton::DecompScratch;
    use crate::catalog::parse_trgt_catalog;
    use crate::genotype::fragment::{ClassifiedFragments, FlankingPartialFrag};
    use crate::genotype::mate_merge::merge_overlapping_mates;
    use crate::genotype::params::ShortModelParams;
    use crate::genotype::short_grid::{ActiveBranch, prune_excess_catalog_branches};
    use crate::genotype::short_rates::stutter_probs_7;
    use crate::genotype::types::{PcrMode, RawReadRecord};
    use crate::genotype::unit_kmers::UnitKmers;
    use crate::seq::canonical_motif;

    #[test]
    fn stutter_steps_decay_geometrically() {
        // u|d * rho * (1 - rho)^(k-1) with rho = 0.85 (HipSTR/GangSTR): one-unit slips dominate.
        let p = stutter_probs_7(30, 0, PcrMode::Pcr, &ShortModelParams::default());
        assert!(p[2] > 5.0 * p[1] && p[1] > 5.0 * p[0], "deletions {p:?}");
        assert!(p[4] > 5.0 * p[5] && p[5] > 5.0 * p[6], "insertions {p:?}");
        assert!(p[2] > p[4], "deletion bias {p:?}");
    }

    fn mate(seq: &[u8], pos0: i64, flag: u16) -> RawReadRecord {
        RawReadRecord {
            seq: seq.to_vec(),
            qual: vec![35; seq.len()],
            pos0,
            end0: pos0 + i64::try_from(seq.len()).unwrap_or(0),
            mapq: 60,
            flag,
            ..RawReadRecord::default()
        }
    }

    #[test]
    fn purely_periodic_mate_overlap_is_not_merged() {
        // The only overlap is inside (CAG)10: 30, 27, 24 ... bp fit equally well, and the
        // reference placement of mates inside a repeat cannot pick one (#18.1).
        let (left, right) = (
            b"ATTGCATGCATTGACGTTAGCATGGATCTTAGGCATTTTT",
            b"GGTACCTTAGGACTTCAAGT",
        );
        let r1 = [left.as_slice(), &b"CAG".repeat(10)].concat();
        let r2 = [b"CAG".repeat(10).as_slice(), right].concat();
        let fwd = mate(&r1, 1_000, 0x1 | 0x20 | 0x40);
        let rev = mate(
            &r2,
            1_000 + i64::try_from(r1.len() - 30).unwrap_or(0),
            0x1 | 0x10 | 0x80,
        );
        assert!(merge_overlapping_mates(&fwd, &rev).is_none());
    }

    #[test]
    fn apportion_counts_conserves_shared_irr_total() {
        assert_eq!(apportion_counts(1, &[(0, 0.5), (1, 0.5)]), vec![(0, 1)]);
        let third = 1.0 / 3.0;
        assert_eq!(
            apportion_counts(1, &[(0, third), (1, third), (2, third)]),
            vec![(0, 1)]
        );
        assert_eq!(
            apportion_counts(5, &[(0, 0.7), (1, 0.3)]),
            vec![(0, 4), (1, 1)]
        );
    }

    #[test]
    fn shared_pool_iteration_stops_on_fixed_point_cycle_or_cap() {
        let at = |c: u32| -> Allocs { vec![BTreeMap::from([(b"AGC".to_vec(), c)])] };
        let flip = |x: &Allocs, _: Option<&Allocs>| if *x == at(5) { at(7) } else { at(5) };
        let mut calls = 0;
        // 5 -> 7 -> 5: stops after two steps on the earlier side, with any cap >= 2.
        let cyc = iterate_to_fixed_point(at(5), 8, |x, l| {
            calls += 1;
            flip(x, l)
        });
        assert_eq!((cyc, calls), (at(5), 2));
        assert_eq!(iterate_to_fixed_point(at(5), 1, flip), at(7));
        // Never repeating: the cap ends it on the last step's allocation.
        let mut n = 0;
        let grow = iterate_to_fixed_point(at(5), 3, |_, _| {
            n += 1;
            at(n)
        });
        assert_eq!(grow, at(3));
        assert_eq!(iterate_to_fixed_point(at(5), 8, |x, _| x.clone()), at(5));
    }

    /// Issue #1.2: on a > 6-branch pack a rare low-prior class seen only by flanking partials
    /// must survive pruning instead of being re-emitted as `novel:<motif>`.
    #[test]
    fn branch_pruner_keeps_partial_supported_rare_class() {
        let branches: Vec<ActiveBranch> = (0..8_u32)
            .map(|i| ActiveBranch {
                branch_idx: Some(i as usize),
                branch_id: format!("b{i}"),
                ln_prior: -f64::from(i),
                min_counted_units: 0,
                grid_floor_units: 0,
                counted_fixed_bp: 0,
                uncounted_bp: 0,
                unit_bp: 5,
                bp_offset: 0,
                canonical_motifs: vec![b"AAAAG".to_vec()],
                unit_seqs: vec![b"AAAAG".to_vec()],
                unit_kmers: UnitKmers::from_unit_sequences(&[b"AAAAG".as_slice()]),
                edge_units: Default::default(),
                runs: crate::genotype::uncounted_states::UncountedRuns::default(),
            })
            .collect();
        let frags = ClassifiedFragments {
            flanking_partials: vec![FlankingPartialFrag {
                ev: None,
                min_units: 20,
                overhang_bp: 100,
                mapq: 60,
                branch_id: "b7".to_owned(),
                segments: Vec::new(),
                far_llrs: Vec::new(),
                closes_count: false,
                crosses_literal: false,
                units: Vec::new(),
                unique_anchor: true,
                from_seg0: true,
            }],
            ..ClassifiedFragments::default()
        };
        let kept = prune_excess_catalog_branches(branches, &frags);
        assert!(kept.iter().any(|b| b.branch_id == "b7"));
    }

    fn fr_pair(hap: &[u8], (h, ins, shift): (usize, usize, usize)) -> [RawReadRecord; 2] {
        // Haplotype to reference: right flank shifted back, repeat bases pinned at its start.
        let to_ref = |x: usize| i64::try_from(x.min(600).max(x.saturating_sub(shift))).unwrap_or(0);
        let (p1, p2) = (to_ref(h), to_ref(h + ins - 150));
        let mk = |pos: usize, pos0: i64, flag: u16| RawReadRecord {
            qname: format!("q{h}").into_bytes(),
            next_pos0: if pos == h { p2 } else { p1 },
            cigar_ops: vec![150 << 4],
            ..mate(&hap[pos..pos + 150], pos0, flag)
        };
        [
            mk(h, p1, 0x1 | 0x2 | 0x20 | 0x40),
            mk(h + ins - 150, p2, 0x1 | 0x2 | 0x10 | 0x80),
        ]
    }

    /// #42: pass-2 refinement reusing the pass-1 `ShortPrep` gives the weight of the old path
    /// that recalibrated and reclassified the locus.
    #[test]
    fn refine_with_pass1_prep_matches_recomputed_refine() -> Result<(), String> {
        let mut state = 0x2545_f491_u32;
        let mut flank = || -> Vec<u8> {
            (0..600)
                .map(|_| {
                    state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                    b"ACGT"[usize::try_from(state >> 30).unwrap_or(0)]
                })
                .collect()
        };
        let (lf, rf) = (flank(), flank());
        let bed = "chr1\t600\t660\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n";
        let locus = parse_trgt_catalog(bed)
            .map_err(|e| e.to_string())?
            .remove(0);
        let window = [lf.as_slice(), &b"CAG".repeat(20), &rf].concat();
        let ref_ctx =
            LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
        let hap = [lf.as_slice(), &b"CAG".repeat(200), &rf].concat();
        let reads: Vec<RawReadRecord> = (0..hap.len() - 400)
            .step_by(3)
            .flat_map(|h| fr_pair(&hap, (h, 400, 540)))
            .collect();
        let inp = LocusHarvestInput {
            locus: &locus,
            ref_ctx: &ref_ctx,
            reads: &reads,
        };
        let cfg = GenotypeConfig::default();
        let fams = crate::degenerate::Families::new();
        let prep = initial_locus_motif_weights(&inp, &cfg, &mut DecompScratch::new(), &fams).3;
        let wmap = BTreeMap::from([(canonical_motif(b"CAG"), 1.0)]);
        let alloc = BTreeMap::from([(canonical_motif(b"CAG"), 7)]);
        let ctx = (&alloc, 0.8);
        let reused = refine_shared_locus_weight(inp, &cfg, ctx, wmap.clone(), prep.as_ref());
        let fresh = refine_shared_locus_weight(inp, &cfg, ctx, wmap, None);
        match (prep, reused == fresh) {
            (Some(_), true) if reused.values().all(|&w| w > 0.25) => Ok(()),
            (p, _) => Err(format!(
                "prep {}, reused {reused:?}, fresh {fresh:?}",
                p.is_some()
            )),
        }
    }
}
