//! Unified short-read, long-read, and targeted `Amplicon`/`Cas9` repeat genotyping engine.

pub mod adapters;
pub mod amplicon;
pub mod amplicon_bound;
mod amplicon_tail;
mod assay_detect;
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
pub mod haplotags;
pub mod hemizygous;
mod insert_kde;
mod insert_window;
mod irr_robust;
mod ln_product;
mod local_pairs;
mod locus_timing;
pub mod long;
pub(crate) mod long_phase;
pub(crate) mod long_slip_kernel;
mod markdup;
mod mate_merge;
mod mc_split;
mod mosaic_gq;
mod motif_tally;
pub mod no_reads;
mod open_end;
mod opt_in;
pub mod par_split;
pub mod paralog_tie;
pub mod params;
mod partial_tail;
pub mod pass_gq;
pub mod pool_only;
pub mod pool_shared;
mod pool_split;
mod posterior;
mod pure_pad;
mod read_bag;
pub mod read_evidence;
pub mod read_guard;
mod read_tail;
pub mod reference_mismatch;
mod repeat_piece;
mod run_soft;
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
pub mod tract_survival;
pub mod types;
mod uncounted_states;
mod unique_anchor;
mod unit_kmers;
mod weak_anchor;

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use rayon::prelude::*;

pub use calibrate::SampleProfile;
use calibrate::{PackedProfile, ParamPool};
pub use local_pairs::LocusPairRule;
pub use params::ShortModelParams;
pub use read_bag::{HeldLocusInput, HeldRead, LocusSource, ReadBag};
pub use types::{
    AssayMode, CalledAllele, EvidenceCounts, GenotypeConfig, GlobalIrrPool, LocusCall,
    LocusRefContext, MAX_PHRED, PcrMode, RawReadRecord, TechMode, UnitSpread, sort_coupled_alleles,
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
    profile: PackedProfile,
    frags: ClassifiedFragments,
    thin_ratio: f64,
    /// [`pool_shared::own_pairs`] (ws-8b): the own-read bound of a shared-pool locus.
    own_pairs: BTreeMap<Vec<u8>, u32>,
}

/// `reads` without the off-target ones, which only the amplicon/Cas9 long-read model may use.
fn on_target_reads(reads: &[RawReadRecord]) -> Cow<'_, [RawReadRecord]> {
    // Recruits are appended after the locus fetch: as a suffix they are cut off, not copied around.
    let n_on = reads
        .iter()
        .position(|r| r.off_target)
        .unwrap_or(reads.len());
    if reads[n_on..].iter().all(|r| r.off_target) {
        Cow::Borrowed(&reads[..n_on])
    } else {
        Cow::Owned(reads.iter().filter(|r| !r.off_target).cloned().collect())
    }
}

fn genotype_locus_internal(
    inp: LocusHarvestInput<'_>,
    cfg: &GenotypeConfig,
    alloc: &AllocatedIrrEvidence,
    prep: Option<ShortPrep>,
) -> LocusCall {
    let mut call = genotype_by_tech(inp, cfg, alloc, prep);
    par_split::mark(&mut call, inp.locus);
    call
}

fn genotype_by_tech(
    all: LocusHarvestInput<'_>,
    cfg: &GenotypeConfig,
    alloc: &AllocatedIrrEvidence,
    prep: Option<ShortPrep>,
) -> LocusCall {
    let on_target = on_target_reads(all.reads);
    let ploidy = all.locus.ploidy_for_sex(cfg.sex);
    let (profile, pre) = match prep {
        Some(p) => (p.profile.unpack(), Some((p.frags, p.thin_ratio))),
        None => (
            SampleProfile::calibrate(&on_target, all.locus, all.ref_ctx, ploidy, cfg),
            None,
        ),
    };
    let skip_dup = profile.tech.is_long_read()
        || matches!(profile.assay, AssayMode::Amplicon | AssayMode::Cas9);
    let judged = if skip_dup {
        Cow::Borrowed(&*on_target)
    } else {
        let rule = markdup::CopyRule::of(&cfg.short_model);
        markdup::clear_false_dups(&on_target, all.locus, rule)
    };
    let inp = LocusHarvestInput {
        reads: &judged,
        ..all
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
        reconcile_and_classify_short_capped(&on_target, inp.locus, inp.ref_ctx, &profile, scratch);
    let min_extra = cfg
        .short_model
        .sink_gate
        .pure_irr
        .family_min_explained_bases;
    let locals = std::mem::take(&mut frags.local_paired_irrs);
    let locals = pool_split::relabel_local_pairs(locals, &on_target, fams, min_extra);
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
        profile: PackedProfile::new(&profile),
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
        (call, prep.profile.unpack())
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

/// Whether a pass-2 call with a pass-1 `ShortPrep` still inspects the locus's raw reads.
/// Without `prep`, or on Capture (`expansion_evidence`), repeat-mutation rules, motif-gated
/// loci (`class_motif`), or multi-segment grammars (`compound_split`), raw reads must be loaded;
/// plain WGS single-segment loci reuse `prep.frags` and never touch `reads`.
fn prep_needs_reads(locus: &LocusSpec, prep: Option<&ShortPrep>) -> bool {
    let Some(p) = prep else {
        return true;
    };
    p.profile.assay == AssayMode::Capture
        || locus.has_repeat_mut_rules()
        || locus
            .clinical
            .as_ref()
            .is_some_and(crate::clinical::ClinicalSpec::motif_gated)
        || locus.branches.iter().any(|b| b.segments.len() > 1)
}

/// Calls `f` with the locus's reads only when `need_reads`, skipping `ReadBag` unpack otherwise.
fn with_locus_input<S: LocusSource, R>(
    src: &S,
    need_reads: bool,
    f: impl FnOnce(LocusHarvestInput<'_>) -> R,
) -> R {
    if need_reads {
        src.with_input(f)
    } else {
        f(LocusHarvestInput {
            locus: src.locus(),
            ref_ctx: src.ref_ctx(),
            reads: &[],
        })
    }
}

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
                with_locus_input(src, prep_needs_reads(src.locus(), prep.as_ref()), |inp| {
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

/// Every locus's pass-1 weights, local pairs and [`ShortPrep`].
fn genotype_pass1<S: LocusSource>(
    inputs: &[S],
    cfg: &GenotypeConfig,
    fams: &Families,
    clock: &locus_timing::LocusClock,
) -> Pass1 {
    let params = ParamPool::default();
    inputs
        .par_iter()
        .enumerate()
        .map_init(DecompScratch::new, |scratch, (i, src)| {
            let w =
                |inp: LocusHarvestInput<'_>| initial_locus_motif_weights(&inp, cfg, scratch, fams);
            let one = || src.with_input(w);
            let (w, pairs, ratio, mut prep) = clock.time(i, one);
            if let Some(p) = &mut prep {
                params.share(&mut p.profile);
            }
            (w, ((pairs, ratio), prep))
        })
        .unzip()
}

fn deconvolve_with_preps<S: LocusSource>(
    inputs: &[S],
    cfg: &GenotypeConfig,
    (pool, clock): (&GlobalIrrPool, &locus_timing::LocusClock),
) -> (Allocs, Vec<Option<ShortPrep>>) {
    let n = inputs.len();
    if n == 0 || cfg.tech.is_long_read() {
        crate::phase::mark("genotype pass 1");
        return (vec![BTreeMap::new(); n], vec![None; n]);
    }
    let fams = &catalogue_families(inputs.iter().map(LocusSource::locus));
    let (mut weights, (locals, preps)) = genotype_pass1(inputs, cfg, fams, clock);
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
    pool_only::pool_cap(&prep.profile.unpack(), anchored, eta)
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
    let rerun = pool_shared::rerun_preps(&kept, &preps, cfg);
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
            let need_reads = prep_needs_reads(src.locus(), prep.as_ref());
            let call = |inp: LocusHarvestInput<'_>| genotype_locus_internal(inp, cfg, &alloc, prep);
            clock.time(i, || with_locus_input(src, need_reads, call))
        })
        .collect();
    crate::phase::mark("final calls");
    clock.report(inputs);
    let mut calls = pool_shared::flag_shared(inputs, cfg, (&kept, &facts, eta), (calls, rerun));
    crate::phase::mark("shared-pool bounds");
    // Panels and adaptive sampling (`Auto` included): depth is not copy number there (#89).
    if cfg.assay == AssayMode::Wgs {
        let hp = &cfg.short_model.hemizygous;
        let ok: Vec<_> = (inputs.iter())
            .map(|s| hemizygous::eligible(s.locus(), hp))
            .collect();
        let bp = f64::from(hp.gc_flank_bp);
        let gc: Vec<_> = (inputs.iter().zip(&ok))
            .map(|(s, &e)| {
                let on = e != hemizygous::Eligible::No;
                on.then(|| flank_depth::near_flank_gc_of(s.ref_ctx(), s.locus(), bp))?
            })
            .collect();
        hemizygous::mark_hemizygous(&mut calls, &ok, &gc, hp);
    }
    catalog_mc::report(calls, cfg.short_model.catalog_mc)
}

#[cfg(test)]
#[path = "mod_tests.rs"]
mod tests;
