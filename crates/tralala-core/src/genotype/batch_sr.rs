//! Lock-`eta`-first fixed-batch short-read genotyping with sparse pool-participant retention
//! (`P1` redesigned, `#56`/`#11` P5b).
//!
//! Once global `eta` (`capture_efficiency`) and [`GlobalIrrPool`] are locked, any locus with
//! empty anchored-`IRR` motif weights (`weights.is_empty()`, ~95–99% of loci) is algebraically
//! guaranteed to receive an empty `extra_counts` allocation and never participate in shared-pool
//! deconvolution. Those loci are finalized immediately in-batch using the locked `eta` and their
//! `ReadBag`, `LocusRefContext`, and `ShortPrep` are dropped on the spot; only the ~1–5% pool
//! participants retain compact state for global deconvolution, `POOL_SHARED` widening, and final
//! merge in original catalog order.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::time::{Duration, Instant};

use rayon::prelude::*;

use super::super::calibrate::ParamPool;
use super::super::pool_split::partition_pool_by_weights;
use super::super::read_bag::{LocusSource, ReadBag};
use super::super::short::AllocatedIrrEvidence;
use super::super::types::{AssayMode, GenotypeConfig, GlobalIrrPool, LocusCall, LocusRefContext};
use super::super::{catalog_mc, flank_depth, hemizygous, pool_only, pool_shared, pool_split};
use super::{
    HemiSummary, LocalPairs, LocusHarvestInput, ShortPrep, genotype_locus_internal,
    initial_locus_motif_weights, iterate_to_fixed_point, pool_with_local_pairs, prep_needs_reads,
    refine_shared_weights, source_cap, with_locus_input,
};
use crate::automaton::DecompScratch;
use crate::catalog::LocusSpec;
use crate::degenerate::{Families, catalogue_families};
use crate::num::usize_to_f64;

/// Compact retained state for a single locus that participates in `GlobalIrrPool` deconvolution.
pub struct PoolParticipant {
    orig_idx: usize,
    locus: LocusSpec,
    ref_ctx: LocusRefContext,
    /// Retained ONLY when [`prep_needs_reads`] is `true` (Capture, repeat-mut rules, motif-gated,
    /// or multi-segment grammar); plain WGS single-segment participants drop their `ReadBag`.
    reads: Option<ReadBag>,
    weights: BTreeMap<Vec<u8>, f64>,
    own_local_count: f64,
    prep: Option<ShortPrep>,
}

impl std::fmt::Debug for PoolParticipant {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("PoolParticipant")
            .field("orig_idx", &self.orig_idx)
            .field("locus_id", &self.locus.id)
            .finish_non_exhaustive()
    }
}

impl LocusSource for PoolParticipant {
    fn locus(&self) -> &LocusSpec {
        &self.locus
    }

    fn ref_ctx(&self) -> &LocusRefContext {
        &self.ref_ctx
    }

    fn with_input<R>(&self, f: impl FnOnce(LocusHarvestInput<'_>) -> R) -> R {
        if let Some(bag) = &self.reads {
            let reads = bag.to_records();
            f(LocusHarvestInput {
                locus: &self.locus,
                ref_ctx: &self.ref_ctx,
                reads: &reads,
            })
        } else {
            f(LocusHarvestInput {
                locus: &self.locus,
                ref_ctx: &self.ref_ctx,
                reads: &[],
            })
        }
    }
}

/// Output of one Pass-2 short-read sub-batch (`Some` for finalized quiescent loci, `None` for
/// retained pool participants).
#[derive(Debug)]
pub struct SrBatchOut {
    /// Finalized calls (`None` slots are filled by [`SrDeconvState::finish_all`]).
    pub calls: Vec<Option<LocusCall>>,
    /// Compact hemizygous metadata for every locus in the sub-batch.
    pub hemi: Vec<HemiSummary>,
}

/// Cross-batch state accumulating local pure pairs and retained pool participants in catalog order.
pub struct SrDeconvState {
    fams: Families,
    params: ParamPool,
    all_locals: Vec<(LocalPairs, f64)>,
    participants: Vec<PoolParticipant>,
    /// Populated only when `TRL_DBG` is enabled: `(locus_id, wall_us, templates)`.
    dbg_timings: Vec<(String, u64, usize)>,
}

impl std::fmt::Debug for SrDeconvState {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("SrDeconvState")
            .field("participants", &self.participants.len())
            .finish_non_exhaustive()
    }
}

struct SubItemOut {
    call: Option<LocusCall>,
    hemi: HemiSummary,
    locals: Option<(LocalPairs, f64)>,
    participant: Option<PoolParticipant>,
    dbg_timing: Option<(String, u64, usize)>,
}

fn hemi_of(locus: &LocusSpec, ref_ctx: &LocusRefContext, cfg: &GenotypeConfig) -> HemiSummary {
    if cfg.assay != AssayMode::Wgs {
        return HemiSummary {
            eligible: hemizygous::Eligible::No,
            flank_gc: None,
        };
    }
    let hp = &cfg.short_model.hemizygous;
    let eligible = hemizygous::eligible(locus, hp);
    let gc_bp = f64::from(hp.gc_flank_bp);
    let flank_gc = (eligible != hemizygous::Eligible::No)
        .then(|| flank_depth::near_flank_gc_of(ref_ctx, locus, gc_bp))
        .flatten();
    HemiSummary { eligible, flank_gc }
}

fn primary_templates(reads: &[super::super::types::RawReadRecord]) -> usize {
    reads
        .iter()
        .filter(|r| !r.is_secondary() && !r.is_supplementary())
        .map(|r| r.qname.as_slice())
        .collect::<BTreeSet<_>>()
        .len()
}

fn emit_slowest_loci(mut rows: Vec<(String, u64, usize)>, total_loci: usize) {
    if rows.is_empty() {
        return;
    }
    rows.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    crate::phase::dbg(|| {
        let mut line = format!("slowest_loci loci={total_loci} (id:ms:templates)");
        for (id, us, n) in rows.iter().take(10) {
            let ms = Duration::from_micros(*us).as_secs_f64() * 1e3;
            let _ = write!(line, " {id}:{ms:.3}:{n}");
        }
        line
    });
}

fn record_timing(
    t0: Option<Instant>,
    id: String,
    reads: &[super::super::types::RawReadRecord],
) -> Option<(String, u64, usize)> {
    let us = u64::try_from(t0?.elapsed().as_micros()).unwrap_or(u64::MAX);
    Some((id, us, primary_templates(reads)))
}

fn process_one_locus(
    orig_idx: usize,
    (locus, ref_ctx, bag): (LocusSpec, LocusRefContext, ReadBag),
    (cfg, fams, params, locked_eta): (&GenotypeConfig, &Families, &ParamPool, f64),
    scratch: &mut DecompScratch,
) -> SubItemOut {
    let hemi = hemi_of(&locus, &ref_ctx, cfg);
    let decoded = bag.to_records();
    let t0 = crate::phase::dbg_enabled().then(Instant::now);
    let inp = LocusHarvestInput {
        locus: &locus,
        ref_ctx: &ref_ctx,
        reads: &decoded,
    };
    let (weights, pairs, thin_ratio, mut prep) =
        initial_locus_motif_weights(&inp, cfg, scratch, fams);
    let locals = (!pairs.is_empty()).then_some((pairs, thin_ratio));
    if weights.is_empty() {
        let alloc = AllocatedIrrEvidence {
            extra_counts: BTreeMap::new(),
            capture_efficiency: locked_eta,
        };
        let call_inp = LocusHarvestInput {
            locus: &locus,
            ref_ctx: &ref_ctx,
            reads: if prep_needs_reads(&locus, prep.as_ref()) {
                &decoded
            } else {
                &[]
            },
        };
        let call = genotype_locus_internal(call_inp, cfg, &alloc, prep);
        return SubItemOut {
            call: Some(call),
            hemi,
            locals,
            participant: None,
            dbg_timing: record_timing(t0, locus.id, &decoded),
        };
    }
    let dbg_timing = record_timing(t0, locus.id.clone(), &decoded);
    drop(decoded);
    if let Some(p) = &mut prep {
        params.share(&mut p.profile);
    }
    let own_local_count = locals.as_ref().map_or(0.0, |(p, r)| {
        usize_to_f64(p.values().map(BTreeSet::len).sum()) / r.max(1e-6)
    });
    let reads = prep_needs_reads(&locus, prep.as_ref()).then_some(bag);
    SubItemOut {
        call: None,
        hemi,
        locals,
        participant: Some(PoolParticipant {
            orig_idx,
            locus,
            ref_ctx,
            reads,
            weights,
            own_local_count,
            prep,
        }),
        dbg_timing,
    }
}

impl SrDeconvState {
    /// Builds the catalogue degenerate-motif families once across all loci.
    #[must_use]
    pub fn new<'a>(loci: impl Iterator<Item = &'a LocusSpec>) -> Self {
        Self {
            fams: catalogue_families(loci),
            params: ParamPool::default(),
            all_locals: Vec::new(),
            participants: Vec::new(),
            dbg_timings: Vec::new(),
        }
    }

    /// Processes one owned Pass-2 sub-batch in parallel using the already-locked `locked_eta`.
    /// Quiescent loci (`weights.is_empty()`) are finalized immediately and their `ReadBag`s and
    /// `ShortPrep`s dropped; pool participants are retained in original catalog order.
    pub fn process_owned_subbatch(
        &mut self,
        base_idx: usize,
        items: Vec<(LocusSpec, LocusRefContext, ReadBag)>,
        cfg: &GenotypeConfig,
        locked_eta: f64,
    ) -> SrBatchOut {
        let eta = locked_eta.clamp(0.05, 1.0);
        let ctx = (cfg, &self.fams, &self.params, eta);
        let out: Vec<SubItemOut> = items
            .into_par_iter()
            .enumerate()
            .map_init(DecompScratch::new, |scratch, (offset, item)| {
                process_one_locus(base_idx + offset, item, ctx, scratch)
            })
            .collect();
        let mut calls = Vec::with_capacity(out.len());
        let mut hemi = Vec::with_capacity(out.len());
        for item in out {
            calls.push(item.call);
            hemi.push(item.hemi);
            if let Some(loc) = item.locals {
                self.all_locals.push(loc);
            }
            if let Some(p) = item.participant {
                self.participants.push(p);
            }
            if let Some(t) = item.dbg_timing {
                self.dbg_timings.push(t);
            }
        }
        SrBatchOut { calls, hemi }
    }

    /// Deconvolves the global pool across retained participants, runs `POOL_SHARED` widening,
    /// merges calls into original catalog order, and runs global `mark_hemizygous` + `catalog_mc`.
    #[must_use]
    pub fn finish_all(
        mut self,
        mut calls: Vec<Option<LocusCall>>,
        hemi: &[HemiSummary],
        cfg: &GenotypeConfig,
        pool: &GlobalIrrPool,
    ) -> Vec<LocusCall> {
        let total_loci = calls.len();
        let merged = pool_with_local_pairs(pool, &self.all_locals);
        let eta = pool.capture_efficiency.clamp(0.05, 1.0);
        if !self.participants.is_empty() {
            let p_calls = solve_participants(&mut self.participants, &self.fams, &merged, cfg, eta);
            for (p, call) in self.participants.into_iter().zip(p_calls) {
                if let Some(slot) = calls.get_mut(p.orig_idx) {
                    *slot = Some(call);
                }
            }
        }
        emit_slowest_loci(self.dbg_timings, total_loci);
        let mut final_calls: Vec<LocusCall> = calls.into_iter().flatten().collect();
        if cfg.assay == AssayMode::Wgs {
            let ok: Vec<_> = hemi.iter().map(|h| h.eligible).collect();
            let gc: Vec<_> = hemi.iter().map(|h| h.flank_gc).collect();
            hemizygous::mark_hemizygous(&mut final_calls, &ok, &gc, &cfg.short_model.hemizygous);
        }
        catalog_mc::report(final_calls, cfg.short_model.catalog_mc)
    }
}

fn solve_participants(
    participants: &mut [PoolParticipant],
    fams: &Families,
    merged: &GlobalIrrPool,
    cfg: &GenotypeConfig,
    eta: f64,
) -> Vec<LocusCall> {
    let mut weights: Vec<BTreeMap<Vec<u8>, f64>> = participants
        .iter_mut()
        .map(|p| std::mem::take(&mut p.weights))
        .collect();
    let preps: Vec<Option<ShortPrep>> = participants.iter_mut().map(|p| p.prep.take()).collect();
    let allocs = if merged.counts_by_motif.is_empty() {
        vec![BTreeMap::new(); participants.len()]
    } else {
        deconvolve_participants(participants, fams, merged, cfg, (&mut weights, &preps, eta))
    };
    let (kept, facts) = (allocs.clone(), pool_shared::prep_facts(&preps));
    let rerun = pool_shared::rerun_preps(&kept, &preps, cfg);
    let calls: Vec<LocusCall> = participants
        .par_iter()
        .zip(allocs)
        .zip(preps)
        .map(|((src, extra_counts), prep)| {
            let alloc = AllocatedIrrEvidence {
                extra_counts,
                capture_efficiency: eta,
            };
            let need = prep_needs_reads(src.locus(), prep.as_ref());
            with_locus_input(src, need, |inp| {
                genotype_locus_internal(inp, cfg, &alloc, prep)
            })
        })
        .collect();
    pool_shared::flag_shared(participants, cfg, (&kept, &facts, eta), (calls, rerun))
}

type WeightMaps = Vec<BTreeMap<Vec<u8>, f64>>;

fn deconvolve_participants(
    participants: &[PoolParticipant],
    fams: &Families,
    merged: &GlobalIrrPool,
    cfg: &GenotypeConfig,
    (weights, preps, eta): (&mut WeightMaps, &[Option<ShortPrep>], f64),
) -> Vec<BTreeMap<Vec<u8>, u32>> {
    pool_split::claim_orphan_families(fams, merged, weights);
    let caps: Vec<Option<f64>> = preps
        .iter()
        .zip(participants)
        .map(|(p, part)| {
            p.as_ref()
                .and_then(|p| source_cap(p, eta))
                .map(|c| c.max(part.own_local_count))
        })
        .collect();
    let bg: Vec<Option<f64>> = participants
        .iter()
        .map(|p| pool_only::capture_background(&p.locus, cfg.assay, &cfg.short_model))
        .collect();
    let split = |w: &[BTreeMap<Vec<u8>, f64>]| {
        pool_split::cap_allocs(partition_pool_by_weights(merged, w), &caps, &bg)
    };
    let allocs = split(weights);
    let shared: BTreeSet<&Vec<u8>> = merged
        .counts_by_motif
        .keys()
        .filter(|m| weights.iter().filter(|w| w.contains_key(*m)).count() >= 2)
        .collect();
    if shared.is_empty() {
        return allocs;
    }
    let max_iters = cfg.short_model.shared_pool_max_iters;
    let allocs = iterate_to_fixed_point(allocs, max_iters, |allocs, last| {
        let ctx = (preps, &shared);
        *weights = refine_shared_weights(participants, cfg, (allocs, last, eta), weights, ctx);
        split(weights)
    });
    pool_split::dbg_allocs(
        participants.iter().map(LocusSource::locus),
        weights,
        &allocs,
    );
    allocs
}
