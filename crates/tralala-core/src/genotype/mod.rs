//! Unified short-read, long-read, and targeted `Amplicon`/`Cas9` repeat genotyping engine.

pub mod amplicon;
mod background;
mod branch_calib;
pub mod calibrate;
mod flank_depth;
pub mod fragment;
mod fragment_anchor;
mod fragment_span;
mod insert_kde;
pub mod long;
pub(crate) mod long_phase;
mod mate_merge;
pub mod params;
mod posterior;
mod repeat_piece;
mod segment_states;
pub mod short;
mod short_grid;
mod short_rates;
mod split;
pub mod types;
mod unit_kmers;
mod weak_anchor;

use std::collections::{BTreeMap, BTreeSet};

use rayon::prelude::*;

pub use calibrate::SampleProfile;
pub use params::ShortModelParams;
pub use types::{
    AssayMode, CalledAllele, EvidenceCounts, GenotypeConfig, GlobalIrrPool, LocusCall,
    LocusRefContext, PcrMode, RawReadRecord, TechMode, UnitSpread, sort_coupled_alleles,
};

use crate::automaton::DecompScratch;
use crate::catalog::LocusSpec;
use crate::genotype::amplicon::genotype_amplicon_locus;
use crate::genotype::fragment::{ClassifiedFragments, reconcile_and_classify_short_capped};
use crate::genotype::long::genotype_long_locus;
use crate::genotype::short::{AllocatedIrrEvidence, genotype_short_locus};
use crate::genotype::types::LocusJob;
use crate::num::{f64_to_u32_clamped, u32_to_f64, usize_to_f64};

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
}

fn genotype_locus_internal(
    inp: LocusHarvestInput<'_>,
    cfg: &GenotypeConfig,
    alloc: &AllocatedIrrEvidence,
    prep: Option<ShortPrep>,
) -> LocusCall {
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
    };

    if matches!(profile.assay, AssayMode::Amplicon | AssayMode::Cas9) {
        return genotype_amplicon_locus(&job, &profile);
    }
    if profile.tech.is_long_read() {
        return genotype_long_locus(&job, &profile);
    }
    if let Some(call) = genotype_split_tracts(inp, cfg, alloc, &job) {
        return call;
    }
    genotype_short_locus(&job, &profile, alloc, pre)
}

/// Catalogue loci with a long interior literal are genotyped per tract (`split.rs`); the
/// parent itself is not genotyped.
fn genotype_split_tracts(
    inp: LocusHarvestInput<'_>,
    cfg: &GenotypeConfig,
    alloc: &AllocatedIrrEvidence,
    job: &LocusJob<'_>,
) -> Option<LocusCall> {
    let p = &cfg.short_model;
    let (parts, literals) =
        split::split_at_long_literals(inp.locus, inp.ref_ctx, p.split_literal_bp)?;
    // ponytail: the pooled IRR allocation goes to the first tract only.
    let none = AllocatedIrrEvidence::default();
    let tracts: Vec<LocusCall> = parts
        .iter()
        .enumerate()
        .map(|(k, p)| {
            let sub = LocusHarvestInput {
                locus: &p.locus,
                ref_ctx: &p.ref_ctx,
                reads: inp.reads,
            };
            genotype_locus_internal(sub, cfg, if k == 0 { alloc } else { &none }, None)
        })
        .collect();
    split::merge_tract_calls(job, &tracts, &literals, p.unphased_gq)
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
/// the locus's local pure-pair qnames and its ultra-deep thinning ratio.
fn initial_locus_motif_weights(
    inp: &LocusHarvestInput<'_>,
    cfg: &GenotypeConfig,
    scratch: &mut DecompScratch,
) -> (BTreeMap<Vec<u8>, f64>, LocalPairs, f64, Option<ShortPrep>) {
    let mut weights = BTreeMap::new();
    let ploidy = inp.locus.ploidy_for_sex(cfg.sex);
    let profile = SampleProfile::calibrate(inp.reads, inp.locus, inp.ref_ctx, ploidy, cfg);
    // Amplicon/Cas9 pairs stay with that locus: lent to the pool, a same-motif neighbour with one
    // stray anchored IRR would take a full mutation's pairs (the amplicon model never uses them).
    if profile.tech.is_long_read() || matches!(profile.assay, AssayMode::Amplicon | AssayMode::Cas9)
    {
        return (weights, BTreeMap::new(), 1.0, None);
    }
    let (mut frags, thin_ratio) =
        reconcile_and_classify_short_capped(inp.reads, inp.locus, inp.ref_ctx, &profile, scratch);
    let locals = std::mem::take(&mut frags.local_paired_irrs);
    // The io layer keeps a locus's pure pairs out of the pool; an absent locus hands them back.
    if ploidy == 0 {
        return (weights, locals, thin_ratio, None);
    }
    let inv_ratio = 1.0 / thin_ratio.max(1e-6);
    for a in &frags.anchored_irrs {
        *weights.entry(a.canonical_motif.clone()).or_insert(0.0) += inv_ratio;
    }
    let prep = ShortPrep {
        profile,
        frags,
        thin_ratio,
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

fn partition_pool_by_weights(
    pool: &GlobalIrrPool,
    per_locus_weights: &[BTreeMap<Vec<u8>, f64>],
) -> Vec<BTreeMap<Vec<u8>, u32>> {
    let n = per_locus_weights.len();
    let mut out = vec![BTreeMap::new(); n];
    for (motif, &total_cnt) in &pool.counts_by_motif {
        if total_cnt == 0 {
            continue;
        }
        let sum_w: f64 = per_locus_weights
            .iter()
            .filter_map(|m| m.get(motif).copied())
            .sum();
        if sum_w <= 0.0 {
            continue;
        }
        let shares: Vec<(usize, f64)> = per_locus_weights
            .iter()
            .enumerate()
            .filter_map(|(i, m)| m.get(motif).filter(|&&w| w > 0.0).map(|&w| (i, w / sum_w)))
            .collect();
        for (i, c) in apportion_counts(total_cnt, &shares) {
            out[i].insert(motif.clone(), c);
        }
    }
    out
}

/// Largest-remainder split of `total` by `shares` (fractions summing to 1): the parts sum to
/// `total` exactly, so a shared `IRR` is neither duplicated nor dropped by rounding.
fn apportion_counts(total: u32, shares: &[(usize, f64)]) -> Vec<(usize, u32)> {
    let mut parts: Vec<(usize, u32, f64)> = shares
        .iter()
        .map(|&(i, s)| {
            let exact = u32_to_f64(total) * s;
            let floor = f64_to_u32_clamped(exact.floor());
            (i, floor, exact - u32_to_f64(floor))
        })
        .collect();
    let assigned: u32 = parts.iter().map(|p| p.1).sum();
    let mut order: Vec<usize> = (0..parts.len()).collect();
    order.sort_by(|&a, &b| parts[b].2.total_cmp(&parts[a].2).then(a.cmp(&b)));
    for &k in order
        .iter()
        .take(usize::try_from(total.saturating_sub(assigned)).unwrap_or(0))
    {
        parts[k].1 += 1;
    }
    parts
        .into_iter()
        .filter(|p| p.1 > 0)
        .map(|(i, c, _)| (i, c))
        .collect()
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
        .map(|a| prof.expected_excess_span(a.allele_bp))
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
    deconvolve_with_preps(inputs, cfg, pool).0
}

type Allocs = Vec<BTreeMap<Vec<u8>, u32>>;

/// One refine pass over every locus holding a shared motif; the others keep their whole share
/// whatever their weight, so they are skipped. `last` is the allocation behind `weights`
/// (`None` for pass-1 weights): a locus whose share did not change keeps its weight.
fn refine_shared_weights(
    inputs: &[LocusHarvestInput<'_>],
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
        .map(|((((i, &inp), alloc), wmap), prep)| {
            let same = last.is_some_and(|l| l[i] == *alloc);
            if !same && wmap.keys().any(|m| shared.contains(m)) {
                refine_shared_locus_weight(inp, cfg, (alloc, eta), wmap.clone(), prep.as_ref())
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

fn deconvolve_with_preps(
    inputs: &[LocusHarvestInput<'_>],
    cfg: &GenotypeConfig,
    pool: &GlobalIrrPool,
) -> (Allocs, Vec<Option<ShortPrep>>) {
    let n = inputs.len();
    if n == 0 {
        return (Vec::new(), Vec::new());
    }
    let (weights, (locals, preps)): Pass1 = inputs
        .par_iter()
        .map_init(DecompScratch::new, |scratch, inp| {
            let (w, pairs, ratio, prep) = initial_locus_motif_weights(inp, cfg, scratch);
            (w, ((pairs, ratio), prep))
        })
        .unzip();
    let pool = &pool_with_local_pairs(pool, &locals);
    if pool.counts_by_motif.is_empty() {
        return (vec![BTreeMap::new(); n], preps);
    }
    let allocs = partition_pool_by_weights(pool, &weights);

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
    let eta = pool.capture_efficiency.clamp(0.05, 1.0);
    let mut weights = weights;
    let max_iters = cfg.short_model.shared_pool_max_iters;
    let allocs = iterate_to_fixed_point(allocs, max_iters, |allocs, last| {
        let ctx = (&preps[..], &shared);
        weights = refine_shared_weights(inputs, cfg, (allocs, last, eta), &weights, ctx);
        partition_pool_by_weights(pool, &weights)
    });
    (allocs, preps)
}

/// Genotypes a batch of loci with automatic `GlobalIrrPool` deconvolution.
#[must_use]
pub fn genotype_batch_with_irr_deconv(
    inputs: &[LocusHarvestInput<'_>],
    cfg: &GenotypeConfig,
    pool: &GlobalIrrPool,
) -> Vec<LocusCall> {
    let (allocs, preps) = deconvolve_with_preps(inputs, cfg, pool);
    let eta = pool.capture_efficiency.clamp(0.05, 1.0);
    inputs
        .par_iter()
        .zip(allocs)
        .zip(preps)
        .map(|((&inp, extra_counts), prep)| {
            let alloc = AllocatedIrrEvidence {
                extra_counts,
                capture_efficiency: eta,
            };
            genotype_locus_internal(inp, cfg, &alloc, prep)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use super::{
        Allocs, GenotypeConfig, LocusHarvestInput, LocusRefContext, apportion_counts,
        initial_locus_motif_weights, iterate_to_fixed_point, refine_shared_locus_weight,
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
            })
            .collect();
        let frags = ClassifiedFragments {
            flanking_partials: vec![FlankingPartialFrag {
                min_units: 20,
                overhang_bp: 100,
                mapq: 60,
                branch_id: "b7".to_owned(),
                segments: Vec::new(),
                far_llrs: Vec::new(),
                closes_count: false,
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
        let prep = initial_locus_motif_weights(&inp, &cfg, &mut DecompScratch::new()).3;
        let wmap = BTreeMap::from([(canonical_motif(b"CAG"), 1.0)]);
        let alloc = BTreeMap::from([(canonical_motif(b"CAG"), 7)]);
        let reused =
            refine_shared_locus_weight(inp, &cfg, (&alloc, 0.8), wmap.clone(), prep.as_ref());
        let fresh = refine_shared_locus_weight(inp, &cfg, (&alloc, 0.8), wmap, None);
        match (prep, reused == fresh) {
            (Some(_), true) if reused.values().all(|&w| w > 0.25) => Ok(()),
            (p, _) => Err(format!(
                "prep {}, reused {reused:?}, fresh {fresh:?}",
                p.is_some()
            )),
        }
    }

    /// A pure-repeat pair whose only anchor is a few flank bases on a MAPQ-2 read (GLS `.c2.1:338`
    /// parked at the locus, its mate on another CAG tract) is a paired IRR, not a partial.
    #[test]
    fn a_weakly_anchored_pure_pair_is_a_paired_irr() -> Result<(), String> {
        let lf = b"ACGTTGCATGACCTAGGTCA".repeat(30);
        let rf = b"TTGACCGATCAGGTACCATG".repeat(30);
        let locus = parse_trgt_catalog("chr1\t600\t660\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
            .map_err(|e| e.to_string())?
            .remove(0);
        let hap = [lf.as_slice(), &b"CAG".repeat(20), &rf].concat();
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &hap).map_err(|e| e.to_string())?;
        let mut reads: Vec<RawReadRecord> = (0..hap.len() - 400)
            .step_by(7)
            .flat_map(|h| fr_pair(&hap, (h, 400, 0)))
            .collect();
        let anchored = [&lf[588..], b"CAG".repeat(46).as_slice()].concat();
        let calls = |mapq: u8, reads: &mut Vec<RawReadRecord>| {
            let q = |seq: &[u8], pos0, flag| RawReadRecord {
                qname: b"weak".to_vec(),
                mapq,
                next_ref_id: i32::from(flag == 0x41),
                ..mate(seq, pos0, flag)
            };
            reads.extend([
                q(&anchored, 588, 0x41),
                RawReadRecord {
                    ref_id: 1,
                    ..q(&b"CAG".repeat(50), 9_000, 0x81)
                },
            ]);
            let (locus, ref_ctx) = (&locus, &ref_ctx);
            let inp = LocusHarvestInput {
                locus,
                ref_ctx,
                reads,
            };
            let cfg = GenotypeConfig::default();
            let locals = initial_locus_motif_weights(&inp, &cfg, &mut DecompScratch::new()).1;
            reads.truncate(reads.len() - 2);
            locals.values().any(|s| s.contains(b"weak".as_slice()))
        };
        // MAPQ 2 cannot place the pair; MAPQ 60 makes it an anchored IRR, not a paired one.
        match (calls(2, &mut reads), calls(60, &mut reads)) {
            (true, false) => Ok(()),
            got => Err(format!("weak / confident in the paired-IRR pool: {got:?}")),
        }
    }
}
