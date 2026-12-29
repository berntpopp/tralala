//! Compound catalogue loci sized per counted segment (`"compound"` JSON section).
//!
//! `HD_HTT (CAG)n CAACAGCCGCCA (CCG)n` sized as one interval needs reads enclosing every
//! segment: a 40 CAG + 10 CCG allele (162 bp) is past 150 bp reads and sat on partial and
//! spanning evidence (sim R71 `28/50 -> 28/68`). When the whole call's longest allele may be
//! longer than a read encloses, the locus is split at its short literals like a long-literal
//! locus (`split.rs`): each segment fits a read with the literal as its flank, as
//! `ExpansionHunter` sizes segments, and the segment calls are summed.

use std::cmp::Reverse;
use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use super::{AllocatedIrrEvidence, GenotypeConfig, LocusHarvestInput, SampleProfile, split};
use crate::genotype::pool_split::apportion_counts;
use crate::genotype::read_evidence::{self, PoolEvidence};
use crate::genotype::types::{CalledAllele, LocusCall, LocusJob};
use crate::num::{f64_to_u32_clamped, usize_to_f64};

/// The `"compound"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct CompoundSplitParams {
    /// Shortest interior literal a compound locus is split at once its whole interval is past
    /// what reads enclose (`12`, `HD_HTT`; `0` off). Literals of `split_literal_bp` always split.
    /// Shorter flanks anchor poorly: `SCA17` (9 bp) and `RUNX2` (3 bp) split lost 10-12 units.
    pub min_literal_bp: usize,
    /// `no_reads.slid_anchor_max_tract_frac` within a segment (`1.0`: every read shorter than
    /// the segment's reference tract is tested). A segment's flank holds its sibling segments,
    /// so a read starting in one slid its flank by any share of a short tract (ws-38: HTT CCG
    /// 7 -> 4 of 7, 57 %, past the locus-wide 0.5; sim htt30 se100 TRGT 20/22 called 24/29).
    pub segment_slid_anchor_max_tract_frac: f64,
}

impl CompoundSplitParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        min_literal_bp: 12,
        segment_slid_anchor_max_tract_frac: 1.0,
    };

    /// Validation rules.
    pub(crate) fn rules(self) -> [(&'static str, bool); 1] {
        let ok = (0.0..=1.0).contains(&self.segment_slid_anchor_max_tract_frac);
        [("0 <= compound.segment_slid_anchor_max_tract_frac <= 1", ok)]
    }
}

impl Default for CompoundSplitParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// Open-expansion support of one split tract used to weight pooled `IRR`s across sibling tracts.
fn tract_open_support(call: &LocusCall) -> f64 {
    f64::from(call.read_counts.anchored_irr)
        + if call.lower_bound_bp.is_some() {
            1.0
        } else {
            0.0
        }
}

/// Distributes `alloc.extra_counts` across split tracts matching each motif, weighted by
/// `1e-3 + tract_open_support`.
fn apportion_tract_irrs(
    parts: &[split::TractPart],
    tracts: &[LocusCall],
    alloc: &AllocatedIrrEvidence,
) -> Vec<BTreeMap<Vec<u8>, u32>> {
    let mut per_tract = vec![BTreeMap::new(); parts.len()];
    for (motif, &cnt) in &alloc.extra_counts {
        if cnt == 0 {
            continue;
        }
        let mut eligible: Vec<usize> = parts
            .iter()
            .enumerate()
            .filter(|(_, p)| {
                p.locus.canonical_motifs.iter().any(|m| m == motif)
                    || p.locus.degenerate_families().contains_key(motif)
            })
            .map(|(k, _)| k)
            .collect();
        if eligible.is_empty() {
            eligible = (0..parts.len()).collect();
        }
        let weights: Vec<(usize, f64)> = eligible
            .into_iter()
            .map(|k| (k, 1e-3 + tract_open_support(&tracts[k])))
            .collect();
        let sum_w: f64 = weights.iter().map(|w| w.1).sum();
        let shares: Vec<(usize, f64)> = weights.into_iter().map(|(k, w)| (k, w / sum_w)).collect();
        for (k, c) in apportion_counts(cnt, &shares) {
            per_tract[k].insert(motif.clone(), c);
        }
    }
    per_tract
}

/// Merges per-tract [`PoolEvidence`] summaries across sibling tracts.
fn merge_pool_evidence(tracts: &[LocusCall]) -> Option<PoolEvidence> {
    let mut by_motif: BTreeMap<String, (u32, u32)> = BTreeMap::new();
    for ev in tracts.iter().filter_map(|t| t.pool_evidence.as_ref()) {
        let entry = by_motif
            .entry(ev.motif.clone())
            .or_insert((0, ev.min_units));
        entry.0 = entry.0.saturating_add(ev.pairs);
        entry.1 = entry.1.min(ev.min_units);
    }
    let (motif, (pairs, min_units)) = by_motif.into_iter().max_by(|a, b| {
        a.1.0
            .cmp(&b.1.0)
            .then_with(|| Reverse(&a.0).cmp(&Reverse(&b.0)))
    })?;
    Some(PoolEvidence {
        pairs,
        motif,
        min_units,
    })
}

/// Per-tract calls of a catalogue locus split at interior literals of at least
/// `min_literal_bp`, with the literals; `None` when it does not split.
fn tract_calls(
    inp: LocusHarvestInput<'_>,
    (cfg, alloc): (&GenotypeConfig, &AllocatedIrrEvidence),
    min_literal_bp: usize,
) -> Option<(Vec<LocusCall>, Vec<Vec<u8>>)> {
    let (parts, literals) = split::split_at_long_literals(inp.locus, inp.ref_ctx, min_literal_bp)?;
    // A segment's flank holds its sibling tracts, whose sample length is not the reference's:
    // the flank realigner scored it as fixed flank (HTT 17 CAG vs 19: 7 CCG moved to 5).
    // ponytail: off on both sides, so the outer (true reference) flanks also lose the realigner;
    // gate only the inner sides if compound loci show short-anchor errors.
    let mut cfg = *cfg;
    cfg.short_model.flank_realign.mode = super::flank_realign::FlankRealignMode::Off;
    cfg.short_model
        .sink_gate
        .no_reads
        .slid_anchor_max_tract_frac = cfg.short_model.compound.segment_slid_anchor_max_tract_frac;
    let base_alloc = AllocatedIrrEvidence {
        extra_counts: BTreeMap::new(),
        capture_efficiency: alloc.capture_efficiency,
    };
    let mut tracts: Vec<LocusCall> = parts
        .iter()
        .map(|p| {
            let sub = LocusHarvestInput {
                locus: &p.locus,
                ref_ctx: &p.ref_ctx,
                reads: inp.reads,
            };
            super::genotype_locus_internal(sub, &cfg, &base_alloc, None)
        })
        .collect();
    if !alloc.extra_counts.is_empty() {
        for (k, (p, extra)) in parts
            .iter()
            .zip(apportion_tract_irrs(&parts, &tracts, alloc))
            .enumerate()
        {
            if !extra.is_empty() {
                let sub = LocusHarvestInput {
                    locus: &p.locus,
                    ref_ctx: &p.ref_ctx,
                    reads: inp.reads,
                };
                let tract_alloc = AllocatedIrrEvidence {
                    extra_counts: extra,
                    capture_efficiency: alloc.capture_efficiency,
                };
                tracts[k] = super::genotype_locus_internal(sub, &cfg, &tract_alloc, None);
            }
        }
    }
    Some((tracts, literals))
}

/// Catalogue loci with an interior literal of at least `min_literal_bp` genotyped per tract
/// (`split.rs`); the parent itself is not genotyped.
pub(super) fn genotype_split_tracts(
    inp: LocusHarvestInput<'_>,
    (cfg, alloc): (&GenotypeConfig, &AllocatedIrrEvidence),
    job: &LocusJob<'_>,
    min_literal_bp: usize,
) -> Option<LocusCall> {
    let (tracts, literals) = tract_calls(inp, (cfg, alloc), min_literal_bp)?;
    let mut call =
        split::merge_tract_calls(job, &tracts, &literals, (cfg.short_model.unphased_gq, None))?;
    let p = &cfg.short_model.read_evidence;
    call.read_evidence = read_evidence::merge_tracts(&tracts, &job.locus.motifs_ref_oriented, p);
    call.pool_evidence = merge_pool_evidence(&tracts);
    Some(call)
}

/// Whether the longest of `alleles` at its upper `REPCI` plus an anchor on each side is longer
/// than a read.
fn past_enclosing(alleles: &[CalledAllele], motif_len: u32, read_len: f64, anchor: usize) -> bool {
    let top = alleles
        .iter()
        .map(|a| {
            let extra = a.ci_hi.saturating_sub(a.repcn).saturating_mul(motif_len);
            a.allele_bp.saturating_add(extra)
        })
        .max()
        .unwrap_or(0);
    let room = f64_to_u32_clamped(read_len - 2.0 * usize_to_f64(anchor));
    top > room
}

/// Per-motif counts of the shorter allele of a diploid whole call when it is tight and fits a
/// read (`room`: read length, anchor): reads enclose it, so the segment pairing is known.
fn enclosed_short(whole: &LocusCall, motif_len: u32, room: (f64, usize)) -> Option<&[u32]> {
    let a = whole.alleles.iter().min_by_key(|a| a.allele_bp)?;
    let fits = !past_enclosing(std::slice::from_ref(a), motif_len, room.0, room.1);
    (whole.alleles.len() == 2 && !a.motif_counts.is_empty() && a.ci_lo == a.ci_hi && fits)
        .then_some(a.motif_counts.as_slice())
}

/// The whole-interval call `whole`, or the per-segment one when `whole` may be past what reads
/// enclose, is not open (`LowerBound`, `PoolOnly`), the locus splits at a short literal and every segment call fits a read. A segment
/// past a read is better sized by the whole-interval spanning and `IRR` model (HTT 13/83 native
/// split went 20/90 -> 20/128).
pub(super) fn resize_compound(
    inp: LocusHarvestInput<'_>,
    (cfg, alloc): (&GenotypeConfig, &AllocatedIrrEvidence),
    (job, profile): (&LocusJob<'_>, &SampleProfile),
    (whole, window_gq): (LocusCall, u32),
) -> LocusCall {
    let p = &cfg.short_model;
    let min_lit = p.compound.min_literal_bp;
    let past = |c: &LocusCall, motif_len: u32| {
        past_enclosing(
            &c.alleles,
            motif_len,
            profile.mean_read_len,
            p.enclosing_min_anchor_bp,
        )
    };
    // An open whole call (lower bound, pool-only) keeps its length: pooled `IRR`s reach the
    // first segment only, so a segment would close the expansion short.
    let open = whole.lower_bound_bp.is_some()
        || whole
            .str_flags
            .iter()
            .any(|f| f == super::pool_only::POOL_ONLY_FLAG);
    if open
        || min_lit == 0
        || min_lit >= p.split_literal_bp
        || !past(&whole, inp.locus.primary_motif_len)
    {
        return whole;
    }
    let Some((tracts, literals)) = tract_calls(inp, (cfg, alloc), min_lit) else {
        return whole;
    };
    if tracts.iter().any(|t| {
        past(
            t,
            t.motifs_ref
                .first()
                .map_or(0, |m| u32::try_from(m.len()).unwrap_or(0)),
        )
    }) {
        return whole;
    }
    let room = (profile.mean_read_len, p.enclosing_min_anchor_bp);
    let phased = enclosed_short(&whole, inp.locus.primary_motif_len, room);
    // The size-window GQ: the split re-sizes the segments, the whole call only pairs them.
    let whole_gq = window_gq.max(p.unphased_gq);
    let pairing_from_whole = phased.is_some();
    let Some(mut c) = split::merge_tract_calls(job, &tracts, &literals, (p.unphased_gq, phased))
    else {
        return whole;
    };
    // The pairing comes from the whole call, so it is no surer than that call.
    if pairing_from_whole {
        c.gq = c.gq.min(whole_gq);
    }
    // The whole call saw every read of the interval: its evidence and counts stand for the
    // resized call (a read enclosing one segment is a partial of the other: counted twice).
    (c.read_evidence, c.pool_evidence) = (whole.read_evidence, whole.pool_evidence);
    c.read_counts = whole.read_counts;
    c
}

#[cfg(test)]
mod tests {
    use super::past_enclosing;
    use crate::genotype::types::CalledAllele;

    fn call(alleles: &[(u32, u32, u32)]) -> Vec<CalledAllele> {
        alleles
            .iter()
            .map(|&(repcn, ci_hi, allele_bp)| CalledAllele {
                repcn,
                ci_lo: repcn,
                ci_hi,
                allele_bp,
                motif_counts: Vec::new(),
                branch_id: "default".to_owned(),
                alt_seq: None,
                class_resolved: true,
                purity: None,
                somatic_sd: None,
                cpg_meth: None,
                spread: None,
                km_sized: false,
            })
            .collect()
    }

    /// 150 bp reads, 5 bp anchors: room for 140 bp; the upper `REPCI` counts.
    #[test]
    fn past_enclosing_uses_the_upper_ci_of_the_longest_allele() {
        assert!(!past_enclosing(
            &call(&[(25, 25, 87), (46, 46, 140)]),
            3,
            150.0,
            5
        ));
        assert!(past_enclosing(
            &call(&[(25, 25, 87), (46, 47, 140)]),
            3,
            150.0,
            5
        ));
        assert!(past_enclosing(
            &call(&[(54, 54, 162), (25, 25, 87)]),
            3,
            150.0,
            5
        ));
        assert!(!past_enclosing(&call(&[]), 3, 150.0, 5));
    }
}

#[cfg(test)]
#[path = "compound_split_tests.rs"]
mod resize_tests;
