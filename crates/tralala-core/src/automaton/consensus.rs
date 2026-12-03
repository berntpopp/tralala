//! Motif-guided base-quality-weighted unit-by-unit haplotype consensus builder.

use std::collections::BTreeMap;

use crate::automaton::decomposer::{LongConsensusParams, decompose_branch_with_spans};
use crate::automaton::grammar_path::grammar_path;
use crate::automaton::variant_scan::UnitSpanRecord;
use crate::automaton::{
    DecompScratch, PackSliceView, assemble_pack_segments_to_ref_plus, orient_slice_to_pack,
};
use crate::catalog::{ClassBranch, CompiledSegment, LocusSpec, SegmentLengthPrior, UnitDef};
use crate::error::CoreError;
use crate::num::usize_to_f64;

#[path = "consensus_edge.rs"]
mod edge;
#[path = "consensus_slot.rs"]
mod slot;
use slot::UnitPileupSlot;

/// Single spanning repeat slice observation for a phased haplotype cluster.
#[derive(Debug, Clone, Copy)]
pub struct ConsensusRead<'a> {
    /// Repeat slice oriented on the `+` reference strand.
    pub seq_ref_plus: &'a [u8],
    /// Optional per-base Phred quality scores (`0..=93`, same length as `seq_ref_plus`).
    pub quals_ref_plus: Option<&'a [u8]>,
}

/// Assembled motif-guided haplotype consensus sequence on the `+` reference strand.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ConsensusAllele {
    /// Consensus sequence on the `+` reference strand.
    pub seq_ref_plus: Vec<u8>,
    /// Per-base consensus Phred quality (`0..=93`) on the `+` reference strand.
    pub quals_ref_plus: Vec<u8>,
    /// Target clinical `repcn` unit count materialized by this consensus.
    pub target_units: u32,
    /// Number of cluster reads incorporated into the consensus.
    pub supporting_reads: usize,
}

fn pick_primary_start_unit(num_units: usize, start_ln: &[f64]) -> usize {
    let mut best_u = 0_usize;
    let mut best_val = start_ln.first().copied().unwrap_or(f64::NEG_INFINITY);
    for (u, &val) in start_ln.iter().enumerate().take(num_units).skip(1) {
        if val > best_val {
            best_val = val;
            best_u = u;
        }
    }
    best_u
}

fn allocate_segment_targets(
    branch: &ClassBranch,
    target_units: u32,
    per_read_seg_counts: &[Vec<u32>],
) -> Vec<u32> {
    let m = branch.segments.len();
    let mut targets = vec![0_u32; m];
    let mut fixed_counted_sum = 0_u32;
    let mut counted_rep_indices = Vec::new();
    let free = |(s, &c): (&CompiledSegment, &bool)| {
        c && matches!(s, CompiledSegment::Repeat { length_prior, .. }
            if !matches!(length_prior, SegmentLengthPrior::Fixed(_)))
    };
    let pin = per_read_seg_counts.is_empty()
        && branch.segments.iter().zip(&branch.counted_mask).any(free);

    for (s_i, seg) in branch.segments.iter().enumerate() {
        let is_c = branch.counted_mask.get(s_i).copied().unwrap_or(false);
        match seg {
            CompiledSegment::Fixed { counted_units, .. } if is_c => {
                fixed_counted_sum += *counted_units;
            }
            CompiledSegment::Array { unit_indices, .. } => {
                let c = u32::try_from(unit_indices.len()).unwrap_or(0);
                targets[s_i] = c;
                if is_c {
                    fixed_counted_sum += c;
                }
            }
            // A read-less fixed-length repeat (`RCPS_EIF4A3` `B A` suffix) keeps its length
            // when a free counted repeat takes the rest (all-fixed `FMR1` `hprc_*`: none does).
            CompiledSegment::Repeat {
                length_prior: SegmentLengthPrior::Fixed(v),
                ..
            } if pin => {
                targets[s_i] = *v;
                if is_c {
                    fixed_counted_sum += *v;
                }
            }
            CompiledSegment::Repeat { length_prior, .. } => {
                let mut col: Vec<u32> = per_read_seg_counts
                    .iter()
                    .filter_map(|v| v.get(s_i).copied())
                    .collect();
                col.sort_unstable();
                targets[s_i] = col.get(col.len() >> 1).copied().unwrap_or(1);
                if is_c {
                    counted_rep_indices.push((s_i, length_prior.bounds().0));
                }
            }
            _ => {}
        }
    }
    reconcile_counted_repeats(
        &mut targets,
        &counted_rep_indices,
        target_units,
        fixed_counted_sum,
    );
    targets
}

fn reconcile_counted_repeats(
    targets: &mut [u32],
    counted_reps: &[(usize, u32)],
    target_units: u32,
    fixed_sum: u32,
) {
    let Some(&(first, _)) = counted_reps.first() else {
        return;
    };
    let desired_rep_sum = target_units.saturating_sub(fixed_sum);
    let cur_sum: u32 = counted_reps.iter().map(|&(i, _)| targets[i]).sum();
    if cur_sum == desired_rep_sum {
        return;
    }
    if cur_sum == 0 {
        targets[first] = desired_rep_sum;
        return;
    }
    // Adjust largest repeat segment to hit `desired_rep_sum` exactly without phase-slipping.
    let largest_seg = (counted_reps.iter().map(|&(i, _)| i))
        .max_by_key(|&i| targets[i])
        .unwrap_or(first);
    if desired_rep_sum > cur_sum {
        targets[largest_seg] += desired_rep_sum - cur_sum;
        return;
    }
    // A surplus first spares each segment's class minimum (`FAME3` 5 `TTCAT`, #90), last first.
    let mut deficit = cur_sum - desired_rep_sum;
    for keep in [true, false] {
        for &(idx, floor) in counted_reps.iter().rev() {
            let take = (targets[idx] - floor.min(targets[idx]) * u32::from(keep)).min(deficit);
            targets[idx] -= take;
            deficit -= take;
        }
    }
}

fn map_read_unit_to_target(ord0: usize, read_n: usize, target_n: usize) -> Option<usize> {
    if target_n == 0 || read_n == 0 {
        return None;
    }
    if read_n == target_n {
        return Some(ord0);
    }
    // Anchor left half to prefix and right half to suffix so +/-1 stutter never phase-slips!
    let overlap = read_n.min(target_n);
    let prefix_k = overlap.div_ceil(2);
    let suffix_k = overlap - prefix_k;
    if ord0 < prefix_k {
        Some(ord0)
    } else if ord0 >= read_n - suffix_k {
        let dist_from_end = read_n - 1 - ord0;
        Some(target_n - 1 - dist_from_end)
    } else {
        None
    }
}

fn unit_chain_distance(a: &[u16], b: &[u16]) -> u32 {
    let m = b.len();
    let mut prev: Vec<u32> = (0..=u32::try_from(m).unwrap_or(0)).collect();
    let mut cur = vec![0_u32; m + 1];
    for (i, &ua) in a.iter().enumerate() {
        cur[0] = u32::try_from(i + 1).unwrap_or(u32::MAX);
        for (j, &ub) in b.iter().enumerate() {
            let diag = prev[j] + if ua == ub { 0 } else { 3 };
            let up = prev[j + 1] + 1;
            let left = cur[j] + 1;
            cur[j + 1] = diag.min(up).min(left);
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    prev[m]
}

/// Distinct non-empty chains in first-seen order, with multiplicities (#35).
fn unique_chains(chains: &[Vec<u16>]) -> Vec<(&[u16], u32)> {
    let mut slot: BTreeMap<&[u16], usize> = BTreeMap::new();
    let mut out: Vec<(&[u16], u32)> = Vec::new();
    for c in chains.iter().filter(|c| !c.is_empty()) {
        let i = *slot.entry(c).or_insert(out.len());
        if i == out.len() {
            out.push((c, 0));
        }
        out[i].1 += 1;
    }
    out
}

/// Medoid unit chain, scored over distinct chains weighted by multiplicity: deep clusters
/// repeat a few chains, and the first-seen order keeps the first minimum of the full scan.
fn select_guide_unit_chain(chains: &[Vec<u16>], target_n: usize, primary_u: u16) -> Vec<u16> {
    let uniq = unique_chains(chains);
    let exact: Vec<&[u16]> = uniq
        .iter()
        .map(|u| u.0)
        .filter(|c| c.len() == target_n)
        .collect();
    let pool: Vec<&[u16]> = if exact.is_empty() {
        uniq.iter().map(|u| u.0).collect()
    } else {
        exact
    };
    let Some(&best) = pool.iter().min_by_key(|cand| {
        uniq.iter()
            .map(|&(c, n)| n * unit_chain_distance(cand, c))
            .sum::<u32>()
    }) else {
        return vec![primary_u; target_n];
    };
    if best.len() == target_n {
        return best.to_vec();
    }
    let mut guide = vec![primary_u; target_n];
    for (i, &u) in best.iter().enumerate() {
        if let Some(t) = map_read_unit_to_target(i, best.len(), target_n) {
            guide[t] = u;
        }
    }
    guide
}

/// Maps read units to guide slots; a substitution costs `3`, or `2` (a gap pair) at a `lone`
/// slot: at `3` all reads gapped around the medoid guide's lone noise unit, leaving its own
/// error the slot's only vote (`FAME1` `TGAAA` in a `TAAAA` tract, #88).
fn align_chain_to_guide(read_chain: &[u16], guide: &[u16], lone: &[bool]) -> Vec<Option<usize>> {
    let m = read_chain.len();
    let n = guide.len();
    if m == 0 || n == 0 {
        return vec![None; m];
    }
    let stride = n + 1;
    let mut ops = vec![0_u8; (m + 1) * stride];
    ops[1..=n].fill(2);
    let mut prev: Vec<u32> = (0..=u32::try_from(n).unwrap_or(0)).collect();
    let mut cur = vec![0_u32; stride];
    for (i, &ru) in read_chain.iter().enumerate() {
        ops[(i + 1) * stride] = 1;
        cur[0] = u32::try_from(i + 1).unwrap_or(u32::MAX);
        for (j, &gu) in guide.iter().enumerate() {
            let sub = if lone.get(j) == Some(&true) { 2 } else { 3 };
            let diag = prev[j] + if ru == gu { 0 } else { sub };
            let up = prev[j + 1] + 1;
            let left = cur[j] + 1;
            if diag <= up && diag <= left {
                cur[j + 1] = diag;
                ops[(i + 1) * stride + j + 1] = 0;
            } else if up <= left {
                cur[j + 1] = up;
                ops[(i + 1) * stride + j + 1] = 1;
            } else {
                cur[j + 1] = left;
                ops[(i + 1) * stride + j + 1] = 2;
            }
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    let mut mapping = vec![None; m];
    let (mut i, mut j) = (m, n);
    while i > 0 || j > 0 {
        match ops[i * stride + j] {
            0 => {
                mapping[i - 1] = Some(j - 1);
                i -= 1;
                j -= 1;
            }
            1 => i -= 1,
            _ => j -= 1,
        }
    }
    mapping
}

/// `(seq, quals, segment_counts, spans, unit_chain)`: `unit_chain[k]` is span `k`'s retallied
/// motif, so an embedded class motif (`FAME7` `TTTCA` in `TTTTA`) anchors the slot alignment.
type ReadDecompOwned = (Vec<u8>, Vec<u8>, Vec<u32>, Vec<UnitSpanRecord>, Vec<u16>);

/// A read entering consensus: pre-decomposed `(segment_counts, spans, unit_chain)` when known.
pub(crate) type PreDecomp<'a> = (&'a [u32], &'a [UnitSpanRecord], &'a [u16]);

fn prepare_cluster_reads<'a>(
    locus: &LocusSpec,
    branch_idx: usize,
    reads: impl IntoIterator<Item = (&'a [u8], Option<&'a [u8]>, Option<PreDecomp<'a>>)>,
    scratch: &mut DecompScratch,
) -> Vec<ReadDecompOwned> {
    let mut out = Vec::new();
    let mut obuf = Vec::new();
    let segs = locus
        .branches
        .get(branch_idx)
        .map(|b| b.segments.as_slice());
    for (seq, quals, pre) in reads {
        let sp = orient_slice_to_pack(seq, locus.orientation_flip, &mut obuf).to_vec();
        let qp: Vec<u8> = match quals {
            Some(qs) if locus.orientation_flip => qs.iter().rev().copied().collect(),
            Some(qs) => qs.to_vec(),
            None => vec![30_u8; sp.len()],
        };
        let (seg_counts, mut spans, chain) = match pre {
            Some((sc, sp_rec, uc))
                if !sp_rec.is_empty()
                    || (sp.is_empty() && segs.is_some_and(|s| sc.len() == s.len())) =>
            {
                (sc.to_vec(), sp_rec.to_vec(), uc.to_vec())
            }
            _ => {
                let view = PackSliceView {
                    seq: &sp,
                    quals: Some(&qp),
                    min_ln_likelihood: f64::NEG_INFINITY,
                };
                let Some((res, spans)) =
                    decompose_branch_with_spans(locus, branch_idx, view, false, scratch)
                else {
                    continue;
                };
                (res.segment_counts, spans, res.unit_chain)
            }
        };
        if let Some(s) = segs {
            edge::close_unit_gaps(s, &mut spans);
        }
        out.push((sp, qp, seg_counts, spans, chain));
    }
    out
}

/// Each read's unit chain over segment `seg_idx`: the retallied motif on long reads, the decoded
/// local unit on short reads (the motif moved bystander polyalanine ALTs there).
fn segment_chains(seg_idx: usize, decomps: &[ReadDecompOwned], long: bool) -> Vec<Vec<u16>> {
    decomps
        .iter()
        .map(|(_, _, _, spans, mc)| {
            spans
                .iter()
                .zip(mc)
                .filter(|s| usize::from(s.0.seg_idx) == seg_idx)
                .map(|(s, &m)| if long { m } else { s.local_unit_idx })
                .collect()
        })
        .collect()
}

/// Whether a one-unit segment's reads carry another motif as a block: a run of
/// [`LongConsensusParams::block_min_run`] equal non-`primary` units in at least
/// [`LongConsensusParams::block_min_read_share`] of the reads (and two). Lone relabelled units
/// are read noise on a long pure tract (`CAG` -> `CTG`, `AAGGG` -> `AAAGG`): aligning their
/// chains spilled 1000-1500-unit alleles into interruption slots (#81 revision).
fn carries_motif_block(
    chains: &[Vec<u16>],
    primary: u16,
    gate: Option<LongConsensusParams>,
) -> bool {
    let Some(g) = gate else {
        return false;
    };
    let run = g.block_min_run.max(1);
    let with_block = chains
        .iter()
        .filter(|c| {
            c.windows(run)
                .any(|w| w[0] != primary && w.iter().all(|&m| m == w[0]))
        })
        .count();
    let need = (g.block_min_read_share * usize_to_f64(chains.len())).ceil();
    with_block >= 2 && usize_to_f64(with_block) >= need
}

/// Whether slot `j` sits in a pure run: at most one of its `k` neighbours each side is
/// `other` (another motif), so a lone unit or a pair is surrounded by the run's motif.
fn in_pure_run(other: &[bool], j: usize, k: usize) -> bool {
    let (lo, hi) = (j.saturating_sub(k), (j + k + 1).min(other.len()));
    (lo..hi).filter(|&i| i != j && other[i]).count() <= 1
}

/// Long-read slots holding a lone unit of a motif foreign to the segment (another class's
/// motif, never one of the segment's own units) inside a pure run: only these are priced and
/// voted as likely noise (#88; interrupted `PHOX2B` / `XYLT1` / `DM2` units are the segment's).
fn lone_foreign_slots(chain: &[u16], units: &[UnitDef], primary: u16, k: usize) -> Vec<bool> {
    let other: Vec<bool> = chain.iter().map(|&m| m != primary).collect();
    let foreign = |m: u16| units.iter().all(|u| u.motif_idx != m);
    (0..chain.len())
        .map(|j| foreign(chain[j]) && in_pure_run(&other, j, k))
        .collect()
}

/// Piles each read's segment units onto the guide slots its motif chain aligns to.
fn pile_by_guide(
    seg_idx: usize,
    (decomps, chains): (&[ReadDecompOwned], &[Vec<u16>]),
    (guide, lone): (&[u16], &[bool]),
    slots: &mut [UnitPileupSlot],
) {
    for ((sp, qp, _, spans, _), chain) in decomps.iter().zip(chains) {
        let map = align_chain_to_guide(chain, guide, lone);
        let seg_spans = spans.iter().filter(|s| usize::from(s.seg_idx) == seg_idx);
        for (span, &slot_opt) in seg_spans.zip(&map) {
            let (s, e) = (span.start_byte as usize, span.end_byte as usize);
            if let Some(t_slot) = slot_opt
                && e <= sp.len()
                && e <= qp.len()
            {
                slots[t_slot].record(usize::from(span.local_unit_idx), &sp[s..e], &qp[s..e]);
            }
        }
    }
}

/// Piles each read's segment units onto slots by ordinal; returns, per slot, whether a read
/// put a unit of a motif other than `primary` there (long reads' retallied motif).
fn pile_by_ordinal(
    seg_idx: usize,
    (decomps, primary): (&[ReadDecompOwned], u16),
    slots: &mut [UnitPileupSlot],
) -> Vec<bool> {
    let target_n = slots.len();
    let mut other = vec![false; target_n];
    for (sp, qp, seg_cnts, spans, mc) in decomps {
        let read_n = seg_cnts.get(seg_idx).copied().unwrap_or(0) as usize;
        for (span, &m) in spans.iter().zip(mc) {
            if usize::from(span.seg_idx) != seg_idx {
                continue;
            }
            let ord0 = (span.unit_ord_1based.saturating_sub(1)) as usize;
            let (s, e) = (span.start_byte as usize, span.end_byte as usize);
            if let Some(t_slot) = map_read_unit_to_target(ord0, read_n, target_n)
                && e <= sp.len()
                && e <= qp.len()
            {
                slots[t_slot].record(usize::from(span.local_unit_idx), &sp[s..e], &qp[s..e]);
                other[t_slot] |= m != primary;
            }
        }
    }
    other
}

fn assemble_repeat_consensus_pack(
    seg_idx: usize,
    (units, start_ln, path): (&[UnitDef], &[f64], &[usize]),
    target_n: usize,
    (decomps, gate): (&[ReadDecompOwned], Option<LongConsensusParams>),
) -> (Vec<u8>, Vec<u8>, bool) {
    let primary_u = pick_primary_start_unit(units.len(), start_ln);
    let mut slots = vec![UnitPileupSlot::new(units.len()); target_n];
    let primary_u16 = match gate {
        Some(_) => units.get(primary_u).map_or(0, |u| u.motif_idx),
        None => u16::try_from(primary_u).unwrap_or(0),
    };
    let chains = segment_chains(seg_idx, decomps, gate.is_some());
    let k = gate.map_or(0, |g| g.pure_run_flank);
    // A one-unit segment aligns too once long reads carry another motif block (a `FAME7`
    // `TTTCA` block in a `TTTTA` run): ordinal mapping smears it across jittered reads (#75).
    let labelled = carries_motif_block(&chains, primary_u16, gate);
    let lone = if (units.len() > 1 || labelled) && target_n > 0 && !decomps.is_empty() {
        let guide = select_guide_unit_chain(&chains, target_n, primary_u16);
        let lone = match gate {
            Some(_) => lone_foreign_slots(&guide, units, primary_u16, k),
            None => Vec::new(),
        };
        pile_by_guide(seg_idx, (decomps, &chains), (&guide, &lone), &mut slots);
        lone
    } else {
        let other = pile_by_ordinal(seg_idx, (decomps, primary_u16), &mut slots);
        // A one-unit segment: every other motif is foreign to it.
        match gate {
            Some(_) => (0..target_n)
                .map(|j| other[j] && in_pure_run(&other, j, k))
                .collect(),
            None => Vec::new(),
        }
    };
    let mut s_out = Vec::new();
    let mut q_out = Vec::new();
    // An unvoted slot takes the grammar's unit there, not the start unit (ws-31 PRNP `R3`).
    for (i, slot) in slots.iter().enumerate() {
        let fallback = path.get(i).copied().unwrap_or(primary_u);
        let (us, uq) = slot.consensus(units, fallback, lone.get(i) == Some(&true));
        s_out.extend_from_slice(&us);
        q_out.extend_from_slice(&uq);
    }
    (s_out, q_out, false)
}

fn assemble_array_consensus_pack(
    seg_idx: usize,
    unit_indices: &[u16],
    units: &[UnitDef],
    decomps: &[ReadDecompOwned],
) -> (Vec<u8>, Vec<u8>, bool) {
    let n_slots = unit_indices.len();
    let mut slots = vec![UnitPileupSlot::new(units.len()); n_slots];
    for (sp, qp, seg_cnts, spans, _) in decomps {
        let read_n = seg_cnts.get(seg_idx).copied().unwrap_or(0) as usize;
        for span in spans {
            if usize::from(span.seg_idx) != seg_idx {
                continue;
            }
            let ord0 = (span.unit_ord_1based.saturating_sub(1)) as usize;
            let s = span.start_byte as usize;
            let e = span.end_byte as usize;
            if let Some(t_slot) = map_read_unit_to_target(ord0, read_n, n_slots)
                && e <= sp.len()
                && e <= qp.len()
            {
                slots[t_slot].record(usize::from(span.local_unit_idx), &sp[s..e], &qp[s..e]);
            }
        }
    }
    let mut s_out = Vec::new();
    let mut q_out = Vec::new();
    for (slot_i, slot) in slots.iter().enumerate() {
        let (us, uq) = slot.consensus(units, usize::from(unit_indices[slot_i]), false);
        s_out.extend_from_slice(&us);
        q_out.extend_from_slice(&uq);
    }
    (s_out, q_out, false)
}

fn assemble_segment_consensus_pack(
    seg_idx: usize,
    seg: &CompiledSegment,
    target_n: usize,
    (decomps, gate): (&[ReadDecompOwned], Option<LongConsensusParams>),
) -> (Vec<u8>, Vec<u8>, bool) {
    match seg {
        CompiledSegment::Repeat {
            units,
            start_ln,
            trans_ln_sparse,
            trans_floor_ln,
            end_states,
            ..
        } => {
            let trans = (trans_ln_sparse.as_slice(), *trans_floor_ln);
            // Reads place their own units; only a read-less template walks the grammar.
            let path = if decomps.is_empty() {
                grammar_path(start_ln, trans, end_states, target_n)
            } else {
                Vec::new()
            };
            let reads = (decomps, gate);
            assemble_repeat_consensus_pack(seg_idx, (units, start_ln, &path), target_n, reads)
        }
        CompiledSegment::Array {
            unit_indices,
            units,
            ..
        } => assemble_array_consensus_pack(seg_idx, unit_indices, units, decomps),
        CompiledSegment::Fixed { seq, .. } => (seq.clone(), vec![40_u8; seq.len()], false),
        CompiledSegment::Choice { options, .. } => {
            let best_seq = options
                .iter()
                .max_by(|a, b| a.1.total_cmp(&b.1))
                .map_or_else(Vec::new, |(s, _)| s.clone());
            let q = vec![40_u8; best_seq.len()];
            (best_seq, q, false)
        }
        CompiledSegment::ReferenceGap { resolved_seq, .. } => {
            (resolved_seq.clone(), vec![40_u8; resolved_seq.len()], true)
        }
    }
}

/// Builds a motif-guided unit-by-unit consensus sequence for `reads` at `target_units`.
pub fn build_motif_guided_consensus(
    locus: &LocusSpec,
    branch_idx: usize,
    target_units: u32,
    reads: &[ConsensusRead<'_>],
    scratch: &mut DecompScratch,
) -> Result<ConsensusAllele, CoreError> {
    let iter = reads
        .iter()
        .map(|r| (r.seq_ref_plus, r.quals_ref_plus, None));
    let decomps = prepare_cluster_reads(locus, branch_idx, iter, scratch);
    assemble_consensus(locus, branch_idx, target_units, decomps, scratch)
}

/// [`build_motif_guided_consensus`] reusing already-computed per-read decompositions.
pub(crate) fn build_motif_guided_consensus_predecomposed<'a>(
    locus: &LocusSpec,
    branch_idx: usize,
    target_units: u32,
    reads: impl IntoIterator<Item = (&'a [u8], &'a [u8], PreDecomp<'a>)>,
    scratch: &mut DecompScratch,
) -> Result<ConsensusAllele, CoreError> {
    let iter = reads.into_iter().map(|(s, q, p)| (s, Some(q), Some(p)));
    let decomps = prepare_cluster_reads(locus, branch_idx, iter, scratch);
    assemble_consensus(locus, branch_idx, target_units, decomps, scratch)
}

fn assemble_consensus(
    locus: &LocusSpec,
    branch_idx: usize,
    target_units: u32,
    mut decomps: Vec<ReadDecompOwned>,
    scratch: &mut DecompScratch,
) -> Result<ConsensusAllele, CoreError> {
    let branch = locus.branches.get(branch_idx).ok_or_else(|| {
        CoreError::InvalidCatalog(format!(
            "branch_idx {branch_idx} out of bounds for locus '{}'",
            locus.id
        ))
    })?;
    let tract = edge::tract_edges(locus, branch_idx, scratch);
    edge::trim_outer_units(&branch.segments, &mut decomps, &tract);
    let cluster = (decomps.as_slice(), scratch.long_consensus);
    let seg_counts_vec: Vec<Vec<u32>> = decomps.iter().map(|d| d.2.clone()).collect();
    let seg_targets = allocate_segment_targets(branch, target_units, &seg_counts_vec);

    let mut pack_segs: Vec<(Vec<u8>, bool)> = Vec::with_capacity(branch.segments.len());
    let mut pack_quals: Vec<Vec<u8>> = Vec::with_capacity(branch.segments.len());

    for (s_i, seg) in branch.segments.iter().enumerate() {
        let (s_bytes, q_bytes, is_gap) =
            assemble_segment_consensus_pack(s_i, seg, seg_targets[s_i] as usize, cluster);
        pack_segs.push((s_bytes, is_gap));
        pack_quals.push(q_bytes);
    }
    let share = scratch
        .long_consensus
        .unwrap_or_default()
        .edge_min_read_share;
    let [(lead, lead_q), (trail, trail_q)] =
        edge::edge_consensus(&branch.segments, &decomps, (&tract, share));
    if let (Some(s), Some(q)) = (pack_segs.first_mut(), pack_quals.first_mut()) {
        s.0.splice(0..0, lead);
        q.splice(0..0, lead_q);
    }
    if let (Some(s), Some(q)) = (pack_segs.last_mut(), pack_quals.last_mut()) {
        s.0.extend(trail);
        q.extend(trail_q);
    }

    let seq_ref_plus = assemble_pack_segments_to_ref_plus(&pack_segs, locus.orientation_flip);
    let mut quals_ref_plus = Vec::with_capacity(seq_ref_plus.len());
    if locus.orientation_flip {
        for (q_seg, (_, is_gap)) in pack_quals.iter().zip(&pack_segs).rev() {
            if *is_gap {
                quals_ref_plus.extend_from_slice(q_seg);
            } else {
                quals_ref_plus.extend(q_seg.iter().rev().copied());
            }
        }
    } else {
        for q_seg in &pack_quals {
            quals_ref_plus.extend_from_slice(q_seg);
        }
    }

    Ok(ConsensusAllele {
        seq_ref_plus,
        quals_ref_plus,
        target_units,
        supporting_reads: decomps.len(),
    })
}

#[cfg(test)]
#[path = "consensus_tests.rs"]
mod tests;
