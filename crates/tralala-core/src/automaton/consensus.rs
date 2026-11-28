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
use crate::num::{f64_to_u32_clamped, usize_to_f64};
use crate::seq::base_to_2bit;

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

#[derive(Debug, Default, Clone)]
struct UnitPileupSlot {
    /// Per-(candidate_seq_len) mean-quality weight to pick the modal unit length cleanly.
    len_weights: Vec<(usize, f64)>,
    /// Observed `(subseq, quals)` slices mapped to this unit slot.
    observations: Vec<(Vec<u8>, Vec<u8>)>,
    /// Votes per local `UnitDef` index for template tie-breaking.
    unit_votes: Vec<u32>,
}

impl UnitPileupSlot {
    fn new(num_units: usize) -> Self {
        Self {
            len_weights: Vec::new(),
            observations: Vec::new(),
            unit_votes: vec![0; num_units],
        }
    }

    fn record(&mut self, u_idx: usize, seq: &[u8], quals: &[u8]) {
        if let Some(v) = self.unit_votes.get_mut(u_idx) {
            *v += 1;
        }
        let w_sum: u32 = quals.iter().map(|&q| u32::from(q.max(5))).sum();
        let mean_w = f64::from(w_sum) / usize_to_f64(seq.len().max(1));
        if let Some(entry) = self.len_weights.iter_mut().find(|(l, _)| *l == seq.len()) {
            entry.1 += mean_w;
        } else {
            self.len_weights.push((seq.len(), mean_w));
        }
        self.observations.push((seq.to_vec(), quals.to_vec()));
    }

    /// The slot's unit by quality-weighted base votes. The template base adds `1`; on long reads
    /// (`tie_to_template`) also the reads of another length and just under the best vote, so a
    /// noise unit needs a read majority (two-read `CANVAS_RFC1` `AAGGG` -> `AAAGG`, #88).
    fn consensus(
        &self,
        units: &[UnitDef],
        fallback_u: usize,
        tie_to_template: bool,
    ) -> (Vec<u8>, Vec<u8>) {
        let mut best_u = fallback_u.min(units.len().saturating_sub(1));
        let mut best_votes = self.unit_votes.get(best_u).copied().unwrap_or(0);
        for (idx, &votes) in self.unit_votes.iter().enumerate() {
            if votes > best_votes {
                best_votes = votes;
                best_u = idx;
            }
        }
        let tmpl = &units[best_u].seq;
        let mut modal_len = tmpl.len();
        let mut best_lw = (-1.0_f64, 0_usize);
        for &(len, w) in &self.len_weights {
            let key = (w, usize::from(len == tmpl.len()));
            if key
                .0
                .total_cmp(&best_lw.0)
                .then_with(|| key.1.cmp(&best_lw.1))
                .is_gt()
            {
                best_lw = key;
                modal_len = len;
            }
        }

        let off_len = self.len_weights.iter().map(|lw| lw.1).sum::<f64>() - best_lw.0.max(0.0);
        let tie = tie_to_template.then(|| f64_to_u32_clamped(off_len));
        (0..modal_len)
            .map(|pos| self.vote_base(pos, (modal_len, tmpl), tie))
            .unzip()
    }

    /// Base and Phred at `pos` of the `modal_len` votes; `tie`: the long-read off-length weight.
    fn vote_base(
        &self,
        pos: usize,
        (modal_len, tmpl): (usize, &[u8]),
        tie: Option<u32>,
    ) -> (u8, u8) {
        let mut base_w = [0_u32; 4];
        let tmpl_bi = tmpl
            .get(pos)
            .and_then(|&b| base_to_2bit(b))
            .map(usize::from);
        if let Some(bi) = tmpl_bi {
            base_w[bi] += 1;
        }
        let mut top_q = 0_u32;
        for (obs_s, obs_q) in self.observations.iter().filter(|o| o.0.len() == modal_len) {
            if let Some(bi) = base_to_2bit(obs_s[pos]) {
                let q = u32::from(obs_q.get(pos).copied().unwrap_or(30).max(5));
                base_w[usize::from(bi)] += q;
                top_q = top_q.max(q);
            }
        }
        let mut pick_w = base_w;
        if let (Some(bi), Some(off)) = (tmpl_bi, tie) {
            pick_w[bi] += top_q.saturating_sub(2) + off;
        }
        let win_i = argmax_base(pick_w);
        (b"ACGT"[win_i], vote_quality(base_w, win_i))
    }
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

/// Index of the heaviest base (`A`, `C`, `G`, `T`; the first on a tie).
fn argmax_base(w: [u32; 4]) -> usize {
    (1..4).fold(0, |best, i| if w[i] > w[best] { i } else { best })
}

/// Phred of base `i`'s vote margin over the other bases (`10..=93`).
fn vote_quality(weights: [u32; 4], i: usize) -> u8 {
    let runner_up = weights.iter().sum::<u32>().saturating_sub(weights[i]);
    let net_q = weights[i].saturating_sub(runner_up).clamp(10, 93);
    u8::try_from(net_q).unwrap_or(93)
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
            CompiledSegment::Repeat { .. } => {
                let mut col: Vec<u32> = per_read_seg_counts
                    .iter()
                    .filter_map(|v| v.get(s_i).copied())
                    .collect();
                col.sort_unstable();
                let med = col.get(col.len() >> 1).copied().unwrap_or(1);
                targets[s_i] = med;
                if is_c {
                    counted_rep_indices.push(s_i);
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
    counted_reps: &[usize],
    target_units: u32,
    fixed_sum: u32,
) {
    if counted_reps.is_empty() {
        return;
    }
    let desired_rep_sum = target_units.saturating_sub(fixed_sum);
    let cur_sum: u32 = counted_reps.iter().map(|&i| targets[i]).sum();
    if cur_sum == desired_rep_sum {
        return;
    }
    if cur_sum == 0 {
        targets[counted_reps[0]] = desired_rep_sum;
        return;
    }
    // Adjust largest repeat segment to hit `desired_rep_sum` exactly without phase-slipping.
    let largest_seg = counted_reps
        .iter()
        .copied()
        .max_by_key(|&i| targets[i])
        .unwrap_or(counted_reps[0]);
    if desired_rep_sum > cur_sum {
        targets[largest_seg] += desired_rep_sum - cur_sum;
    } else {
        let mut deficit = cur_sum - desired_rep_sum;
        for &idx in counted_reps.iter().rev() {
            let take = targets[idx].min(deficit);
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

/// Maps read units to guide slots; a substitution costs `sub`. Long reads pass `2`, a gap pair:
/// at `3` all reads gapped around the medoid guide's lone noise unit, leaving its own error the
/// slot's only vote (`FAME1` `TGAAA` in a `TAAAA` tract, #88).
fn align_chain_to_guide(read_chain: &[u16], guide: &[u16], sub: u32) -> Vec<Option<usize>> {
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

fn decompose_cluster_reads(
    locus: &LocusSpec,
    branch_idx: usize,
    reads: &[ConsensusRead<'_>],
    scratch: &mut DecompScratch,
) -> Vec<ReadDecompOwned> {
    let mut out = Vec::with_capacity(reads.len());
    let mut obuf = Vec::new();
    for r in reads {
        let sp = orient_slice_to_pack(r.seq_ref_plus, locus.orientation_flip, &mut obuf).to_vec();
        let qp: Vec<u8> = match r.quals_ref_plus {
            Some(qs) if locus.orientation_flip => qs.iter().rev().copied().collect(),
            Some(qs) => qs.to_vec(),
            None => vec![30_u8; sp.len()],
        };
        let view = PackSliceView {
            seq: &sp,
            quals: Some(&qp),
            min_ln_likelihood: f64::NEG_INFINITY,
        };
        if let Some((res, mut spans)) =
            decompose_branch_with_spans(locus, branch_idx, view, false, scratch)
        {
            if let Some(b) = locus.branches.get(branch_idx) {
                close_unit_gaps(&b.segments, &mut spans);
            }
            out.push((sp, qp, res.segment_counts, spans, res.unit_chain));
        }
    }
    out
}

/// Gives bases the decomposition left between two units to the unit before it (an inserted `T`
/// in `TTTTA TA` read as `T` + `TTTATA`), so the consensus keeps the read's length (sim
/// `FAME8_RAI1` 88 bp reads called 87 bp). Only across repeat segments: a fixed segment
/// between them is the template's, not the unit's.
fn close_unit_gaps(segments: &[CompiledSegment], spans: &mut [UnitSpanRecord]) {
    let repeat = |s: u16| {
        matches!(
            segments.get(usize::from(s)),
            Some(CompiledSegment::Repeat { .. })
        )
    };
    for i in 1..spans.len() {
        let (seg, start) = (spans[i].seg_idx, spans[i].start_byte);
        let prev = &mut spans[i - 1];
        if prev.end_byte < start && prev.seg_idx <= seg && (prev.seg_idx..=seg).all(repeat) {
            prev.end_byte = start;
        }
    }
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
    // A one-unit segment aligns too once long reads carry another motif block (a `FAME7`
    // `TTTCA` block in a `TTTTA` run): ordinal mapping smears it across jittered reads (#75).
    let labelled = carries_motif_block(&chains, primary_u16, gate);
    if (units.len() > 1 || labelled) && target_n > 0 && !decomps.is_empty() {
        let guide = select_guide_unit_chain(&chains, target_n, primary_u16);
        for ((sp, qp, _, spans, _), chain) in decomps.iter().zip(&chains) {
            let map = align_chain_to_guide(chain, &guide, if gate.is_some() { 2 } else { 3 });
            let seg_spans = spans.iter().filter(|s| usize::from(s.seg_idx) == seg_idx);
            for (span, &slot_opt) in seg_spans.zip(&map) {
                let s = span.start_byte as usize;
                let e = span.end_byte as usize;
                if let Some(t_slot) = slot_opt
                    && e <= sp.len()
                    && e <= qp.len()
                {
                    slots[t_slot].record(usize::from(span.local_unit_idx), &sp[s..e], &qp[s..e]);
                }
            }
        }
    } else {
        for (sp, qp, seg_cnts, spans, _) in decomps {
            let read_n = seg_cnts.get(seg_idx).copied().unwrap_or(0) as usize;
            for span in spans {
                if usize::from(span.seg_idx) != seg_idx {
                    continue;
                }
                let ord0 = (span.unit_ord_1based.saturating_sub(1)) as usize;
                let s = span.start_byte as usize;
                let e = span.end_byte as usize;
                if let Some(t_slot) = map_read_unit_to_target(ord0, read_n, target_n)
                    && e <= sp.len()
                    && e <= qp.len()
                {
                    slots[t_slot].record(usize::from(span.local_unit_idx), &sp[s..e], &qp[s..e]);
                }
            }
        }
    }
    let mut s_out = Vec::new();
    let mut q_out = Vec::new();
    // An unvoted slot takes the grammar's unit there, not the start unit (ws-31 PRNP `R3`).
    for (i, slot) in slots.iter().enumerate() {
        let fallback = path.get(i).copied().unwrap_or(primary_u);
        let (us, uq) = slot.consensus(units, fallback, gate.is_some());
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
    let branch = locus.branches.get(branch_idx).ok_or_else(|| {
        CoreError::InvalidCatalog(format!(
            "branch_idx {branch_idx} out of bounds for locus '{}'",
            locus.id
        ))
    })?;
    let decomps = decompose_cluster_reads(locus, branch_idx, reads, scratch);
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
