//! Scratch-reusing repeat slice decomposer (`decompose_slice`, `Opus I8` & `Opus M4`).

use serde::{Deserialize, Serialize};

use crate::automaton::base_dp::{BaseDpScratch, RawDpPath, run_base_dp};
use crate::automaton::motif_switch::try_dynamic_motif_switch;
use crate::automaton::unit_viterbi::{UnitViterbiScratch, run_unit_viterbi};
use crate::automaton::variant_scan::{UnitSpanRecord, retally_motif_counts, scan_unit_variants};
use crate::automaton::{DecompositionResult, PackSliceView, orient_slice_to_pack};
use crate::catalog::{ClassBranch, CompiledSegment, LocusSpec};
use crate::num::usize_to_f64;

/// Maximum unit length in bp handled by the base-level cyclic wraparound DP (`<= 12 bp`).
const BASE_DP_MAX_UNIT_LEN: usize = 12;

/// Purity threshold below which dynamic motif discovery (`Opus M4`) is evaluated.
const DYNAMIC_MOTIF_PURITY_TRIGGER: f64 = 0.70;

/// Small tie-breaking scale on `ClassBranch::ln_prior` for per-slice branch selection.
const PRIOR_TIE_BREAK_SCALE: f64 = 0.05;

/// The `"long_consensus"` JSON section: when a long-read cluster's one-unit segment is aligned
/// by its reads' motif chains instead of by unit ordinal (#75, #81 revision).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct LongConsensusParams {
    /// Equal consecutive other-motif units a read needs to carry a block (`3`): ONT noise
    /// relabels lone units of a long pure tract, never three in a row (`FAME7` ins12: 12).
    pub block_min_run: usize,
    /// Share of the cluster's reads that must carry such a block (`0.25`; at least two).
    pub block_min_read_share: f64,
    /// Units each side of a lone other-class unit (one, or a pair) that must be the run's own
    /// motif before the consensus treats it as noise in a pure run (`3`, #88).
    pub pure_run_flank: usize,
    /// Share of the cluster's reads that must hold exactly the reference tract's edge partial
    /// unit before they vote its bases; fewer and the tract's bases stand (`0.5`, a strict
    /// majority; #96: one noisy read decided an `(AGAA)19 AG` edge next to a flank `SNV`).
    pub edge_min_read_share: f64,
}

impl LongConsensusParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        block_min_run: 3,
        block_min_read_share: 0.25,
        pure_run_flank: 3,
        edge_min_read_share: 0.5,
    };

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(self) -> [(&'static str, bool); 4] {
        [
            (
                "long_consensus.pure_run_flank >= 1",
                self.pure_run_flank >= 1,
            ),
            ("long_consensus.block_min_run >= 2", self.block_min_run >= 2),
            (
                "long_consensus.block_min_read_share in [0, 1]",
                (0.0..=1.0).contains(&self.block_min_read_share),
            ),
            (
                "long_consensus.edge_min_read_share in [0, 1]",
                (0.0..=1.0).contains(&self.edge_min_read_share),
            ),
        ]
    }
}

impl Default for LongConsensusParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// Reusable scratch workspace eliminating per-read heap allocations across `decompose_slice` calls.
#[derive(Debug, Default)]
pub struct DecompScratch {
    orient_buf: Vec<u8>,
    qual_rev_buf: Vec<u8>,
    base_dp: BaseDpScratch,
    unit_vit: UnitViterbiScratch,
    /// Long-read workspace only: the motif-block gate of the consensus alignment.
    pub(crate) long_consensus: Option<LongConsensusParams>,
    /// The locus's reference tract (`+` strand): a consensus takes its edge partial units' length.
    pub(crate) edge_template: Option<Vec<u8>>,
}

impl DecompScratch {
    /// Creates an empty reusable `DecompScratch` workspace.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// A workspace for long-read slices: deleting a homopolymer-plus-one unit's odd base is
    /// priced no cheaper than a mismatch there, so a pure decoy run of one-substitution units
    /// (`TTTTT` in a `TTTTA` run) keeps its unit count instead of decoding as more units that
    /// each drop their `A` (#81); a unit relabels to another class's motif (#75); and a cluster
    /// aligns by motif chain when its reads carry a block of another motif (`p`). Short reads
    /// keep the flat deletion price and branch-own relabelling their parses are tuned on.
    #[must_use]
    pub fn for_long_reads(p: LongConsensusParams) -> Self {
        let mut s = Self::default();
        s.base_dp.del_at_mismatch = true;
        s.long_consensus = Some(p);
        s
    }

    /// This workspace with `tract` (the locus's `+`-strand reference repeat) as the template of
    /// a consensus's edge partial units: the bases its decomposition leaves before the first unit
    /// and after the last are kept at that length, voted by the reads (#96).
    #[must_use]
    pub fn with_edge_template(mut self, tract: &[u8]) -> Self {
        self.edge_template = Some(tract.to_vec());
        self
    }
}

fn max_branch_unit_len(branch: &ClassBranch) -> usize {
    let mut max_l = 0_usize;
    for seg in &branch.segments {
        match seg {
            CompiledSegment::Repeat { units, .. } | CompiledSegment::Array { units, .. } => {
                for u in units {
                    max_l = max_l.max(u.seq.len());
                }
            }
            _ => {}
        }
    }
    max_l
}

fn max_locus_variant_band(locus: &LocusSpec) -> usize {
    let cat_band = locus
        .variants
        .iter()
        .map(|v| usize::try_from(v.net_len.unsigned_abs()).unwrap_or(0) + 1)
        .max()
        .unwrap_or(0);
    let rule_band = if locus.has_repeat_mut_rules() { 12 } else { 0 };
    cat_band.max(rule_band).min(32)
}

fn has_unresolved_ref_gap(branch: &ClassBranch) -> bool {
    branch.segments.iter().any(|s| {
        matches!(
            s,
            CompiledSegment::ReferenceGap {
                start0,
                end,
                resolved_seq,
                ..
            } if *end > *start0 && resolved_seq.is_empty()
        )
    })
}

fn run_raw_branch_dp(
    locus: &LocusSpec,
    branch: &ClassBranch,
    view: PackSliceView<'_>,
    is_partial: bool,
    scratch: &mut DecompScratch,
) -> Option<RawDpPath> {
    let motif_slots = locus.motifs_ref_oriented.len();
    let slack = if locus.has_repeat_mut_rules() {
        18.0
    } else {
        0.0
    };
    let raw_view = PackSliceView {
        seq: view.seq,
        quals: view.quals,
        min_ln_likelihood: if view.min_ln_likelihood.is_finite() {
            view.min_ln_likelihood - slack
        } else {
            f64::NEG_INFINITY
        },
    };
    if max_branch_unit_len(branch) <= BASE_DP_MAX_UNIT_LEN {
        run_base_dp(
            branch,
            raw_view,
            motif_slots,
            (locus.orientation_flip, is_partial),
            &mut scratch.base_dp,
        )
    } else {
        let var_band = max_locus_variant_band(locus);
        run_unit_viterbi(
            branch,
            raw_view,
            motif_slots,
            (locus.orientation_flip, is_partial, var_band),
            &mut scratch.unit_vit,
        )
    }
}

pub(crate) fn decompose_branch_with_spans(
    locus: &LocusSpec,
    branch_idx: usize,
    view: PackSliceView<'_>,
    is_partial: bool,
    scratch: &mut DecompScratch,
) -> Option<(DecompositionResult, Vec<UnitSpanRecord>)> {
    let branch = locus.branches.get(branch_idx)?;
    if has_unresolved_ref_gap(branch) {
        return None;
    }
    let mut raw = run_raw_branch_dp(locus, branch, view, is_partial, scratch)?;
    let (mc, chain) = (&mut raw.motif_counts, &mut raw.unit_chain);
    let classes = if scratch.long_consensus.is_some() {
        &locus.branches[..]
    } else {
        std::slice::from_ref(branch)
    };
    retally_motif_counts((classes, branch), (view.seq, &raw.unit_spans), mc, chain);
    let (detected_variants, rescued_edits) =
        scan_unit_variants(locus, branch, view.seq, &raw.unit_spans);
    let adj_edits = raw.total_edits.saturating_sub(rescued_edits);
    let final_ln = 4.5_f64.mul_add(f64::from(rescued_edits), raw.ln_likelihood);
    if final_ln < view.min_ln_likelihood {
        return None;
    }
    let denom = usize_to_f64(view.seq.len().max(1));
    let purity = if view.seq.is_empty() {
        1.0
    } else {
        (1.0 - f64::from(adj_edits) / denom).clamp(0.0, 1.0)
    };
    let repcn: u32 = raw
        .segment_counts
        .iter()
        .zip(&branch.counted_mask)
        .filter_map(|(&cnt, &is_c)| is_c.then_some(cnt))
        .sum();

    let res = DecompositionResult {
        branch_idx,
        branch_id: branch.id.clone(),
        repcn,
        allele_bp: u32::try_from(view.seq.len()).unwrap_or(u32::MAX),
        segment_counts: raw.segment_counts,
        motif_counts: raw.motif_counts,
        unit_chain: raw.unit_chain,
        purity,
        ln_likelihood: final_ln,
        detected_variants,
    };
    Some((res, raw.unit_spans))
}

fn prepare_pack_inputs<'a>(
    locus: &LocusSpec,
    slice_ref_plus: &'a [u8],
    quals: Option<&'a [u8]>,
    orient_buf: &'a mut Vec<u8>,
    qual_rev_buf: &'a mut Vec<u8>,
) -> (&'a [u8], Option<&'a [u8]>) {
    let slice_pack = orient_slice_to_pack(slice_ref_plus, locus.orientation_flip, orient_buf);
    let quals_pack = match quals {
        Some(qs) if locus.orientation_flip => {
            qual_rev_buf.clear();
            qual_rev_buf.extend(qs.iter().rev().copied());
            Some(qual_rev_buf.as_slice())
        }
        Some(qs) => Some(qs),
        None => None,
    };
    (slice_pack, quals_pack)
}

/// Decomposes `repeat_slice_ref_plus` against a specific `branch_idx` of `locus`.
pub fn decompose_slice_for_branch(
    locus: &LocusSpec,
    branch_idx: usize,
    repeat_slice_ref_plus: &[u8],
    quals: Option<&[u8]>,
    scratch: &mut DecompScratch,
) -> Option<DecompositionResult> {
    let slice = (repeat_slice_ref_plus, quals);
    decompose_spans_for_branch((locus, branch_idx), slice, false, scratch).map(|(r, _)| r)
}

/// [`decompose_slice_for_branch`] (`is_partial` as [`decompose_slice`]) with the pack-space
/// spans of its decoded units, one per `unit_chain` entry.
pub(crate) fn decompose_spans_for_branch(
    (locus, branch_idx): (&LocusSpec, usize),
    (repeat_slice_ref_plus, quals): (&[u8], Option<&[u8]>),
    is_partial: bool,
    scratch: &mut DecompScratch,
) -> Option<(DecompositionResult, Vec<UnitSpanRecord>)> {
    let mut local_orient = std::mem::take(&mut scratch.orient_buf);
    let mut local_qrev = std::mem::take(&mut scratch.qual_rev_buf);
    let (slice_pack, quals_pack) = prepare_pack_inputs(
        locus,
        repeat_slice_ref_plus,
        quals,
        &mut local_orient,
        &mut local_qrev,
    );
    let view = PackSliceView {
        seq: slice_pack,
        quals: quals_pack,
        min_ln_likelihood: f64::NEG_INFINITY,
    };
    let out = decompose_branch_with_spans(locus, branch_idx, view, is_partial, scratch);
    scratch.orient_buf = local_orient;
    scratch.qual_rev_buf = local_qrev;
    out
}

fn empty_decomposition(locus: &LocusSpec, slice_len: usize) -> DecompositionResult {
    DecompositionResult {
        branch_idx: 0,
        branch_id: crate::catalog::DEFAULT_BRANCH_ID.to_owned(),
        repcn: 0,
        allele_bp: u32::try_from(slice_len).unwrap_or(u32::MAX),
        segment_counts: Vec::new(),
        motif_counts: vec![0; locus.motifs_ref_oriented.len()],
        unit_chain: Vec::new(),
        purity: 0.0,
        ln_likelihood: f64::NEG_INFINITY,
        detected_variants: Vec::new(),
    }
}

/// Evaluates all `ClassBranch`es on `locus`, returning the winning result plus per-branch `(repcn, ln_likelihood)`.
pub fn decompose_slice_with_branches(
    locus: &LocusSpec,
    repeat_slice_ref_plus: &[u8],
    quals: Option<&[u8]>,
    is_partial_flank_read: bool,
    scratch: &mut DecompScratch,
) -> (DecompositionResult, Vec<Option<(u32, f64)>>) {
    let mut local_orient = std::mem::take(&mut scratch.orient_buf);
    let mut local_qrev = std::mem::take(&mut scratch.qual_rev_buf);
    let (slice_pack, quals_pack) = prepare_pack_inputs(
        locus,
        repeat_slice_ref_plus,
        quals,
        &mut local_orient,
        &mut local_qrev,
    );

    let view = PackSliceView {
        seq: slice_pack,
        quals: quals_pack,
        min_ln_likelihood: f64::NEG_INFINITY,
    };
    let mut best: Option<(f64, DecompositionResult)> = None;
    let mut branch_scores = Vec::with_capacity(locus.branches.len());
    for b_idx in 0..locus.branches.len() {
        if let Some((cand, _)) =
            decompose_branch_with_spans(locus, b_idx, view, is_partial_flank_read, scratch)
        {
            branch_scores.push(Some((cand.repcn, cand.ln_likelihood)));
            let rank_score =
                PRIOR_TIE_BREAK_SCALE.mul_add(locus.branches[b_idx].ln_prior, cand.ln_likelihood);
            if best.as_ref().is_none_or(|(b_sc, _)| rank_score > *b_sc) {
                best = Some((rank_score, cand));
            }
        } else {
            branch_scores.push(None);
        }
    }

    scratch.orient_buf = local_orient;
    scratch.qual_rev_buf = local_qrev;

    let mut winner = best.map_or_else(
        || empty_decomposition(locus, repeat_slice_ref_plus.len()),
        |(_, res)| res,
    );

    if winner.purity < DYNAMIC_MOTIF_PURITY_TRIGGER
        && let Some(dyn_res) = try_dynamic_motif_switch(
            repeat_slice_ref_plus,
            quals,
            locus.motifs_ref_oriented.len(),
            &winner,
        )
    {
        winner = dyn_res;
    }
    (winner, branch_scores)
}

/// Evaluates all `ClassBranch`es on `locus` (plus dynamic motif switch if purity `< 0.70`).
pub fn decompose_slice(
    locus: &LocusSpec,
    repeat_slice_ref_plus: &[u8],
    quals: Option<&[u8]>,
    is_partial_flank_read: bool,
    scratch: &mut DecompScratch,
) -> DecompositionResult {
    decompose_slice_with_branches(
        locus,
        repeat_slice_ref_plus,
        quals,
        is_partial_flank_read,
        scratch,
    )
    .0
}

/// Evaluates all `ClassBranch`es on `locus`, also returning `UnitSpanRecord`s when `has_repeat_mut_rules()`.
pub(crate) fn decompose_slice_with_spans(
    locus: &LocusSpec,
    repeat_slice_ref_plus: &[u8],
    quals: Option<&[u8]>,
    scratch: &mut DecompScratch,
) -> (DecompositionResult, Vec<UnitSpanRecord>) {
    if !locus.has_repeat_mut_rules() {
        return (
            decompose_slice(locus, repeat_slice_ref_plus, quals, false, scratch),
            Vec::new(),
        );
    }
    let mut local_orient = std::mem::take(&mut scratch.orient_buf);
    let mut local_qrev = std::mem::take(&mut scratch.qual_rev_buf);
    let (slice_pack, quals_pack) = prepare_pack_inputs(
        locus,
        repeat_slice_ref_plus,
        quals,
        &mut local_orient,
        &mut local_qrev,
    );
    let view = PackSliceView {
        seq: slice_pack,
        quals: quals_pack,
        min_ln_likelihood: f64::NEG_INFINITY,
    };
    let mut best: Option<(f64, DecompositionResult, Vec<UnitSpanRecord>)> = None;
    for b_idx in 0..locus.branches.len() {
        if let Some((cand, spans)) = decompose_branch_with_spans(locus, b_idx, view, false, scratch)
        {
            let sc =
                PRIOR_TIE_BREAK_SCALE.mul_add(locus.branches[b_idx].ln_prior, cand.ln_likelihood);
            if best.as_ref().is_none_or(|b| sc > b.0) {
                best = Some((sc, cand, spans));
            }
        }
    }
    scratch.orient_buf = local_orient;
    scratch.qual_rev_buf = local_qrev;
    best.map_or_else(
        || {
            (
                empty_decomposition(locus, repeat_slice_ref_plus.len()),
                Vec::new(),
            )
        },
        |(_, res, spans)| (res, spans),
    )
}
