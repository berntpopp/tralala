//! Scratch-reusing repeat slice decomposer (`decompose_slice`, `Opus I8` & `Opus M4`).

use crate::automaton::base_dp::{BaseDpScratch, RawDpPath, run_base_dp};
use crate::automaton::motif_switch::try_dynamic_motif_switch;
use crate::automaton::unit_viterbi::{UnitViterbiScratch, run_unit_viterbi};
use crate::automaton::variant_scan::{UnitSpanRecord, scan_unit_variants};
use crate::automaton::{DecompositionResult, PackSliceView, orient_slice_to_pack};
use crate::catalog::{ClassBranch, CompiledSegment, LocusSpec};
use crate::num::usize_to_f64;

/// Maximum unit length in bp handled by the base-level cyclic wraparound DP (`<= 12 bp`).
const BASE_DP_MAX_UNIT_LEN: usize = 12;

/// Purity threshold below which dynamic motif discovery (`Opus M4`) is evaluated.
const DYNAMIC_MOTIF_PURITY_TRIGGER: f64 = 0.70;

/// Small tie-breaking scale on `ClassBranch::ln_prior` for per-slice branch selection.
const PRIOR_TIE_BREAK_SCALE: f64 = 0.05;

/// Reusable scratch workspace eliminating per-read heap allocations across `decompose_slice` calls.
#[derive(Debug, Default)]
pub struct DecompScratch {
    orient_buf: Vec<u8>,
    qual_rev_buf: Vec<u8>,
    base_dp: BaseDpScratch,
    unit_vit: UnitViterbiScratch,
}

impl DecompScratch {
    /// Creates an empty reusable `DecompScratch` workspace.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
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
    locus
        .variants
        .iter()
        .map(|v| usize::try_from(v.net_len.unsigned_abs()).unwrap_or(0))
        .max()
        .unwrap_or(0)
        .min(32)
}

pub(crate) fn decompose_branch_with_spans(
    locus: &LocusSpec,
    branch_idx: usize,
    view: PackSliceView<'_>,
    is_partial: bool,
    scratch: &mut DecompScratch,
) -> Option<(DecompositionResult, Vec<UnitSpanRecord>)> {
    let branch = locus.branches.get(branch_idx)?;
    let motif_slots = locus.motifs_ref_oriented.len();
    let max_u = max_branch_unit_len(branch);

    let raw: RawDpPath = if max_u <= BASE_DP_MAX_UNIT_LEN {
        run_base_dp(
            branch,
            view,
            motif_slots,
            (locus.orientation_flip, is_partial),
            &mut scratch.base_dp,
        )?
    } else {
        let var_band = max_locus_variant_band(locus);
        run_unit_viterbi(
            branch,
            view,
            motif_slots,
            (locus.orientation_flip, is_partial, var_band),
            &mut scratch.unit_vit,
        )?
    };

    let (detected_variants, rescued_edits) =
        scan_unit_variants(locus, branch, view.seq, &raw.unit_spans);
    let adj_edits = raw.total_edits.saturating_sub(rescued_edits);
    let rescued_ln_bonus = 4.5 * f64::from(rescued_edits);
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
        ln_likelihood: raw.ln_likelihood + rescued_ln_bonus,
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
    };
    let out = decompose_branch_with_spans(locus, branch_idx, view, false, scratch).map(|(r, _)| r);
    scratch.orient_buf = local_orient;
    scratch.qual_rev_buf = local_qrev;
    out
}

/// Evaluates all `ClassBranch`es on `locus` (plus dynamic motif switch if purity `< 0.70`).
pub fn decompose_slice(
    locus: &LocusSpec,
    repeat_slice_ref_plus: &[u8],
    quals: Option<&[u8]>,
    is_partial_flank_read: bool,
    scratch: &mut DecompScratch,
) -> DecompositionResult {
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
    };
    let mut best: Option<(f64, DecompositionResult)> = None;
    for b_idx in 0..locus.branches.len() {
        if let Some((cand, _)) =
            decompose_branch_with_spans(locus, b_idx, view, is_partial_flank_read, scratch)
        {
            let rank_score =
                PRIOR_TIE_BREAK_SCALE.mul_add(locus.branches[b_idx].ln_prior, cand.ln_likelihood);
            if best.as_ref().is_none_or(|(b_sc, _)| rank_score > *b_sc) {
                best = Some((rank_score, cand));
            }
        }
    }

    scratch.orient_buf = local_orient;
    scratch.qual_rev_buf = local_qrev;

    let mut winner = best.map_or_else(
        || DecompositionResult {
            branch_idx: 0,
            branch_id: "default".to_owned(),
            repcn: 0,
            allele_bp: u32::try_from(repeat_slice_ref_plus.len()).unwrap_or(u32::MAX),
            segment_counts: Vec::new(),
            motif_counts: vec![0; locus.motifs_ref_oriented.len()],
            unit_chain: Vec::new(),
            purity: 0.0,
            ln_likelihood: f64::NEG_INFINITY,
            detected_variants: Vec::new(),
        },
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
    winner
}
