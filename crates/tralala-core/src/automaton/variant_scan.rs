//! Post-decomposition intra-unit variant scanner on recovered repeat unit slices.

use crate::automaton::DetectedVariant;
use crate::catalog::{ClassBranch, CompiledSegment, LocusSpec, UnitDef};

/// Metadata for a single decomposed unit span in `slice_pack`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct UnitSpanRecord {
    /// Segment index in `branch.segments`.
    pub(crate) seg_idx: u16,
    /// Local unit index inside `Repeat::units` or `Array::units`.
    pub(crate) local_unit_idx: u16,
    /// 1-based ordinal of this unit within its segment.
    pub(crate) unit_ord_1based: u32,
    /// Inclusive start byte offset in `slice_pack`.
    pub(crate) start_byte: u32,
    /// Exclusive end byte offset in `slice_pack`.
    pub(crate) end_byte: u32,
    /// Alignment edit count against the wild-type unit.
    pub(crate) edits: u8,
}

fn segment_units(branch: &ClassBranch, seg_idx: usize) -> Option<(&str, &[UnitDef])> {
    match branch.segments.get(seg_idx)? {
        CompiledSegment::Repeat { id, units, .. } | CompiledSegment::Array { id, units, .. } => {
            Some((id.as_str(), units.as_slice()))
        }
        _ => None,
    }
}

/// Scans imperfect unit spans (`edits > 0`) for exact matches to registered `IntraUnitVariant`s.
///
/// Returns `(detected_variants, rescued_edit_bases)` so exact registered variants (e.g. `dupC`)
/// recover their falsely-penalized edit count in purity / likelihood accounting.
pub(crate) fn scan_unit_variants(
    locus: &LocusSpec,
    branch: &ClassBranch,
    slice_pack: &[u8],
    spans: &[UnitSpanRecord],
) -> (Vec<DetectedVariant>, u32) {
    if locus.variants.is_empty() || spans.is_empty() {
        return (Vec::new(), 0);
    }
    let mut detected = Vec::new();
    let mut rescued_edits = 0_u32;

    for span in spans {
        if span.edits == 0 {
            continue;
        }
        let Some((seg_id, units)) = segment_units(branch, usize::from(span.seg_idx)) else {
            continue;
        };
        let s = span.start_byte as usize;
        let e = span.end_byte as usize;
        let Some(obs_seq) = slice_pack.get(s..e) else {
            continue;
        };
        if let Some((det, rescued)) = match_variant_on_span(locus, seg_id, units, span, obs_seq) {
            rescued_edits = rescued_edits.saturating_add(rescued);
            detected.push(det);
        }
    }
    (detected, rescued_edits)
}

fn match_variant_on_span(
    locus: &LocusSpec,
    seg_id: &str,
    units: &[UnitDef],
    span: &UnitSpanRecord,
    obs_seq: &[u8],
) -> Option<(DetectedVariant, u32)> {
    for var in &locus.variants {
        if var.segment != seg_id {
            continue;
        }
        if let Some(allowed_idx) = &var.allowed_indices
            && !allowed_idx.contains(&span.unit_ord_1based)
        {
            continue;
        }
        // Try every allowed unit of the segment, in declaration order.
        for u_def in units {
            if !var.allowed_units.iter().any(|a| a == &u_def.symbol) {
                continue;
            }
            let expected_len = i32::try_from(u_def.seq.len()).unwrap_or(0) + var.net_len;
            if expected_len <= 0 || obs_seq.len() != usize::try_from(expected_len).unwrap_or(0) {
                continue;
            }
            let Ok(mut_seq) = var.apply_to_unit(&u_def.seq) else {
                continue;
            };
            if mut_seq == obs_seq {
                let is_pathogenic = locus.is_pathogenic_variant(var, span.unit_ord_1based);
                let det = DetectedVariant {
                    variant_id: var.id.clone(),
                    segment_id: seg_id.to_owned(),
                    unit_index_1based: span.unit_ord_1based,
                    net_len: var.net_len,
                    is_pathogenic,
                };
                return Some((det, u32::from(span.edits)));
            }
        }
    }
    None
}

/// Per-motif tally of the decoded units: a repeat unit whose bases match another repeat unit
/// of the branch (same length) with fewer mismatches counts as that unit's motif. Catalogue
/// `FMR1 (CGG)n(AGG)n`: an `AGG` inside the `CGG` run decodes as a mismatched `CGG` unit,
/// yet it is one of the allele's `AGG`s.
/// `unit_chain[k]` (the motif of span `k`) is relabelled alike. The candidates span the units
/// of `classes` (long reads: every class branch of the locus, so a class motif embedded
/// off-structure in the default run, `FAME7` `TTTCA` inside `TTTTA`, is that motif, #75).
pub(crate) fn retally_motif_counts(
    (classes, branch): (&[ClassBranch], &ClassBranch),
    (slice_pack, spans): (&[u8], &[UnitSpanRecord]),
    motif_counts: &mut [u32],
    unit_chain: &mut [u16],
) {
    fn repeat_units(s: &CompiledSegment) -> Option<&[UnitDef]> {
        match s {
            CompiledSegment::Repeat { units, .. } => Some(units.as_slice()),
            _ => None,
        }
    }
    let all: Vec<&UnitDef> = classes
        .iter()
        .flat_map(|b| &b.segments)
        .filter_map(repeat_units)
        .flatten()
        .collect();
    let ham = |a: &[u8], b: &[u8]| a.iter().zip(b).filter(|(x, y)| x != y).count();
    for (k, span) in spans.iter().enumerate().filter(|t| t.1.edits > 0) {
        let own = branch
            .segments
            .get(usize::from(span.seg_idx))
            .and_then(repeat_units)
            .and_then(|u| u.get(usize::from(span.local_unit_idx)));
        let obs = slice_pack.get(span.start_byte as usize..span.end_byte as usize);
        let (Some(own), Some(obs)) = (own, obs) else {
            continue;
        };
        let near = all
            .iter()
            .filter(|w| w.seq.len() == obs.len() && w.motif_idx != own.motif_idx)
            .min_by_key(|w| ham(obs, &w.seq));
        if obs.len() == own.seq.len()
            && let Some(w) = near.filter(|w| ham(obs, &w.seq) < ham(obs, &own.seq))
            && let Some(from) = motif_counts.get_mut(usize::from(own.motif_idx))
        {
            *from = from.saturating_sub(1);
            if let Some(to) = motif_counts.get_mut(usize::from(w.motif_idx)) {
                *to += 1;
            }
            if let Some(c) = unit_chain.get_mut(k) {
                *c = w.motif_idx;
            }
        }
    }
}
