//! Segment and branch compilation helpers for `tralala-locus-pack/1`.

use std::collections::{BTreeMap, BTreeSet};

use crate::catalog::pack_raw::{
    RawAlleleClass, RawChain, RawDuplicate, RawLength, RawPack, RawSegment,
};
use crate::catalog::types::{
    BRANCH_WEIGHT_FLOOR, ClassBranch, CompiledSegment, SegmentLengthPrior, TRANSITION_EPSILON,
    UnitDef,
};
use crate::error::CoreError;
use crate::num::{ln_add_exp, usize_to_f64};
use crate::seq::{base_to_2bit, normalize_base};

/// Shared validated context for compiling a pack's segments and allele-class branches.
pub(crate) struct PackBuildCtx<'a> {
    /// Deserialized raw pack structure.
    pub(crate) pack: &'a RawPack,
    /// Target genome build key (`"hg38"`, `"hg19"`, `"t2t"`).
    pub(crate) build: &'a str,
    /// Validated uppercase pack-space unit sequences by symbol.
    pub(crate) unit_seqs: BTreeMap<String, Vec<u8>>,
    /// Index into `LocusSpec::motifs_ref_oriented` per unit symbol.
    pub(crate) unit_motif_idx: BTreeMap<String, u16>,
    /// Top-level units not explicitly mentioned in segment chains (`ADTKD_MUC1`).
    pub(crate) orphan_units: BTreeSet<String>,
    /// Optional chromosome FASTA slice for resolving `ReferenceGap` segments.
    pub(crate) chrom_fasta: Option<&'a [u8]>,
}

/// Validates that `s` contains only `ACGTacgt` bases and returns normalized uppercase bytes.
pub(crate) fn validate_acgt(label: &str, s: &str) -> Result<Vec<u8>, CoreError> {
    let mut out = Vec::with_capacity(s.len());
    for b in s.bytes() {
        if base_to_2bit(b).is_none() {
            return Err(CoreError::InvalidCatalog(format!(
                "non-ACGT base {:?} in {label}",
                char::from(b)
            )));
        }
        out.push(normalize_base(b));
    }
    Ok(out)
}

fn compile_length_prior(raw: &RawLength) -> Result<SegmentLengthPrior, CoreError> {
    match raw {
        RawLength::Fixed { value } => Ok(SegmentLengthPrior::Fixed(*value)),
        RawLength::Uniform { min, max } => {
            if min > max {
                return Err(CoreError::InvalidCatalog(format!(
                    "uniform length min ({min}) > max ({max})"
                )));
            }
            Ok(SegmentLengthPrior::Uniform {
                min: *min,
                max: *max,
            })
        }
        RawLength::TruncatedNormal { mean, sd, min, max } => {
            if *sd <= 0.0 || min > max {
                return Err(CoreError::InvalidCatalog(
                    "invalid truncated_normal parameters".to_owned(),
                ));
            }
            Ok(SegmentLengthPrior::TruncatedNormal {
                mean: *mean,
                sd: *sd,
                min: *min,
                max: *max,
            })
        }
        RawLength::Empirical {
            pmf,
            below_band_mass,
            above_band_mass,
            dropped_mass,
            above_band_artefact,
        } => {
            let mut entries = Vec::with_capacity(pmf.len());
            for (k_str, &prob) in pmf {
                let count: u32 = k_str.parse().map_err(|_| {
                    CoreError::InvalidCatalog(format!("invalid empirical PMF key '{k_str}'"))
                })?;
                if prob < 0.0 || prob.is_nan() {
                    return Err(CoreError::InvalidCatalog(
                        "negative or NaN empirical PMF weight".to_owned(),
                    ));
                }
                entries.push((count, prob));
            }
            entries.sort_by_key(|&(c, _)| c);
            let masses = [*below_band_mass, *above_band_mass, *dropped_mass];
            Ok(SegmentLengthPrior::Empirical {
                pmf: entries,
                masses: crate::catalog::band_mass::compile(masses, *above_band_artefact)?,
            })
        }
    }
}

fn gather_repeat_symbols(
    seg_id: &str,
    chain: &RawChain,
    ctx: &PackBuildCtx<'_>,
) -> BTreeSet<String> {
    let mut syms = BTreeSet::new();
    syms.extend(chain.start.keys().cloned());
    syms.extend(chain.end_states.iter().cloned());
    for (src, row) in &chain.transitions {
        syms.insert(src.clone());
        syms.extend(row.keys().cloned());
    }
    for var in ctx.pack.variants.values() {
        if var.segment == seg_id {
            syms.extend(var.allowed_units.iter().cloned());
        }
    }
    if ctx.pack.segments.len() == 1 {
        syms.extend(ctx.orphan_units.iter().cloned());
    }
    syms
}

fn build_start_ln(
    unit_count: usize,
    local_idx: &BTreeMap<String, u16>,
    start_map: &BTreeMap<String, f64>,
    floor_prob: f64,
) -> Result<Vec<f64>, CoreError> {
    let sum: f64 = start_map.values().copied().sum();
    if sum <= 0.0 || !sum.is_finite() {
        return Err(CoreError::InvalidCatalog(
            "non-positive chain.start sum".to_owned(),
        ));
    }
    let mut probs = vec![0.0_f64; unit_count];
    for (sym, &w) in start_map {
        if w < 0.0 || !w.is_finite() {
            return Err(CoreError::InvalidCatalog(
                "invalid chain.start weight".to_owned(),
            ));
        }
        let idx = usize::from(local_idx[sym]);
        probs[idx] = w / sum;
    }
    Ok(probs
        .into_iter()
        .map(|p| ((1.0 - TRANSITION_EPSILON).mul_add(p, floor_prob)).ln())
        .collect())
}

fn build_sparse_transitions(
    unit_count: usize,
    local_idx: &BTreeMap<String, u16>,
    transitions: &BTreeMap<String, BTreeMap<String, f64>>,
    floor_prob: f64,
) -> Result<Vec<Vec<(u16, f64)>>, CoreError> {
    let mut sparse = vec![Vec::new(); unit_count];
    for (src_sym, row) in transitions {
        let src_i = usize::from(local_idx[src_sym]);
        for (dst_sym, &w) in row {
            if !w.is_finite() || w < 0.0 {
                return Err(CoreError::InvalidCatalog(format!(
                    "invalid transition weight from '{src_sym}' to '{dst_sym}'"
                )));
            }
        }
        let row_sum: f64 = row.values().copied().sum();
        if row_sum <= 0.0 || !row_sum.is_finite() {
            continue;
        }
        let mut entries = Vec::with_capacity(row.len());
        for (dst_sym, &w) in row {
            if w <= 0.0 {
                continue;
            }
            let dst_u16 = local_idx[dst_sym];
            let p = w / row_sum;
            let ln_p = ((1.0 - TRANSITION_EPSILON).mul_add(p, floor_prob)).ln();
            entries.push((dst_u16, ln_p));
        }
        entries.sort_by_key(|&(u, _)| u);
        sparse[src_i] = entries;
    }
    Ok(sparse)
}

fn compile_repeat_segment(
    id: &str,
    chain: &RawChain,
    length: &RawLength,
    ctx: &PackBuildCtx<'_>,
) -> Result<CompiledSegment, CoreError> {
    let syms = gather_repeat_symbols(id, chain, ctx);
    if syms.is_empty() {
        return Err(CoreError::InvalidCatalog(format!(
            "repeat segment '{id}' has empty unit set"
        )));
    }
    let mut units = Vec::with_capacity(syms.len());
    let mut local_idx = BTreeMap::new();
    for sym in syms {
        let seq = ctx.unit_seqs.get(&sym).ok_or_else(|| {
            CoreError::InvalidCatalog(format!("unknown unit '{sym}' in segment '{id}'"))
        })?;
        let idx16 = u16::try_from(units.len())
            .map_err(|_| CoreError::InvalidCatalog("segment unit count overflow".to_owned()))?;
        local_idx.insert(sym.clone(), idx16);
        units.push(UnitDef {
            motif_idx: ctx.unit_motif_idx[&sym],
            symbol: sym,
            seq: seq.clone(),
        });
    }

    let floor_prob = TRANSITION_EPSILON / usize_to_f64(units.len());
    let start_ln = build_start_ln(units.len(), &local_idx, &chain.start, floor_prob)?;
    let trans_ln_sparse =
        build_sparse_transitions(units.len(), &local_idx, &chain.transitions, floor_prob)?;
    let mut end_states = Vec::with_capacity(chain.end_states.len());
    for es in &chain.end_states {
        let &u = local_idx.get(es).ok_or_else(|| {
            CoreError::InvalidCatalog(format!("unknown end_state '{es}' in '{id}'"))
        })?;
        end_states.push(u);
    }
    Ok(CompiledSegment::Repeat {
        id: id.to_owned(),
        units,
        start_ln,
        trans_ln_sparse,
        trans_floor_ln: floor_prob.ln(),
        end_states,
        length_prior: compile_length_prior(length)?,
    })
}

fn compile_array_segment(
    id: &str,
    syms: &[String],
    ctx: &PackBuildCtx<'_>,
) -> Result<CompiledSegment, CoreError> {
    if syms.is_empty() {
        return Err(CoreError::InvalidCatalog(format!(
            "array segment '{id}' is empty"
        )));
    }
    let mut units: Vec<UnitDef> = Vec::new();
    let mut local_map: BTreeMap<String, u16> = BTreeMap::new();
    let mut unit_indices = Vec::with_capacity(syms.len());
    for sym in syms {
        let u_idx = if let Some(&existing) = local_map.get(sym) {
            existing
        } else {
            let seq = ctx.unit_seqs.get(sym).ok_or_else(|| {
                CoreError::InvalidCatalog(format!("unknown unit '{sym}' in array '{id}'"))
            })?;
            let idx16 = u16::try_from(units.len())
                .map_err(|_| CoreError::InvalidCatalog("array unit overflow".to_owned()))?;
            units.push(UnitDef {
                symbol: sym.clone(),
                seq: seq.clone(),
                motif_idx: ctx.unit_motif_idx[sym],
            });
            local_map.insert(sym.clone(), idx16);
            idx16
        };
        unit_indices.push(u_idx);
    }
    Ok(CompiledSegment::Array {
        id: id.to_owned(),
        unit_indices,
        units,
    })
}

fn compile_reference_segment(
    id: &str,
    builds: &BTreeMap<String, crate::catalog::pack_raw::RawRefInterval>,
    ctx: &PackBuildCtx<'_>,
) -> Result<CompiledSegment, CoreError> {
    let iv = builds.get(ctx.build).ok_or_else(|| {
        CoreError::InvalidCatalog(format!(
            "reference segment '{id}' missing build '{}'",
            ctx.build
        ))
    })?;
    if iv.start0 > iv.end {
        return Err(CoreError::InvalidCatalog(format!(
            "reference segment '{id}' start0 > end"
        )));
    }
    let resolved_seq = if let Some(fasta) = ctx.chrom_fasta {
        crate::catalog::types::slice_reference_gap(id, iv.start0, iv.end, fasta)?
    } else {
        Vec::new()
    };
    Ok(CompiledSegment::ReferenceGap {
        id: id.to_owned(),
        start0: iv.start0,
        end: iv.end,
        resolved_seq,
    })
}

fn compile_choice_segment(
    id: &str,
    options: &[crate::catalog::pack_raw::RawChoiceOption],
) -> Result<CompiledSegment, CoreError> {
    if options
        .iter()
        .any(|o| !o.weight.is_finite() || o.weight < 0.0)
    {
        return Err(CoreError::InvalidCatalog(format!(
            "choice segment '{id}' has negative or non-finite weight"
        )));
    }
    let total_w: f64 = options.iter().map(|o| o.weight).sum();
    if options.is_empty() || total_w <= 0.0 || !total_w.is_finite() {
        return Err(CoreError::InvalidCatalog(format!(
            "choice segment '{id}' has invalid weights"
        )));
    }
    let mut compiled = Vec::with_capacity(options.len());
    for opt in options {
        let seq = validate_acgt(&format!("choice '{id}'"), &opt.sequence)?;
        compiled.push((seq, (opt.weight / total_w).ln()));
    }
    Ok(CompiledSegment::Choice {
        id: id.to_owned(),
        options: compiled,
    })
}

fn compile_segment(
    raw: &RawSegment,
    is_counted: bool,
    ctx: &PackBuildCtx<'_>,
) -> Result<CompiledSegment, CoreError> {
    match raw {
        RawSegment::Fixed {
            id,
            sequence,
            unit_bp,
        } => {
            let seq = validate_acgt(&format!("fixed segment '{id}'"), sequence)?;
            let counted_units = if !is_counted || seq.is_empty() {
                0
            } else if let Some(k) = *unit_bp {
                if k == 0 || !seq.len().is_multiple_of(k) {
                    return Err(CoreError::InvalidCatalog(format!(
                        "fixed segment '{id}' len {} not divisible by unit_bp {k}",
                        seq.len()
                    )));
                }
                u32::try_from(seq.chunks_exact(k).len()).unwrap_or(u32::MAX)
            } else {
                1
            };
            Ok(CompiledSegment::Fixed {
                id: id.clone(),
                seq,
                counted_units,
            })
        }
        RawSegment::Choice { id, options } => compile_choice_segment(id, options),
        RawSegment::Array { id, units } => compile_array_segment(id, units, ctx),
        RawSegment::Reference { id, builds } => compile_reference_segment(id, builds, ctx),
        RawSegment::Repeat { id, chain, length } => compile_repeat_segment(id, chain, length, ctx),
    }
}

fn apply_duplicate_rule(
    segments: &mut [CompiledSegment],
    dup: &RawDuplicate,
) -> Result<(), CoreError> {
    let seg = segments
        .iter_mut()
        .find(|s| s.id() == dup.segment)
        .ok_or_else(|| {
            CoreError::InvalidCatalog(format!(
                "duplicate target segment '{}' not found",
                dup.segment
            ))
        })?;
    let CompiledSegment::Array { unit_indices, .. } = seg else {
        return Err(CoreError::InvalidCatalog(format!(
            "duplicate target '{}' is not an array segment",
            dup.segment
        )));
    };
    if dup.start == 0 || dup.start > dup.end || dup.end > unit_indices.len() || dup.copies == 0 {
        return Err(CoreError::InvalidCatalog(format!(
            "invalid duplicate range {}..={} (len {})",
            dup.start,
            dup.end,
            unit_indices.len()
        )));
    }
    let block = unit_indices[(dup.start - 1)..dup.end].to_vec();
    let mut repeated = Vec::with_capacity(block.len() * dup.copies);
    for _ in 0..dup.copies {
        repeated.extend_from_slice(&block);
    }
    unit_indices.splice(dup.end..dup.end, repeated);
    Ok(())
}

pub(crate) fn compute_counted_mask(
    raw_segs: &[RawSegment],
    explicit: Option<&[String]>,
) -> Vec<bool> {
    if let Some(list) = explicit
        && !list.is_empty()
    {
        return raw_segs
            .iter()
            .map(|s| list.iter().any(|id| id == s.id()))
            .collect();
    }
    raw_segs
        .iter()
        .map(|s| matches!(s, RawSegment::Repeat { .. } | RawSegment::Array { .. }))
        .collect()
}

pub(crate) fn merge_allele_class_segments(
    base: &[RawSegment],
    ac: &RawAlleleClass,
) -> Vec<RawSegment> {
    let mut merged = base.to_vec();
    for ov in &ac.segments {
        if let Some(slot) = merged.iter_mut().find(|s| s.id() == ov.id()) {
            *slot = ov.clone();
        } else {
            merged.push(ov.clone());
        }
    }
    merged
}

fn repeat_same_topology(a: &CompiledSegment, b: &CompiledSegment) -> bool {
    let (
        CompiledSegment::Repeat {
            id: id1,
            units: u1,
            start_ln: s1,
            trans_ln_sparse: t1,
            trans_floor_ln: f1,
            end_states: e1,
            ..
        },
        CompiledSegment::Repeat {
            id: id2,
            units: u2,
            start_ln: s2,
            trans_ln_sparse: t2,
            trans_floor_ln: f2,
            end_states: e2,
            ..
        },
    ) = (a, b)
    else {
        return false;
    };
    id1 == id2
        && u1 == u2
        && e1 == e2
        && f1.to_bits() == f2.to_bits()
        && s1.len() == s2.len()
        && s1.iter().zip(s2).all(|(x, y)| x.to_bits() == y.to_bits())
        && t1.len() == t2.len()
        && t1.iter().zip(t2).all(|(r1, r2)| {
            r1.len() == r2.len()
                && r1
                    .iter()
                    .zip(r2)
                    .all(|((i1, p1), (i2, p2))| i1 == i2 && p1.to_bits() == p2.to_bits())
        })
}

fn choice_same_topology(o1: &[(Vec<u8>, f64)], o2: &[(Vec<u8>, f64)]) -> bool {
    o1.len() == o2.len()
        && o1
            .iter()
            .zip(o2)
            .all(|((s1, w1), (s2, w2))| s1 == s2 && w1.to_bits() == w2.to_bits())
}

fn segments_same_topology(a: &CompiledSegment, b: &CompiledSegment) -> bool {
    match (a, b) {
        (CompiledSegment::Repeat { .. }, CompiledSegment::Repeat { .. }) => {
            repeat_same_topology(a, b)
        }
        (
            CompiledSegment::Fixed {
                id: i1,
                seq: s1,
                counted_units: c1,
            },
            CompiledSegment::Fixed {
                id: i2,
                seq: s2,
                counted_units: c2,
            },
        ) => i1 == i2 && s1 == s2 && c1 == c2,
        (
            CompiledSegment::Choice {
                id: i1,
                options: o1,
            },
            CompiledSegment::Choice {
                id: i2,
                options: o2,
            },
        ) => i1 == i2 && choice_same_topology(o1, o2),
        (
            CompiledSegment::Array {
                id: i1,
                unit_indices: idx1,
                units: u1,
            },
            CompiledSegment::Array {
                id: i2,
                unit_indices: idx2,
                units: u2,
            },
        ) => i1 == i2 && idx1 == idx2 && u1 == u2,
        (
            CompiledSegment::ReferenceGap {
                id: i1,
                start0: a1,
                end: b1,
                resolved_seq: r1,
            },
            CompiledSegment::ReferenceGap {
                id: i2,
                start0: a2,
                end: b2,
                resolved_seq: r2,
            },
        ) => i1 == i2 && a1 == a2 && b1 == b2 && r1 == r2,
        _ => false,
    }
}

fn deduplicate_branches(raw_branches: Vec<ClassBranch>) -> Vec<ClassBranch> {
    let mut deduped: Vec<ClassBranch> = Vec::with_capacity(raw_branches.len());
    for br in raw_branches {
        let found = deduped.iter_mut().find(|existing| {
            existing.counted_mask == br.counted_mask
                && existing.label == br.label
                && existing.segments.len() == br.segments.len()
                && existing
                    .segments
                    .iter()
                    .zip(&br.segments)
                    .all(|(s1, s2)| segments_same_topology(s1, s2))
        });
        if let Some(existing) = found {
            existing.ln_prior = ln_add_exp(existing.ln_prior, br.ln_prior);
            existing.merged_ids.push(br.id);
            existing.opt_in &= br.opt_in;
        } else {
            deduped.push(br);
        }
    }
    deduped
}

fn compile_segment_list(
    raw_segs: &[RawSegment],
    mask: &[bool],
    ctx: &PackBuildCtx<'_>,
) -> Result<Vec<CompiledSegment>, CoreError> {
    let mut compiled = Vec::with_capacity(raw_segs.len());
    for (s, &is_c) in raw_segs.iter().zip(mask) {
        compiled.push(compile_segment(s, is_c, ctx)?);
    }
    Ok(compiled)
}

/// Compiles `"default"` plus all `allele_classes` with `1e-4` weight floor and topology dedup.
pub(crate) fn compile_all_branches(ctx: &PackBuildCtx<'_>) -> Result<Vec<ClassBranch>, CoreError> {
    let explicit_counted = ctx
        .pack
        .ranges
        .as_ref()
        .and_then(|r| r.counted_segments.as_deref());
    let ac_sum: f64 = ctx.pack.allele_classes.iter().map(|ac| ac.weight).sum();
    let mut raw_weights = Vec::with_capacity(1 + ctx.pack.allele_classes.len());
    raw_weights.push((1.0 - ac_sum).max(BRANCH_WEIGHT_FLOOR));
    for ac in &ctx.pack.allele_classes {
        if ac.weight < 0.0 || !ac.weight.is_finite() {
            return Err(CoreError::InvalidCatalog(format!(
                "invalid allele_class weight on '{}'",
                ac.id
            )));
        }
        raw_weights.push(ac.weight.max(BRANCH_WEIGHT_FLOOR));
    }
    let norm_sum: f64 = raw_weights.iter().sum();

    let mut branches = Vec::with_capacity(raw_weights.len());
    let base_mask = compute_counted_mask(&ctx.pack.segments, explicit_counted);
    let base_segs = compile_segment_list(&ctx.pack.segments, &base_mask, ctx)?;
    branches.push(ClassBranch {
        id: super::types::DEFAULT_BRANCH_ID.to_owned(),
        label: None,
        ln_prior: (raw_weights[0] / norm_sum).ln(),
        segments: base_segs,
        counted_mask: base_mask,
        merged_ids: Vec::new(),
        opt_in: false,
    });

    for (idx, ac) in ctx.pack.allele_classes.iter().enumerate() {
        let merged_raw = merge_allele_class_segments(&ctx.pack.segments, ac);
        let mask = compute_counted_mask(&merged_raw, explicit_counted);
        let mut compiled = compile_segment_list(&merged_raw, &mask, ctx)?;
        if let Some(dup) = &ac.duplicate {
            apply_duplicate_rule(&mut compiled, dup)?;
        }
        branches.push(ClassBranch {
            id: ac.id.clone(),
            label: ac.label.clone(),
            ln_prior: (raw_weights[idx + 1] / norm_sum).ln(),
            segments: compiled,
            counted_mask: mask,
            merged_ids: Vec::new(),
            opt_in: ac.weight <= 0.0,
        });
    }
    Ok(deduplicate_branches(branches))
}
