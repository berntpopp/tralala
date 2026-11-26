//! Shared `STRUC` / `LocusStructure` parser and flat-catalog `LocusSpec` builder.

use crate::catalog::types::{
    CachedRepeatMutIndex, ChromClass, ClassBranch, CompiledSegment, DEFAULT_FLANK_BP,
    GenomicInterval, LocusSpec, SegmentLengthPrior, TRANSITION_EPSILON, UnitDef,
};
use crate::error::CoreError;
use crate::num::usize_to_f64;
use crate::seq::{base_to_2bit, canonical_motif, expand_iupac_motifs, normalize_base};

/// Parsed token from a TRGT `STRUC` or `ExpansionHunter` `LocusStructure` expression.
#[derive(Debug, Clone)]
pub(crate) enum StrucToken {
    /// Variable or bounded tandem repeat group (`(CAG)n`, `(GCN)*`, `<TR>`).
    Repeat {
        /// Raw motif or IUPAC pattern strings (`|`-split).
        patterns: Vec<String>,
        /// Copy-count prior from the quantifier (`{k}` fixed, `{min,max}` uniform).
        length: SegmentLengthPrior,
    },
    /// Literal `ACGT` spacer sequence.
    Fixed(Vec<u8>),
}

/// Input bundle for compiling a non-pack (`TRGT`, `ExpansionHunter`, `BED`) locus.
pub(crate) struct FlatLocusInput<'a> {
    /// Locus identifier.
    pub(crate) id: String,
    /// Reference contig name.
    pub(crate) chrom: String,
    /// 0-based inclusive start coordinate.
    pub(crate) start0: u64,
    /// 0-based exclusive end coordinate.
    pub(crate) end: u64,
    /// Structure expression (`"(CAG)n"`, `"<TR>"`, etc.).
    pub(crate) struc: &'a str,
    /// Optional explicit motif list (`MOTIFS=...`).
    pub(crate) motifs_hint: &'a [String],
    /// Optional explicit per-repeat segment IDs (`VariantId`).
    pub(crate) repeat_ids: &'a [String],
    /// Optional per-repeat `(start0, end)` intervals (`ReferenceRegion` array).
    pub(crate) repeat_regions: &'a [(u64, u64)],
    /// Paralog / off-target regions.
    pub(crate) paralogs: Vec<GenomicInterval>,
}

fn parse_brace_num(text: &str) -> Result<u32, CoreError> {
    text.trim()
        .parse()
        .map_err(|_| CoreError::InvalidCatalog(format!("invalid STRUC quantifier value '{text}'")))
}

/// Parses `{k}` (fixed), `{min,max}` (uniform) or `{min,}` (unbounded) after a group.
fn parse_brace_quantifier(inside: &str) -> Result<SegmentLengthPrior, CoreError> {
    let Some((a, b)) = inside.split_once(',') else {
        return Ok(SegmentLengthPrior::Fixed(parse_brace_num(inside)?));
    };
    let min = parse_brace_num(a)?;
    if b.trim().is_empty() {
        return Ok(SegmentLengthPrior::Unbounded);
    }
    let max = parse_brace_num(b)?;
    match min.cmp(&max) {
        std::cmp::Ordering::Greater => {
            Err(CoreError::InvalidCatalog("STRUC {min > max}".to_owned()))
        }
        std::cmp::Ordering::Equal => Ok(SegmentLengthPrior::Fixed(min)),
        std::cmp::Ordering::Less => Ok(SegmentLengthPrior::Uniform { min, max }),
    }
}

/// Parses the mandatory quantifier after `)`; an unquantified group (`ExpansionHunter`
/// small-variant `(A|T)`, typo `(CAG)CAA`) is not a counted repeat and is rejected.
fn parse_quantifier(
    struc: &str,
    bytes: &[u8],
    pos: usize,
) -> Result<(usize, SegmentLengthPrior), CoreError> {
    match bytes.get(pos) {
        Some(b'n' | b'N' | b'*' | b'+') => Ok((pos + 1, SegmentLengthPrior::Unbounded)),
        Some(b'{') => {
            let rel_end = bytes[pos + 1..]
                .iter()
                .position(|&c| c == b'}')
                .ok_or_else(|| CoreError::InvalidCatalog("unclosed '{' in STRUC".to_owned()))?;
            let inside = std::str::from_utf8(&bytes[pos + 1..pos + 1 + rel_end])
                .map_err(|_| CoreError::InvalidCatalog("non-UTF8 quantifier".to_owned()))?;
            Ok((pos + 2 + rel_end, parse_brace_quantifier(inside)?))
        }
        _ => Err(CoreError::InvalidCatalog(format!(
            "group without quantifier (n, *, +, {{k}} or {{min,max}}) in STRUC '{struc}'"
        ))),
    }
}

fn parse_paren_group(
    struc: &str,
    bytes: &[u8],
    pos: usize,
) -> Result<(usize, StrucToken), CoreError> {
    let close_rel = bytes[pos + 1..]
        .iter()
        .position(|&c| c == b')')
        .ok_or_else(|| CoreError::InvalidCatalog(format!("unclosed '(' in STRUC '{struc}'")))?;
    let inner = &struc[pos + 1..pos + 1 + close_rel];
    if inner.is_empty() {
        return Err(CoreError::InvalidCatalog("empty '()' in STRUC".to_owned()));
    }
    let patterns: Vec<String> = inner
        .split('|')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::to_owned)
        .collect();
    if patterns.is_empty() {
        return Err(CoreError::InvalidCatalog(
            "empty motif pattern in STRUC".to_owned(),
        ));
    }
    let (next_pos, length) = parse_quantifier(struc, bytes, pos + 2 + close_rel)?;
    Ok((next_pos, StrucToken::Repeat { patterns, length }))
}

/// Tokenizes a TRGT or `ExpansionHunter` structure string.
pub(crate) fn parse_struc_tokens(
    struc: &str,
    motifs_hint: &[String],
) -> Result<Vec<StrucToken>, CoreError> {
    let trimmed = struc.trim();
    if trimmed.is_empty() {
        return Err(CoreError::InvalidCatalog("empty STRUC string".to_owned()));
    }
    let bytes = trimmed.as_bytes();
    let mut pos = 0_usize;
    let mut out = Vec::new();

    while pos < bytes.len() {
        if bytes[pos] == b'<' {
            // `<TR>` or TRGT's `<ID>`: any mix of the MOTIFS. Must advance past `>` or error.
            let close = match trimmed[pos..].find('>') {
                Some(c) if c > 1 => c,
                _ => {
                    return Err(CoreError::InvalidCatalog(format!(
                        "unclosed or empty <...> in STRUC '{trimmed}'"
                    )));
                }
            };
            // Guessing A/C/G/T would silently genotype e.g. a CAG locus as homopolymers.
            if motifs_hint.is_empty() {
                return Err(CoreError::InvalidCatalog(format!(
                    "STRUC '{trimmed}' uses <...> but no motif was given (add a motif column or MOTIFS=)"
                )));
            }
            out.push(StrucToken::Repeat {
                patterns: motifs_hint.to_vec(),
                length: SegmentLengthPrior::Unbounded,
            });
            pos += close + 1;
        } else if bytes[pos] == b'(' {
            let (next_pos, tok) = parse_paren_group(trimmed, bytes, pos)?;
            out.push(tok);
            pos = next_pos;
        } else {
            let start = pos;
            while pos < bytes.len() && bytes[pos] != b'(' && bytes[pos] != b'<' {
                if base_to_2bit(bytes[pos]).is_none() {
                    return Err(CoreError::InvalidCatalog(format!(
                        "invalid literal base {:?} in STRUC '{trimmed}'",
                        char::from(bytes[pos])
                    )));
                }
                pos += 1;
            }
            let seq: Vec<u8> = bytes[start..pos]
                .iter()
                .copied()
                .map(normalize_base)
                .collect();
            out.push(StrucToken::Fixed(seq));
        }
    }
    Ok(out)
}

fn register_motif(motifs_ref: &mut Vec<Vec<u8>>, seq: &[u8]) -> Result<u16, CoreError> {
    if let Some(pos) = motifs_ref.iter().position(|m| m.as_slice() == seq) {
        u16::try_from(pos).map_err(|_| CoreError::InvalidCatalog("motif count overflow".to_owned()))
    } else {
        let pos = motifs_ref.len();
        motifs_ref.push(seq.to_vec());
        u16::try_from(pos).map_err(|_| CoreError::InvalidCatalog("motif count overflow".to_owned()))
    }
}

fn build_uniform_repeat(
    seg_id: String,
    patterns: &[String],
    length_prior: SegmentLengthPrior,
    motifs_ref: &mut Vec<Vec<u8>>,
) -> Result<CompiledSegment, CoreError> {
    let mut expanded_seqs: Vec<Vec<u8>> = Vec::new();
    for pat in patterns {
        let exp = expand_iupac_motifs(pat.as_bytes(), 64)?;
        for m in exp {
            if !expanded_seqs.contains(&m) {
                expanded_seqs.push(m);
            }
        }
    }
    let mut units = Vec::with_capacity(expanded_seqs.len());
    for seq in expanded_seqs {
        let motif_idx = register_motif(motifs_ref, &seq)?;
        let symbol = String::from_utf8_lossy(&seq).into_owned();
        units.push(UnitDef {
            symbol,
            seq,
            motif_idx,
        });
    }
    let k = units.len();
    let unif_ln = (1.0 / usize_to_f64(k)).ln();
    let floor_ln = (TRANSITION_EPSILON / usize_to_f64(k)).ln();
    let start_ln = vec![unif_ln; k];
    let row: Vec<(u16, f64)> = (0..k)
        .map(|i| (u16::try_from(i).unwrap_or(0), unif_ln))
        .collect();
    let trans_ln_sparse = vec![row; k];
    let end_states = (0..k).map(|i| u16::try_from(i).unwrap_or(0)).collect();

    Ok(CompiledSegment::Repeat {
        id: seg_id,
        units,
        start_ln,
        trans_ln_sparse,
        trans_floor_ln: floor_ln,
        end_states,
        length_prior,
    })
}

fn repeats_compatible(a: &CompiledSegment, b: &CompiledSegment) -> bool {
    let (CompiledSegment::Repeat { units: u1, .. }, CompiledSegment::Repeat { units: u2, .. }) =
        (a, b)
    else {
        return false;
    };
    let share_len = u1
        .iter()
        .any(|x| u2.iter().any(|y| x.seq.len() == y.seq.len()));
    let share_canon = u1.iter().any(|x| {
        u2.iter()
            .any(|y| canonical_motif(&x.seq) == canonical_motif(&y.seq))
    });
    share_canon || share_len
}

fn maybe_build_spacer_lost_branch(
    default_segs: &[CompiledSegment],
    mask: &[bool],
) -> Option<ClassBranch> {
    let mut modified = default_segs.to_vec();
    let mut cleared_any = false;
    for i in 1..modified.len().saturating_sub(1) {
        let is_non_empty_fixed =
            matches!(&modified[i], CompiledSegment::Fixed { seq, .. } if !seq.is_empty());
        if !is_non_empty_fixed {
            continue;
        }
        let prev_rep = modified[..i]
            .iter()
            .rev()
            .find(|s| matches!(s, CompiledSegment::Repeat { .. }));
        let next_rep = modified[i + 1..]
            .iter()
            .find(|s| matches!(s, CompiledSegment::Repeat { .. }));
        if let (Some(r1), Some(r2)) = (prev_rep, next_rep)
            && repeats_compatible(r1, r2)
            && let CompiledSegment::Fixed {
                seq, counted_units, ..
            } = &mut modified[i]
        {
            seq.clear();
            *counted_units = 0;
            cleared_any = true;
        }
    }
    if !cleared_any {
        return None;
    }
    Some(ClassBranch {
        id: "spacer_lost".to_owned(),
        label: None,
        ln_prior: 0.01_f64.ln(),
        segments: modified,
        counted_mask: mask.to_vec(),
        merged_ids: Vec::new(),
        opt_in: false,
    })
}

fn compile_tokens_to_segments(
    tokens: &[StrucToken],
    input: &FlatLocusInput<'_>,
    motifs_ref: &mut Vec<Vec<u8>>,
) -> Result<(Vec<CompiledSegment>, Vec<bool>), CoreError> {
    let mut segs = Vec::with_capacity(tokens.len() + 2);
    let mut mask = Vec::with_capacity(tokens.len() + 2);
    let mut rep_ord = 0_usize;

    for (tok_i, tok) in tokens.iter().enumerate() {
        match tok {
            StrucToken::Repeat { patterns, length } => {
                if rep_ord > 0
                    && rep_ord < input.repeat_regions.len()
                    && !matches!(tokens.get(tok_i - 1), Some(StrucToken::Fixed(_)))
                {
                    let prev_end = input.repeat_regions[rep_ord - 1].1;
                    let cur_start = input.repeat_regions[rep_ord].0;
                    if cur_start > prev_end {
                        segs.push(CompiledSegment::ReferenceGap {
                            id: format!("gap_{rep_ord}"),
                            start0: prev_end,
                            end: cur_start,
                            resolved_seq: Vec::new(),
                        });
                        mask.push(false);
                    }
                }
                let seg_id = input
                    .repeat_ids
                    .get(rep_ord)
                    .cloned()
                    .unwrap_or_else(|| format!("rep_{rep_ord}"));
                rep_ord += 1;
                segs.push(build_uniform_repeat(
                    seg_id,
                    patterns,
                    length.clone(),
                    motifs_ref,
                )?);
                mask.push(true);
            }
            StrucToken::Fixed(seq) => {
                segs.push(CompiledSegment::Fixed {
                    id: format!("fix_{tok_i}"),
                    seq: seq.clone(),
                    counted_units: 0,
                });
                mask.push(false);
            }
        }
    }
    Ok((segs, mask))
}

fn build_flat_branches(segs: Vec<CompiledSegment>, mask: Vec<bool>) -> Vec<ClassBranch> {
    if let Some(spacer_lost) = maybe_build_spacer_lost_branch(&segs, &mask) {
        vec![
            ClassBranch {
                id: "default".to_owned(),
                label: None,
                ln_prior: 0.99_f64.ln(),
                segments: segs,
                counted_mask: mask,
                merged_ids: Vec::new(),
                opt_in: false,
            },
            spacer_lost,
        ]
    } else {
        vec![ClassBranch {
            id: "default".to_owned(),
            label: None,
            ln_prior: 0.0,
            segments: segs,
            counted_mask: mask,
            merged_ids: Vec::new(),
            opt_in: false,
        }]
    }
}

/// Compiles a `FlatLocusInput` into a validated `LocusSpec`.
pub(crate) fn build_flat_locus_spec(input: FlatLocusInput<'_>) -> Result<LocusSpec, CoreError> {
    if input.start0 >= input.end {
        return Err(CoreError::InvalidCatalog(format!(
            "locus '{}' has start0 ({}) >= end ({})",
            input.id, input.start0, input.end
        )));
    }
    let tokens = parse_struc_tokens(input.struc, input.motifs_hint)?;
    let mut motifs_ref: Vec<Vec<u8>> = Vec::new();
    for m_str in input.motifs_hint {
        for exp in expand_iupac_motifs(m_str.as_bytes(), 64)? {
            register_motif(&mut motifs_ref, &exp)?;
        }
    }
    let (segs, mask) = compile_tokens_to_segments(&tokens, &input, &mut motifs_ref)?;
    if motifs_ref.is_empty() {
        return Err(CoreError::InvalidCatalog(format!(
            "locus '{}' contains no repeat motifs",
            input.id
        )));
    }
    let branches = build_flat_branches(segs, mask);

    let mut canonical_motifs = Vec::new();
    for m in &motifs_ref {
        let cm = canonical_motif(m);
        if !canonical_motifs.contains(&cm) {
            canonical_motifs.push(cm);
        }
    }
    let primary_motif_len = u32::try_from(motifs_ref[0].len()).unwrap_or(1);

    Ok(LocusSpec {
        id: input.id,
        chrom_class: ChromClass::from_chrom_name(&input.chrom),
        chrom: input.chrom,
        start0: input.start0,
        end: input.end,
        flank_bp: DEFAULT_FLANK_BP,
        orientation_flip: false,
        patches: Vec::new(),
        paralogs: input.paralogs,
        decoy_sequences: Vec::new(),
        motifs_ref_oriented: motifs_ref,
        primary_motif_len,
        canonical_motifs,
        struc_summary: input.struc.trim().to_owned(),
        branches,
        variants: Vec::new(),
        variant_rules: Vec::new(),
        repeat_mut_cache: CachedRepeatMutIndex::default(),
        pack_gene: None,
        clinical: None,
    })
}
