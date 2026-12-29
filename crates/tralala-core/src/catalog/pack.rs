//! Compiler for `tralala-locus-pack/1` JSON files into `LocusSpec`.

use std::collections::{BTreeMap, BTreeSet};

use crate::catalog::pack_check::{check_pack, in_pack, parse_raw_pack};
use crate::catalog::pack_raw::{
    RawPack, RawSegment, clinical_bands, parse_chrom_class, parse_clinical_class,
    parse_variant_kind,
};
use crate::catalog::pack_segments::{
    PackBuildCtx, compile_all_branches, merge_allele_class_segments, validate_acgt,
};
use crate::catalog::types::{
    BuildPatch, CachedRepeatMutIndex, ClassBranch, CompiledSegment, DEFAULT_FLANK_BP,
    GenomicInterval, IntraUnitVariant, LocusCatalog, LocusSpec, UnitEdit, VariantRule,
};
use crate::clinical::{ClassClinical, ClinicalSpec};
use crate::error::CoreError;
use crate::seq::{canonical_motif, revcomp_bytes};

fn collect_referenced_units(segs: &[RawSegment], acc: &mut BTreeSet<String>) {
    for seg in segs {
        match seg {
            RawSegment::Repeat { chain, .. } => {
                acc.extend(chain.start.keys().cloned());
                acc.extend(chain.end_states.iter().cloned());
                for (src, row) in &chain.transitions {
                    acc.insert(src.clone());
                    acc.extend(row.keys().cloned());
                }
            }
            RawSegment::Array { units, .. } => acc.extend(units.iter().cloned()),
            _ => {}
        }
    }
}

type UnitMapBundle = (
    BTreeMap<String, Vec<u8>>,
    BTreeMap<String, u16>,
    Vec<Vec<u8>>,
);

fn push_known_sym(
    sym: &str,
    raw_units: &BTreeMap<String, String>,
    seen: &mut BTreeSet<String>,
    out: &mut Vec<String>,
) {
    if raw_units.contains_key(sym) && seen.insert(sym.to_owned()) {
        out.push(sym.to_owned());
    }
}

fn append_segment_unit_order(
    seg: &RawSegment,
    raw_units: &BTreeMap<String, String>,
    seen: &mut BTreeSet<String>,
    out: &mut Vec<String>,
) {
    match seg {
        RawSegment::Repeat { chain, .. } => {
            let mut starts: Vec<(&String, f64)> =
                chain.start.iter().map(|(k, &v)| (k, v)).collect();
            starts.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(b.0)));
            for (sym, _) in starts {
                push_known_sym(sym, raw_units, seen, out);
            }
            for (src, row) in &chain.transitions {
                push_known_sym(src, raw_units, seen, out);
                for dst in row.keys() {
                    push_known_sym(dst, raw_units, seen, out);
                }
            }
        }
        RawSegment::Array { units, .. } => {
            for sym in units {
                push_known_sym(sym, raw_units, seen, out);
            }
        }
        _ => {}
    }
}

/// Unit symbols in the simulator's `emit::motifs` order (design §4.4): the primary is the top
/// start state of the first counted segment of the first `pathogenic` class, else of the base
/// counted segments, else of any pathogenic segment; then base and class segments in order.
fn ordered_pack_unit_symbols(pack: &RawPack) -> Vec<String> {
    let counted = pack
        .ranges
        .as_ref()
        .and_then(|r| r.counted_segments.as_deref())
        .filter(|c| !c.is_empty());
    let is_counted = |s: &&RawSegment| counted.is_none_or(|c| c.iter().any(|id| id == s.id()));
    let pathogenic = pack
        .allele_classes
        .iter()
        .filter(|c| c.label.as_deref() == Some("pathogenic"))
        .flat_map(|c| &c.segments);
    let primary = pathogenic
        .clone()
        .filter(is_counted)
        .chain(pack.segments.iter().filter(is_counted))
        .chain(pathogenic)
        .find(|seg| matches!(seg, RawSegment::Repeat { .. } | RawSegment::Array { .. }));
    let mut seen = BTreeSet::new();
    let mut out = Vec::with_capacity(pack.units.len());
    if let Some(seg) = primary {
        let mut first = Vec::new();
        append_segment_unit_order(seg, &pack.units, &mut BTreeSet::new(), &mut first);
        if let Some(sym) = first.first() {
            push_known_sym(sym, &pack.units, &mut seen, &mut out);
        }
    }
    for seg in &pack.segments {
        append_segment_unit_order(seg, &pack.units, &mut seen, &mut out);
    }
    for ac in &pack.allele_classes {
        for seg in &ac.segments {
            append_segment_unit_order(seg, &pack.units, &mut seen, &mut out);
        }
    }
    for sym in pack.units.keys() {
        push_known_sym(sym, &pack.units, &mut seen, &mut out);
    }
    out
}

fn build_motifs_and_unit_map(pack: &RawPack, flip: bool) -> Result<UnitMapBundle, CoreError> {
    if pack.units.is_empty() {
        return Err(CoreError::InvalidCatalog(
            "pack has empty units map".to_owned(),
        ));
    }
    let mut unit_seqs = BTreeMap::new();
    let mut unit_motif_idx = BTreeMap::new();
    let mut motifs_ref: Vec<Vec<u8>> = Vec::new();

    for sym in ordered_pack_unit_symbols(pack) {
        let seq_str = &pack.units[&sym];
        if seq_str.is_empty() {
            return Err(CoreError::InvalidCatalog(format!("unit '{sym}' is empty")));
        }
        let seq = validate_acgt(&format!("unit '{sym}'"), seq_str)?;
        let ref_oriented = if flip {
            revcomp_bytes(&seq)
        } else {
            seq.clone()
        };
        let pos = if let Some(idx) = motifs_ref.iter().position(|m| m == &ref_oriented) {
            idx
        } else {
            let idx = motifs_ref.len();
            motifs_ref.push(ref_oriented);
            idx
        };
        let idx16 = u16::try_from(pos)
            .map_err(|_| CoreError::InvalidCatalog("too many distinct units".to_owned()))?;
        unit_seqs.insert(sym.clone(), seq);
        unit_motif_idx.insert(sym, idx16);
    }
    Ok((unit_seqs, unit_motif_idx, motifs_ref))
}

fn is_rule_pathogenic_frameshift(
    segment: &str,
    net_len: i32,
    clinical_class: Option<crate::catalog::types::ClinicalClass>,
    rules: &[VariantRule],
) -> bool {
    if net_len == 0 {
        return false;
    }
    if let Some(cls) = clinical_class {
        return cls.is_pathogenic();
    }
    if !rules.is_empty() {
        let mod3 = u8::try_from(net_len.rem_euclid(3)).unwrap_or(0);
        return rules.iter().any(|r| {
            r.segment == segment
                && r.clinical_class.is_pathogenic()
                && r.net_len_mod3.is_none_or(|m| m == mod3)
        });
    }
    net_len.rem_euclid(3) != 0
}

fn compile_variants(
    pack: &RawPack,
) -> Result<(Vec<IntraUnitVariant>, Vec<VariantRule>), CoreError> {
    let mut rules = Vec::with_capacity(pack.variant_rules.len());
    for rr in &pack.variant_rules {
        rules.push(VariantRule {
            id: rr.id.clone(),
            segment: rr.segment.clone(),
            net_len_mod3: rr.net_len_mod3,
            allowed_indices: rr.allowed_indices.clone(),
            clinical_class: parse_clinical_class(&rr.class)?,
        });
    }

    let mut variants = Vec::with_capacity(pack.variants.len());
    for (vid, rv) in &pack.variants {
        let mut edits = Vec::with_capacity(rv.edits.len());
        let mut computed_delta = 0_i32;
        for e in &rv.edits {
            let ins = validate_acgt(&format!("variant '{vid}' ins"), &e.ins)?;
            let ins_i32 = i32::try_from(ins.len()).unwrap_or(i32::MAX);
            let del_i32 = i32::try_from(e.del_len).unwrap_or(i32::MAX);
            computed_delta = computed_delta.saturating_add(ins_i32 - del_i32);
            edits.push(UnitEdit {
                start_1based: e.start,
                del_len: e.del_len,
                ins,
            });
        }
        let clinical_class = rv.class.as_deref().map(parse_clinical_class).transpose()?;
        if rv.net_len.is_some_and(|n| n != computed_delta) {
            return Err(CoreError::InvalidCatalog(format!(
                "variant '{vid}' net_len {:?} contradicts its edits ({computed_delta})",
                rv.net_len
            )));
        }
        let net_len = computed_delta;
        let is_frameshift =
            is_rule_pathogenic_frameshift(&rv.segment, net_len, clinical_class, &rules);
        variants.push(IntraUnitVariant {
            id: vid.clone(),
            segment: rv.segment.clone(),
            allowed_units: rv.allowed_units.clone(),
            allowed_indices: rv.allowed_indices.clone(),
            edits,
            net_len,
            kind: parse_variant_kind(&rv.kind)?,
            clinical_class,
            strict: rv.strict,
            is_frameshift,
        });
    }
    Ok((variants, rules))
}

/// Every variant must name a real segment and apply to each allowed unit; otherwise callers'
/// `apply_to_unit(..).ok()?` would silently drop it and it could never be detected.
fn validate_variant_targets(
    variants: &[IntraUnitVariant],
    branches: &[ClassBranch],
    unit_seqs: &BTreeMap<String, Vec<u8>>,
) -> Result<(), CoreError> {
    for var in variants {
        let seg_known = branches
            .iter()
            .flat_map(|b| &b.segments)
            .any(|s| s.id() == var.segment);
        if !seg_known || var.allowed_units.is_empty() || var.edits.is_empty() {
            return Err(CoreError::InvalidCatalog(format!(
                "variant '{}' needs a known segment, allowed_units and edits",
                var.id
            )));
        }
        for sym in &var.allowed_units {
            let seq = unit_seqs.get(sym).ok_or_else(|| {
                CoreError::InvalidCatalog(format!(
                    "variant '{}' references unknown unit '{sym}'",
                    var.id
                ))
            })?;
            var.apply_to_unit(seq)?;
        }
    }
    Ok(())
}

fn build_struc_summary(default_branch: &ClassBranch, flip: bool) -> String {
    let mut parts: Vec<String> = Vec::with_capacity(default_branch.segments.len());
    let ordered: Vec<&CompiledSegment> = if flip {
        default_branch.segments.iter().rev().collect()
    } else {
        default_branch.segments.iter().collect()
    };
    for seg in ordered {
        match seg {
            CompiledSegment::Repeat { units, .. } => {
                if units.len() == 1 && units[0].seq.len() <= 12 {
                    let u = if flip {
                        revcomp_bytes(&units[0].seq)
                    } else {
                        units[0].seq.clone()
                    };
                    parts.push(format!("({})n", String::from_utf8_lossy(&u)));
                } else {
                    parts.push("<TR>".to_owned());
                }
            }
            CompiledSegment::Fixed { seq, .. } if !seq.is_empty() => {
                let s = if flip {
                    revcomp_bytes(seq)
                } else {
                    seq.clone()
                };
                parts.push(String::from_utf8_lossy(&s).into_owned());
            }
            CompiledSegment::Fixed { .. } => {}
            _ => parts.push("<TR>".to_owned()),
        }
    }
    if parts.is_empty() {
        "<TR>".to_owned()
    } else {
        parts.concat()
    }
}

fn validate_raw_pack_header<'a>(
    pack: &'a RawPack,
    build: &str,
) -> Result<&'a crate::catalog::pack_raw::RawBuild, CoreError> {
    if pack.schema != "tralala-locus-pack/1" {
        return Err(CoreError::InvalidCatalog(format!(
            "unsupported pack schema '{}'",
            pack.schema
        )));
    }
    if !matches!(pack.unit_orientation.as_str(), "reference" | "gene") {
        return Err(CoreError::InvalidCatalog(format!(
            "invalid unit_orientation '{}'",
            pack.unit_orientation
        )));
    }
    if !matches!(pack.identity.strand.as_str(), "+" | "-") {
        return Err(CoreError::InvalidCatalog(format!(
            "invalid strand '{}'",
            pack.identity.strand
        )));
    }
    let b = (pack.builds.get(build)).ok_or_else(|| CoreError::MissingBuild {
        pack: pack.id.clone(),
        build: build.to_owned(),
    })?;
    if b.start0 >= b.end {
        return Err(CoreError::InvalidCatalog(format!(
            "builds.{build} has start0 >= end"
        )));
    }
    Ok(b)
}

/// Units no base or class segment references (MUC1 rare units).
fn orphan_unit_symbols(pack: &RawPack) -> BTreeSet<String> {
    let mut used = BTreeSet::new();
    collect_referenced_units(&pack.segments, &mut used);
    for ac in &pack.allele_classes {
        collect_referenced_units(&ac.segments, &mut used);
    }
    pack.units
        .keys()
        .filter(|k| !used.contains(*k))
        .cloned()
        .collect()
}

/// Fewest counted units of a class: the sum of its counted repeat segments' minimum lengths
/// (every repeat segment when the pack names none); `None` without any.
fn class_min_units(segments: &[RawSegment], counted: Option<&[String]>) -> Option<u32> {
    let is_counted = |id: &str| counted.is_none_or(|c| c.iter().any(|x| x == id));
    let mins: Vec<u32> = (segments.iter())
        .filter_map(|s| match s {
            RawSegment::Repeat { id, length, .. } if is_counted(id) => length.min_units(),
            _ => None,
        })
        .collect();
    (!mins.is_empty()).then(|| mins.iter().fold(0_u32, |a, &m| a.saturating_add(m)))
}

/// Canonical repeat-unit motifs of a branch's repeat segments that can hold `min_units` units.
fn branch_motifs(b: &ClassBranch, min_units: u32) -> BTreeSet<Vec<u8>> {
    (b.segments.iter())
        .filter_map(|s| match s {
            CompiledSegment::Repeat {
                units,
                length_prior,
                ..
            } if length_prior.bounds().1 >= min_units => Some(units),
            _ => None,
        })
        .flatten()
        .map(|u| canonical_motif(&u.seq))
        .collect()
}

/// Canonical motifs of class `id`'s repeat units that the default branch lacks, from segments
/// long enough to show a class-motif run (`class_motif.min_units`); all of them when none is.
/// SCA31's pathogenic `(AATAG)1-4` before `(AATGG)110-760` is no run: requiring it left every
/// carrier `CLASS_UNRESOLVED` (sim #270).
/// ponytail: the pack is compiled before `--model-params`, so this uses the default run length.
fn class_motifs(branches: &[ClassBranch], id: &str) -> Vec<Vec<u8>> {
    let base = branches
        .first()
        .map(|b| branch_motifs(b, 0))
        .unwrap_or_default();
    let own = branches
        .iter()
        .find(|b| b.id == id || b.merged_ids.iter().any(|m| m == id));
    let run = crate::genotype::class_motif::ClassMotifParams::DEFAULT.min_units;
    let foreign = |n: u32| -> Vec<Vec<u8>> {
        let motifs = own.map(|b| branch_motifs(b, n)).unwrap_or_default();
        motifs.difference(&base).cloned().collect()
    };
    let runs = foreign(u32::try_from(run).unwrap_or(u32::MAX));
    if runs.is_empty() { foreign(0) } else { runs }
}

/// `[bp before, units, bp after]` of the first class-`id` repeat segment holding a motif the
/// default lacks: its minimum units behind the flanking segments at their minimum (`longest`
/// false) or maximum (`longest` true) lengths.
fn class_motif_geometry(branches: &[ClassBranch], id: &str, longest: bool) -> Option<[u32; 3]> {
    let sig = class_motifs(branches, id);
    let own = (branches.iter()).find(|b| b.id == id || b.merged_ids.iter().any(|m| m == id))?;
    let bp = |s: &CompiledSegment| match s {
        CompiledSegment::Repeat {
            units,
            length_prior,
            ..
        } => {
            let unit = units
                .first()
                .map_or(0, |u| u32::try_from(u.seq.len()).unwrap_or(0));
            let (lo, hi) = length_prior.bounds();
            (if longest { hi } else { lo }).saturating_mul(unit)
        }
        CompiledSegment::Fixed { seq, .. } => u32::try_from(seq.len()).unwrap_or(0),
        _ => 0,
    };
    let at = own.segments.iter().position(|s| {
        matches!(s, CompiledSegment::Repeat { units, .. }
            if units.iter().any(|u| sig.contains(&canonical_motif(&u.seq))))
    })?;
    let CompiledSegment::Repeat { length_prior, .. } = &own.segments[at] else {
        return None;
    };
    let sum = |r: &[CompiledSegment]| r.iter().map(bp).fold(0, u32::saturating_add);
    let (before, after) = own.segments.split_at(at);
    Some([sum(before), length_prior.bounds().0, sum(&after[1..])])
}

/// `(canonical motif, fewest, most units)` summed over `segments`' repeats: a one-unit segment
/// adds its length range, each unit of a several-unit chain `0..=max`.
fn motif_ranges(
    segments: &[RawSegment],
    units: &BTreeMap<String, String>,
) -> Vec<(Vec<u8>, u32, u32)> {
    let mut out: BTreeMap<Vec<u8>, (u32, u32)> = BTreeMap::new();
    for s in segments {
        let RawSegment::Repeat { chain, length, .. } = s else {
            continue;
        };
        let names: BTreeSet<&String> = (chain.start.keys())
            .chain(
                chain
                    .transitions
                    .iter()
                    .flat_map(|(k, v)| std::iter::once(k).chain(v.keys())),
            )
            .collect();
        let (lo, hi) = (
            length.min_units().unwrap_or(0),
            length.max_units().unwrap_or(0),
        );
        let lo = if names.len() == 1 { lo } else { 0 };
        for seq in names.iter().filter_map(|n| units.get(*n)) {
            let r = out.entry(canonical_motif(seq.as_bytes())).or_default();
            *r = (r.0.saturating_add(lo), r.1.saturating_add(hi));
        }
    }
    out.into_iter().map(|(m, (lo, hi))| (m, lo, hi)).collect()
}

fn clinical_spec(pack: &RawPack, branches: &[ClassBranch]) -> ClinicalSpec {
    let ranges = pack.ranges.as_ref();
    let counted = ranges.and_then(|r| r.counted_segments.as_deref());
    ClinicalSpec {
        bands: ranges.map(|r| clinical_bands(&r.bands)).unwrap_or_default(),
        classes: pack
            .allele_classes
            .iter()
            .map(|c| {
                let merged = merge_allele_class_segments(&pack.segments, c);
                ClassClinical {
                    id: c.id.clone(),
                    label: c.label.clone(),
                    bands: clinical_bands(&c.bands),
                    min_units: class_min_units(&merged, counted),
                    motifs: class_motifs(branches, &c.id),
                    motif_geometry: class_motif_geometry(branches, &c.id, false),
                    absence_geometry: class_motif_geometry(branches, &c.id, true),
                    motif_ranges: motif_ranges(&merged, &pack.units),
                }
            })
            .collect(),
        zygosity_rule: ranges.and_then(|r| r.zygosity_rule.clone()),
        risk_zygosity_rule: ranges.and_then(|r| r.risk_zygosity_rule.clone()),
    }
}

fn infer_primary_motif_len(motifs_ref: &[Vec<u8>]) -> u32 {
    motifs_ref
        .first()
        .map_or(1, |m| u32::try_from(m.len()).unwrap_or(1))
}

fn build_patches_and_paralogs(
    pack: &RawPack,
    build: &str,
) -> Result<(Vec<BuildPatch>, Vec<GenomicInterval>), CoreError> {
    let b = &pack.builds[build];
    let mut patches = Vec::with_capacity(b.patches.len());
    for p in &b.patches {
        if p.start0 > p.end {
            return Err(CoreError::InvalidCatalog(format!(
                "build patch has start0 ({}) > end ({})",
                p.start0, p.end
            )));
        }
        patches.push(BuildPatch {
            start0: p.start0,
            end: p.end,
            sequence: validate_acgt("build patch", &p.sequence)?,
            reason: p.reason.clone(),
        });
    }
    let mut paralogs = Vec::new();
    for p in pack.paralogs.iter().filter(|p| p.build == build) {
        if p.start0 > p.end {
            return Err(CoreError::InvalidCatalog(format!(
                "paralog on '{}' has start0 ({}) > end ({})",
                p.chrom, p.start0, p.end
            )));
        }
        paralogs.push(GenomicInterval {
            chrom: p.chrom.clone(),
            start0: p.start0,
            end: p.end,
            note: p.note.clone(),
        });
    }
    Ok((patches, paralogs))
}

fn collect_canonical_motifs(motifs_ref_oriented: &[Vec<u8>]) -> Vec<Vec<u8>> {
    let mut canonical_motifs: Vec<Vec<u8>> = Vec::new();
    for m in motifs_ref_oriented {
        let cm = canonical_motif(m);
        if !canonical_motifs.contains(&cm) {
            canonical_motifs.push(cm);
        }
    }
    canonical_motifs
}

/// Compiles a `tralala-locus-pack/1` JSON string for genome `build`, optionally resolving `ReferenceGap`s.
///
/// An unknown key, label or rule, or an inconsistent band or segment name, is an error naming
/// the pack and the field (`check_pack`).
pub fn load_pack_json_with_ref(
    json_str: &str,
    build: &str,
    chrom_fasta: Option<&[u8]>,
) -> Result<LocusSpec, CoreError> {
    let pack = parse_raw_pack(json_str)?;
    compile_pack(&pack, build, chrom_fasta).map_err(|e| in_pack(&pack.id, e))
}

fn compile_pack(
    pack: &RawPack,
    build: &str,
    chrom_fasta: Option<&[u8]>,
) -> Result<LocusSpec, CoreError> {
    let b = validate_raw_pack_header(pack, build)?;
    check_pack(pack)?;
    let gene_minus = pack.unit_orientation == "gene" && pack.identity.strand == "-";
    let orientation_flip = gene_minus != b.reverse;
    let (unit_seqs, unit_motif_idx, motifs_ref_oriented) =
        build_motifs_and_unit_map(pack, orientation_flip)?;

    let orphan_units = orphan_unit_symbols(pack);
    let ctx = PackBuildCtx {
        pack,
        build,
        unit_seqs,
        unit_motif_idx,
        orphan_units,
        chrom_fasta,
    };
    let branches = compile_all_branches(&ctx)?;
    let (variants, variant_rules) = compile_variants(pack)?;
    validate_variant_targets(&variants, &branches, &ctx.unit_seqs)?;
    let (patches, paralogs) = build_patches_and_paralogs(pack, build)?;
    let decoy_sequences = pack
        .decoy_sequences
        .iter()
        .enumerate()
        .map(|(i, s)| validate_acgt(&format!("decoy_sequences[{i}]"), s))
        .collect::<Result<Vec<_>, _>>()?;
    let canonical_motifs = collect_canonical_motifs(&motifs_ref_oriented);
    let primary_motif_len = infer_primary_motif_len(&motifs_ref_oriented);
    let struc_summary = build_struc_summary(&branches[0], orientation_flip);

    let clinical = clinical_spec(pack, &branches);
    Ok(LocusSpec {
        id: pack.id.clone(),
        chrom: b.chrom.clone(),
        start0: b.start0,
        end: b.end,
        chrom_class: parse_chrom_class(&pack.chrom_class)?,
        flank_bp: pack.flank_bp.unwrap_or(DEFAULT_FLANK_BP),
        orientation_flip,
        patches,
        paralogs,
        decoy_sequences,
        motifs_ref_oriented,
        primary_motif_len,
        canonical_motifs,
        struc_summary,
        branches,
        variants,
        variant_rules,
        repeat_mut_cache: CachedRepeatMutIndex::default(),
        pack_gene: Some(pack.identity.gene.clone()),
        clinical: Some(clinical),
    })
}

/// Compiles a `tralala-locus-pack/1` JSON string into a `LocusSpec` for `build` (`hg38`, `hg19`, `t2t`).
pub fn load_pack_json(json_str: &str, build: &str) -> Result<LocusSpec, CoreError> {
    load_pack_json_with_ref(json_str, build, None)
}

/// Compiles an iterator of `tralala-locus-pack/1` JSON strings into a `LocusCatalog`.
pub fn load_packs_from_strs<I, S>(pack_jsons: I, build: &str) -> Result<LocusCatalog, CoreError>
where
    I: IntoIterator<Item = S>,
    S: AsRef<str>,
{
    let mut out = Vec::new();
    for item in pack_jsons {
        out.push(load_pack_json(item.as_ref(), build)?);
    }
    Ok(out)
}
