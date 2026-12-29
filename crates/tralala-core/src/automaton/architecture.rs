//! Post-pass repeat architecture RLE strings and longest pure run from consensus `alt_seq`.

use std::fmt::Write as _;

use crate::automaton::{DecompScratch, DecompositionResult, decompose_slice_for_branch};
use crate::catalog::{CompiledSegment, LocusSpec};
use crate::genotype::{CalledAllele, LocusCall};
use crate::seq::revcomp_bytes;

/// Minimum supporting reads required before emitting a consensus repeat architecture.
pub const MIN_CONSENSUS_READS: u32 = 3;

/// Post-pass repeat architecture derived from a multi-read consensus `alt_seq`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AlleleArchitecture {
    /// Run-length encoded architecture string (e.g. `"(CGG){9}(AGG){1}(CGG){10}"`).
    pub structure: String,
    /// Longest uninterrupted single-motif repeat run in units.
    pub longest_pure_run: u32,
    /// Orientation label: `"gene_5to3"` when `locus.orientation_flip`, else `"ref_plus"`.
    pub structure_strand: &'static str,
}

enum ArchPart {
    Run { motif: Vec<u8>, count: u32 },
    Literal(Vec<u8>),
}

fn pack_motif(locus: &LocusSpec, motif_idx: u16) -> Option<Vec<u8>> {
    let raw = locus.motifs_ref_oriented.get(usize::from(motif_idx))?;
    Some(if locus.orientation_flip {
        revcomp_bytes(raw)
    } else {
        raw.clone()
    })
}

fn push_run(parts: &mut Vec<ArchPart>, motif: Vec<u8>) {
    if let Some(ArchPart::Run { motif: prev, count }) = parts.last_mut()
        && *prev == motif
    {
        *count = count.saturating_add(1);
        return;
    }
    parts.push(ArchPart::Run { motif, count: 1 });
}

fn append_segment_parts(
    locus: &LocusSpec,
    (seg, count): (&CompiledSegment, u32),
    (unit_chain, chain_pos): (&[u16], &mut usize),
    parts: &mut Vec<ArchPart>,
) -> Option<()> {
    match seg {
        CompiledSegment::Repeat { .. } | CompiledSegment::Array { .. } => {
            let n = usize::try_from(count).ok()?;
            let end = chain_pos.checked_add(n)?;
            let slice = unit_chain.get(*chain_pos..end)?;
            *chain_pos = end;
            for &m_idx in slice {
                push_run(parts, pack_motif(locus, m_idx)?);
            }
        }
        CompiledSegment::Fixed { seq, .. } if !seq.is_empty() => {
            parts.push(ArchPart::Literal(seq.clone()));
        }
        CompiledSegment::ReferenceGap { resolved_seq, .. } if !resolved_seq.is_empty() => {
            let lit = if locus.orientation_flip {
                revcomp_bytes(resolved_seq)
            } else {
                resolved_seq.clone()
            };
            parts.push(ArchPart::Literal(lit));
        }
        CompiledSegment::Choice { options, .. } => {
            if options.len() > 1 {
                return None;
            }
            if let Some((seq, _)) = options.first()
                && !seq.is_empty()
            {
                parts.push(ArchPart::Literal(seq.clone()));
            }
        }
        CompiledSegment::Fixed { .. } | CompiledSegment::ReferenceGap { .. } => {}
    }
    Some(())
}

/// Formats a decomposed repeat slice into `(RLE_structure, longest_pure_run)` in `5'->3'`
/// pack/gene orientation (`ref_plus` when `!locus.orientation_flip`).
///
/// Walks `branch.segments` preserving `Fixed` literals (such as *HTT* `CAACAGCCGCCA`) and
/// run-length encodes `dec.unit_chain` using `STRUC`-compatible `(MOTIF){k}` tokens.
/// Returns `None` if `dec.unit_chain` is empty or `branch_idx` is invalid.
#[must_use]
pub fn architecture(
    locus: &LocusSpec,
    branch_idx: usize,
    dec: &DecompositionResult,
) -> Option<(String, u32)> {
    if dec.unit_chain.is_empty() {
        return None;
    }
    let branch = locus.branches.get(branch_idx)?;
    let mut parts = Vec::new();
    let mut chain_pos = 0_usize;
    for (s_idx, seg) in branch.segments.iter().enumerate() {
        let seg_count = dec.segment_counts.get(s_idx).copied().unwrap_or(0);
        append_segment_parts(
            locus,
            (seg, seg_count),
            (&dec.unit_chain, &mut chain_pos),
            &mut parts,
        )?;
    }
    if chain_pos != dec.unit_chain.len() {
        return None;
    }
    let longest_pure_run = parts
        .iter()
        .filter_map(|p| match p {
            ArchPart::Run { count, .. } => Some(*count),
            ArchPart::Literal(_) => None,
        })
        .max()?;
    let mut out = String::new();
    for part in &parts {
        match part {
            ArchPart::Run { motif, count } => {
                let _ = write!(out, "({}){{{count}}}", String::from_utf8_lossy(motif));
            }
            ArchPart::Literal(seq) => out.push_str(&String::from_utf8_lossy(seq)),
        }
    }
    Some((out, longest_pure_run))
}

fn distinct_resolved_alleles(alleles: &[CalledAllele]) -> u32 {
    let mut seen: Vec<&[u8]> = Vec::new();
    for a in alleles {
        let Some(seq) = a.alt_seq.as_deref() else {
            continue;
        };
        if !seen.contains(&seq) {
            seen.push(seq);
        }
    }
    u32::try_from(seen.len()).unwrap_or(u32::MAX)
}

fn short_read_has_consensus(call: &LocusCall) -> bool {
    if call.low_support || call.str_flags.iter().any(|f| f == "SINGLE_READ_ALLELE") {
        return false;
    }
    let n_resolved = distinct_resolved_alleles(&call.alleles);
    n_resolved > 0 && call.read_counts.enclosing >= MIN_CONSENSUS_READS.saturating_mul(n_resolved)
}

/// Returns `true` iff `allele` carries a multi-read consensus `alt_seq` (`>= 3` supporting reads),
/// rejecting raw single-read medoids, length-mismatched fallbacks, and symbolic `<STRn>` alleles.
#[must_use]
pub(crate) fn has_multi_read_consensus(call: &LocusCall, allele: &CalledAllele) -> bool {
    let Some(alt_seq) = allele.alt_seq.as_deref() else {
        return false;
    };
    if alt_seq.is_empty()
        || usize::try_from(allele.allele_bp).ok() != Some(alt_seq.len())
        || allele.branch_id.starts_with("novel:")
    {
        return false;
    }
    if let Some(spread) = allele.spread {
        return spread.support >= MIN_CONSENSUS_READS;
    }
    if call.read_tech.is_long_read() {
        return false;
    }
    short_read_has_consensus(call)
}

/// Returns `true` when `locus` carries a degenerate wobble family (`(GCN)n` -> `CNG`, or any
/// `>= 3`-unit single-position wobble segment), suppressing noisy polyalanine wobble strings
/// while preserving 2-motif interrupted STRs (`FMR1` `CGG`/`AGG`, `ATXN1` `CAG`/`CAT`).
#[must_use]
pub(crate) fn is_degenerate_wobble(locus: &LocusSpec) -> bool {
    if locus.degenerate_families().contains_key(b"CNG".as_slice()) {
        return true;
    }
    locus.branches.iter().flat_map(|b| &b.segments).any(|seg| {
        if let CompiledSegment::Repeat { units, .. } = seg
            && units.len() >= 3
        {
            let seqs: Vec<Vec<u8>> = units.iter().map(|u| u.seq.clone()).collect();
            return crate::degenerate::degenerate_family(&seqs).is_some();
        }
        false
    })
}

/// Derives post-pass repeat architecture for `call.alleles[allele_idx]` against `locus`.
///
/// Emits `Some` strictly when:
/// 1. `locus` is not a degenerate wobble family (`(GCN)n` / `>= 3`-unit wobble), and
/// 2. `allele.alt_seq` comes from multi-read consensus (`>= 3` supporting reads).
#[must_use]
pub fn derive_allele_architecture(
    locus: &LocusSpec,
    call: &LocusCall,
    allele_idx: usize,
) -> Option<AlleleArchitecture> {
    if is_degenerate_wobble(locus) {
        return None;
    }
    let allele = call.alleles.get(allele_idx)?;
    if !has_multi_read_consensus(call, allele) {
        return None;
    }
    let alt_seq = allele.alt_seq.as_deref()?;
    let branch_idx = locus.branches.iter().position(|b| {
        b.id == allele.branch_id || b.merged_ids.iter().any(|m| m == &allele.branch_id)
    })?;
    let mut scratch = DecompScratch::new();
    let dec = decompose_slice_for_branch(locus, branch_idx, alt_seq, None, &mut scratch)?;
    let (structure, longest_pure_run) = architecture(locus, branch_idx, &dec)?;
    let structure_strand = if locus.orientation_flip {
        "gene_5to3"
    } else {
        "ref_plus"
    };
    Some(AlleleArchitecture {
        structure,
        longest_pure_run,
        structure_strand,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::automaton::orient_slice_to_pack;
    use crate::catalog::load_pack_json;
    use crate::catalog::struc::{StrucToken, parse_struc_tokens};
    use crate::catalog::types::{
        CachedRepeatMutIndex, ChromClass, ClassBranch, CompiledSegment, DEFAULT_BRANCH_ID,
        DEFAULT_FLANK_BP, SegmentLengthPrior, UnitDef,
    };
    use crate::genotype::{EvidenceCounts, TechMode, UnitSpread};
    use crate::repeat_mut::RepeatMutReport;

    fn pack_path(id: &str) -> std::path::PathBuf {
        std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../packs")
            .join(id)
            .join("pack.json")
    }

    fn load_shipped(id: &str) -> Result<LocusSpec, Box<dyn std::error::Error>> {
        let text = std::fs::read_to_string(pack_path(id))?;
        Ok(load_pack_json(&text, "hg38")?)
    }

    fn expand_struc(s: &str) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
        let tokens = parse_struc_tokens(s, &[])?;
        let mut out = Vec::new();
        for tok in tokens {
            match tok {
                StrucToken::Repeat {
                    patterns,
                    length: SegmentLengthPrior::Fixed(k),
                } => {
                    let pat = patterns.first().ok_or("empty pattern")?;
                    for _ in 0..k {
                        out.extend_from_slice(pat.as_bytes());
                    }
                }
                StrucToken::Fixed(seq) => out.extend_from_slice(&seq),
                other @ StrucToken::Repeat { .. } => {
                    return Err(format!("unexpected token {other:?}").into());
                }
            }
        }
        Ok(out)
    }

    fn make_call(
        locus: &LocusSpec,
        tech: TechMode,
        enclosing: u32,
        alleles: Vec<CalledAllele>,
    ) -> LocusCall {
        LocusCall {
            locus_id: locus.id.clone(),
            chrom: locus.chrom.clone(),
            pos_1based: locus.start0.max(1),
            end_1based: locus.end,
            ref_bases: b"ACGT".to_vec(),
            has_pad_base: true,
            motifs_ref: locus.motifs_ref_oriented.clone(),
            struc: locus.struc_summary.clone(),
            ploidy: alleles.len(),
            alleles,
            gq: 60,
            biallelic_ridge: false,
            sum_repcn_ci: None,
            both_alleles_ge: None,
            capture_lower_bound: false,
            lower_bound_bp: None,
            frameshift: None,
            repeat_mut: RepeatMutReport::default(),
            read_counts: EvidenceCounts {
                enclosing,
                ..EvidenceCounts::default()
            },
            pack_gene: locus.pack_gene.clone(),
            str_band: Vec::new(),
            str_zyg: None,
            read_tech: tech,
            str_flags: Vec::new(),
            low_support: false,
            mosaic_repcn: Vec::new(),
            mosaic_frac: Vec::new(),
            mosaic_switch: false,
            read_evidence: None,
            pool_evidence: None,
            hemi_test: None,
        }
    }

    fn make_allele(
        repcn: u32,
        branch_id: &str,
        alt_seq: Option<Vec<u8>>,
        support: Option<u32>,
    ) -> CalledAllele {
        let bp = alt_seq
            .as_ref()
            .map_or(repcn * 3, |s| u32::try_from(s.len()).unwrap_or(0));
        CalledAllele {
            repcn,
            ci_lo: repcn,
            ci_hi: repcn,
            allele_bp: bp,
            motif_counts: vec![repcn],
            branch_id: branch_id.to_owned(),
            alt_seq,
            class_resolved: true,
            purity: Some(1.0),
            somatic_sd: None,
            cpg_meth: None,
            spread: support.map(|n| UnitSpread {
                min: repcn,
                q1: repcn,
                q3: repcn,
                max: repcn,
                support: n,
            }),
            km_sized: false,
        }
    }

    fn minus_strand_atxn1_spec() -> LocusSpec {
        let unif = 0.5_f64.ln();
        let floor = (0.01_f64 / 2.0).ln();
        let units = vec![
            UnitDef {
                symbol: "CAG".to_owned(),
                seq: b"CAG".to_vec(),
                motif_idx: 0,
            },
            UnitDef {
                symbol: "CAT".to_owned(),
                seq: b"CAT".to_vec(),
                motif_idx: 1,
            },
        ];
        LocusSpec {
            id: "SCA1_ATXN1".to_owned(),
            chrom: "chr6".to_owned(),
            start0: 16_327_635,
            end: 16_327_722,
            chrom_class: ChromClass::Autosome,
            flank_bp: DEFAULT_FLANK_BP,
            orientation_flip: true,
            patches: Vec::new(),
            paralogs: Vec::new(),
            decoy_sequences: Vec::new(),
            motifs_ref_oriented: vec![b"CTG".to_vec(), b"ATG".to_vec()],
            primary_motif_len: 3,
            canonical_motifs: vec![b"AGC".to_vec(), b"ATG".to_vec()],
            struc_summary: "<TR>".to_owned(),
            branches: vec![ClassBranch {
                id: DEFAULT_BRANCH_ID.to_owned(),
                label: None,
                ln_prior: 0.0,
                segments: vec![CompiledSegment::Repeat {
                    id: "body".to_owned(),
                    units,
                    start_ln: vec![unif, unif],
                    trans_ln_sparse: vec![vec![(0, unif), (1, unif)], vec![(0, unif), (1, unif)]],
                    trans_floor_ln: floor,
                    end_states: vec![0, 1],
                    length_prior: SegmentLengthPrior::Unbounded,
                }],
                counted_mask: vec![true],
                merged_ids: Vec::new(),
                opt_in: false,
            }],
            variants: Vec::new(),
            variant_rules: Vec::new(),
            repeat_mut_cache: CachedRepeatMutIndex::default(),
            pack_gene: Some("ATXN1".to_owned()),
            clinical: None,
        }
    }

    #[test]
    fn fmr1_agg_interruptions_and_struc_roundtrip() -> Result<(), Box<dyn std::error::Error>> {
        let locus = load_shipped("FXS_FMR1")?;
        let seq = [
            b"CGG".repeat(9),
            b"AGG".to_vec(),
            b"CGG".repeat(10),
            b"AGG".to_vec(),
            b"CGG".repeat(9),
        ]
        .concat();
        let mut sc = DecompScratch::new();
        let dec = decompose_slice_for_branch(&locus, 0, &seq, None, &mut sc)
            .ok_or("fmr1 decomposition failed")?;
        let (arch, longest) = architecture(&locus, 0, &dec).ok_or("expected architecture")?;
        assert_eq!(arch, "(CGG){9}(AGG){1}(CGG){10}(AGG){1}(CGG){9}");
        assert_eq!(longest, 10);
        assert_eq!(expand_struc(&arch)?, seq);

        let call = make_call(
            &locus,
            TechMode::HiFi,
            12,
            vec![make_allele(30, DEFAULT_BRANCH_ID, Some(seq), Some(12))],
        );
        let derived = derive_allele_architecture(&locus, &call, 0).ok_or("expected derived")?;
        assert_eq!(derived.structure, arch);
        assert_eq!(derived.longest_pure_run, 10);
        assert_eq!(derived.structure_strand, "ref_plus");
        Ok(())
    }

    #[test]
    fn htt_normal_and_loi_preserve_fixed_literals() -> Result<(), Box<dyn std::error::Error>> {
        let locus = load_shipped("HD_HTT")?;
        let norm_seq = [
            b"CAG".repeat(19),
            b"CAACAGCCGCCA".to_vec(),
            b"CCG".repeat(7),
        ]
        .concat();
        let loi_seq = [
            b"CAG".repeat(19),
            b"CAGCAGCCGCCA".to_vec(),
            b"CCG".repeat(7),
        ]
        .concat();

        let call_norm = make_call(
            &locus,
            TechMode::HiFi,
            20,
            vec![make_allele(
                19,
                DEFAULT_BRANCH_ID,
                Some(norm_seq.clone()),
                Some(20),
            )],
        );
        let a_norm = derive_allele_architecture(&locus, &call_norm, 0).ok_or("htt normal")?;
        assert_eq!(a_norm.structure, "(CAG){19}CAACAGCCGCCA(CCG){7}");
        assert_eq!(a_norm.longest_pure_run, 19);
        assert_eq!(a_norm.structure_strand, "ref_plus");
        assert_eq!(expand_struc(&a_norm.structure)?, norm_seq);

        let call_loi = make_call(
            &locus,
            TechMode::HiFi,
            20,
            vec![make_allele(
                19,
                "loss_of_interruption",
                Some(loi_seq.clone()),
                Some(20),
            )],
        );
        let a_loi = derive_allele_architecture(&locus, &call_loi, 0).ok_or("htt loi")?;
        assert_eq!(a_loi.structure, "(CAG){19}CAGCAGCCGCCA(CCG){7}");
        assert_eq!(a_loi.longest_pure_run, 19);
        assert_eq!(expand_struc(&a_loi.structure)?, loi_seq);
        Ok(())
    }

    #[test]
    fn minus_strand_atxn1_orients_5to3_gene_and_roundtrips()
    -> Result<(), Box<dyn std::error::Error>> {
        let locus = minus_strand_atxn1_spec();
        // Reference `+` strand: (CTG)14 ATG (CTG)1 ATG (CTG)12
        // Gene `5'->3'` strand: (CAG)12 CAT (CAG)1 CAT (CAG)14
        let ref_plus = [
            b"CTG".repeat(14),
            b"ATG".to_vec(),
            b"CTG".to_vec(),
            b"ATG".to_vec(),
            b"CTG".repeat(12),
        ]
        .concat();
        let call = make_call(
            &locus,
            TechMode::HiFi,
            15,
            vec![make_allele(
                29,
                DEFAULT_BRANCH_ID,
                Some(ref_plus.clone()),
                Some(15),
            )],
        );
        let derived = derive_allele_architecture(&locus, &call, 0).ok_or("atxn1 gene")?;
        assert_eq!(
            derived.structure,
            "(CAG){12}(CAT){1}(CAG){1}(CAT){1}(CAG){14}"
        );
        assert_eq!(derived.longest_pure_run, 14);
        assert_eq!(derived.structure_strand, "gene_5to3");
        let mut pack_buf = Vec::new();
        let expected_pack = orient_slice_to_pack(&ref_plus, true, &mut pack_buf);
        assert_eq!(expand_struc(&derived.structure)?, expected_pack);
        Ok(())
    }

    #[test]
    fn empty_unit_chain_and_medoid_low_support_return_none()
    -> Result<(), Box<dyn std::error::Error>> {
        let fmr1 = load_shipped("FXS_FMR1")?;
        let empty_dec = DecompositionResult {
            branch_idx: 0,
            branch_id: DEFAULT_BRANCH_ID.to_owned(),
            repcn: 0,
            allele_bp: 0,
            segment_counts: vec![0],
            motif_counts: vec![0; fmr1.motifs_ref_oriented.len()],
            unit_chain: Vec::new(),
            purity: 0.0,
            ln_likelihood: f64::NEG_INFINITY,
            detected_variants: Vec::new(),
        };
        assert_eq!(architecture(&fmr1, 0, &empty_dec), None);

        let seq = b"CGG".repeat(30);
        // Raw single-read / 2-read medoid -> None
        for support in [Some(1), Some(2), None] {
            let call = make_call(
                &fmr1,
                TechMode::Ont,
                support.unwrap_or(0),
                vec![make_allele(
                    30,
                    DEFAULT_BRANCH_ID,
                    Some(seq.clone()),
                    support,
                )],
            );
            assert_eq!(derive_allele_architecture(&fmr1, &call, 0), None);
        }
        // Length-mismatched scaled medoid fallback -> None
        let mut mismatched = make_allele(31, DEFAULT_BRANCH_ID, Some(seq.clone()), Some(10));
        mismatched.allele_bp = 93;
        let call_mm = make_call(&fmr1, TechMode::Ont, 10, vec![mismatched]);
        assert_eq!(derive_allele_architecture(&fmr1, &call_mm, 0), None);

        // Dynamic motif switch medoid -> None
        let call_novel = make_call(
            &fmr1,
            TechMode::Ont,
            10,
            vec![make_allele(30, "novel:AAG", Some(seq), Some(10))],
        );
        assert_eq!(derive_allele_architecture(&fmr1, &call_novel, 0), None);
        Ok(())
    }

    #[test]
    fn sr_non_spanning_and_gcn_wobble_return_none() -> Result<(), Box<dyn std::error::Error>> {
        let fmr1 = load_shipped("FXS_FMR1")?;
        let seq = b"CGG".repeat(30);
        // Short-read non-spanning premutation (alt_seq == None) -> None;
        // SR <3 enclosing reads -> None; SR >=3 enclosing reads -> Some
        let call_sr = make_call(
            &fmr1,
            TechMode::ShortRead,
            15,
            vec![
                make_allele(30, DEFAULT_BRANCH_ID, Some(seq.clone()), None),
                make_allele(85, DEFAULT_BRANCH_ID, None, None),
            ],
        );
        assert!(derive_allele_architecture(&fmr1, &call_sr, 0).is_some());
        assert_eq!(derive_allele_architecture(&fmr1, &call_sr, 1), None);

        let call_sr_low = make_call(
            &fmr1,
            TechMode::ShortRead,
            2,
            vec![make_allele(30, DEFAULT_BRANCH_ID, Some(seq.clone()), None)],
        );
        assert_eq!(derive_allele_architecture(&fmr1, &call_sr_low, 0), None);

        // `low_support: true` suppresses SR architecture even with enclosing >= 6;
        // `--read-evidence` presence must not alter `structure`.
        let mut call_ls = make_call(
            &fmr1,
            TechMode::ShortRead,
            16,
            vec![
                make_allele(30, DEFAULT_BRANCH_ID, Some(seq), None),
                make_allele(20, DEFAULT_BRANCH_ID, Some(b"CGG".repeat(20)), None),
            ],
        );
        let without_ev = derive_allele_architecture(&fmr1, &call_ls, 0);
        call_ls.read_evidence = Some(vec![crate::genotype::read_evidence::ReadEvidence {
            kind: crate::genotype::read_evidence::EvidenceKind::Spanning,
            allele: Some(0),
            units: 30,
            flank_l: 60,
            flank_r: 60,
            strand: crate::genotype::read_evidence::Strand::Forward,
            segs: vec![(0, 90)],
        }]);
        assert_eq!(derive_allele_architecture(&fmr1, &call_ls, 0), without_ev);
        call_ls.low_support = true;
        assert_eq!(derive_allele_architecture(&fmr1, &call_ls, 0), None);
        Ok(())
    }

    #[test]
    fn gcn_polyalanine_wobble_returns_none() -> Result<(), Box<dyn std::error::Error>> {
        let arx = load_shipped("EIEE1_ARX")?;
        assert!(!arx.degenerate_families().is_empty());
        let arx_seq = [
            b"GGC".repeat(2),
            b"CGC".to_vec(),
            b"TGC".to_vec(),
            b"CGC".repeat(10),
            b"TGC".to_vec(),
            b"CGC".to_vec(),
        ]
        .concat();
        let call_arx = make_call(
            &arx,
            TechMode::HiFi,
            20,
            vec![make_allele(16, DEFAULT_BRANCH_ID, Some(arx_seq), Some(20))],
        );
        assert_eq!(derive_allele_architecture(&arx, &call_arx, 0), None);
        Ok(())
    }
}
