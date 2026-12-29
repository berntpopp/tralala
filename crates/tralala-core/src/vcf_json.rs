//! `JSON` report views of [`crate::vcf`] (`write_json_report`).

use std::io::Write;

use serde::Serialize;

use crate::automaton::architecture::{
    AlleleArchitecture, architecture, derive_allele_architecture, has_multi_read_consensus,
    is_degenerate_wobble,
};
use crate::automaton::{DecompScratch, FrameshiftCall, decompose_slice_for_branch};
use crate::catalog::struc::{FlatLocusInput, build_flat_locus_spec};
use crate::catalog::{CompiledSegment, LocusSpec, SexReport};
use crate::error::CoreError;
use crate::genotype::pass_gq::PassGqParams;
use crate::genotype::read_evidence::{PoolEvidence, ReadEvidence};
use crate::genotype::{CalledAllele, EvidenceCounts, LocusCall, UnitSpread};
use crate::repeat_mut::RepeatMutReport;
use crate::vcf::{io_to_core, no_reads_filter, record_filter, sorted_call_indices};
use crate::vcf_mut::NoCallReason;

/// Top-level `schema` of the `JSON` report. The number rises when a field changes its meaning or
/// is renamed or removed; a new field alone keeps it.
pub const CALL_JSON_SCHEMA: &str = "tralala-call/1";

/// One allele in the `JSON` report.
#[derive(Serialize)]
pub(crate) struct JsonAlleleView<'a> {
    pub(crate) repcn: u32,
    pub(crate) ci_lo: u32,
    pub(crate) ci_hi: Option<u32>,
    pub(crate) allele_bp: u32,
    pub(crate) motif_counts: &'a [u32],
    pub(crate) branch_id: &'a str,
    pub(crate) class_resolved: bool,
    pub(crate) alt_seq: Option<String>,
    pub(crate) purity: Option<f64>,
    pub(crate) somatic_sd: Option<f64>,
    pub(crate) cpg_meth: Option<f64>,
    pub(crate) spread: Option<UnitSpread>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) structure: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) longest_pure_run: Option<u32>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) structure_strand: Option<&'static str>,
}

impl<'a> From<&'a CalledAllele> for JsonAlleleView<'a> {
    fn from(a: &'a CalledAllele) -> Self {
        Self {
            repcn: a.repcn,
            ci_lo: a.ci_lo,
            ci_hi: Some(a.ci_hi),
            allele_bp: a.allele_bp,
            motif_counts: &a.motif_counts,
            branch_id: &a.branch_id,
            class_resolved: a.class_resolved,
            alt_seq: a
                .alt_seq
                .as_ref()
                .map(|s| String::from_utf8_lossy(s).into_owned()),
            purity: a.purity,
            somatic_sd: a.somatic_sd,
            cpg_meth: a.cpg_meth,
            spread: a.spread,
            structure: None,
            longest_pure_run: None,
            structure_strand: None,
        }
    }
}

#[derive(Serialize)]
#[expect(
    clippy::struct_excessive_bools,
    reason = "mirrors independent per-call JSON fields of LocusCall"
)]
struct JsonLocusView<'a> {
    locus_id: &'a str,
    chrom: &'a str,
    pos_1based: u64,
    end_1based: u64,
    ref_bases: String,
    has_pad_base: bool,
    motifs: Vec<String>,
    struc: &'a str,
    ploidy: usize,
    gq: u32,
    /// The `VCF` `FILTER` value of the record ([`record_filter`]): `PASS` or `;`-joined names.
    filter: String,
    biallelic_ridge: bool,
    sum_repcn_ci: Option<(u32, u32, u32)>,
    both_alleles_ge: Option<u32>,
    capture_lower_bound: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    lower_bound_bp: Option<u32>,
    alleles: Vec<JsonAlleleView<'a>>,
    frameshift: &'a Option<FrameshiftCall>,
    repeat_mut: &'a RepeatMutReport,
    read_counts: EvidenceCounts,
    pack_gene: Option<&'a str>,
    str_band: &'a [Option<String>],
    str_zyg: Option<&'a str>,
    str_flags: &'a [String],
    low_support: bool,
    #[serde(skip_serializing_if = "<[u32]>::is_empty")]
    mosaic_repcn: &'a [u32],
    #[serde(skip_serializing_if = "<[f64]>::is_empty")]
    mosaic_frac: &'a [f64],
    /// True only for a `MosaicSwitch` call; omitted otherwise.
    #[serde(skip_serializing_if = "Option::is_none")]
    mosaic_switch: Option<bool>,
    /// True for any no-call (#45: no alleles), whatever its [`NoCallReason`]; omitted otherwise.
    #[serde(skip_serializing_if = "Option::is_none")]
    no_reads: Option<bool>,
    /// Why there are no alleles (`no_reads`, `thin_evidence`, `capture_pool_empty`; ws-48).
    #[serde(skip_serializing_if = "Option::is_none")]
    no_call_reason: Option<NoCallReason>,
    /// Per-read evidence, only when enabled ([`crate::genotype::read_evidence`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    read_evidence: Option<&'a [ReadEvidence]>,
    /// Pooled pure pairs, only with read evidence enabled.
    #[serde(skip_serializing_if = "Option::is_none")]
    pool_evidence: Option<&'a PoolEvidence>,
    /// `(HEMI_RATIO, HEMI_P)` of a long-read hom evaluated by the hemizygous depth test.
    #[serde(skip_serializing_if = "Option::is_none")]
    hemi_test: Option<(f64, f64)>,
}

/// Motifs at or above this length (bp) are coding VNTRs assessed via `<VNTRMUT>`, not STR RLE.
const MAX_ARCH_MOTIF_BP: usize = 20;

fn build_flat_spec(c: &LocusCall, struc: &str) -> Option<LocusSpec> {
    if struc.trim().is_empty()
        || c.motifs_ref.is_empty()
        || c.motifs_ref.iter().any(|m| m.len() >= MAX_ARCH_MOTIF_BP)
    {
        return None;
    }
    let motifs_hint: Vec<String> = c
        .motifs_ref
        .iter()
        .map(|m| String::from_utf8_lossy(m).into_owned())
        .collect();
    let start0 = c.pos_1based;
    let end = c.end_1based.max(start0.saturating_add(1));
    build_flat_locus_spec(FlatLocusInput {
        id: c.locus_id.clone(),
        chrom: c.chrom.clone(),
        start0,
        end,
        struc,
        motifs_hint: &motifs_hint,
        repeat_ids: &[],
        repeat_regions: &[],
        paralogs: Vec::new(),
    })
    .ok()
}

fn flat_spec_for_call(c: &LocusCall) -> Option<LocusSpec> {
    build_flat_spec(c, &c.struc)
}

fn derive_flat_allele_arch(
    flat: &LocusSpec,
    c: &LocusCall,
    idx: usize,
    scratch: &mut DecompScratch,
) -> Option<AlleleArchitecture> {
    let allele = c.alleles.get(idx)?;
    if !has_multi_read_consensus(c, allele) {
        return None;
    }
    if flat.branches.iter().any(|b| b.id == allele.branch_id) {
        return derive_allele_architecture(flat, c, idx);
    }
    let alt_seq = allele.alt_seq.as_deref()?;
    let has_fixed = flat.branches[0]
        .segments
        .iter()
        .any(|s| matches!(s, CompiledSegment::Fixed { seq, .. } if !seq.is_empty()));
    let all_motifs = (!has_fixed && c.motifs_ref.len() > 1)
        .then(|| build_flat_spec(c, "<TR>").filter(|s| !is_degenerate_wobble(s)))
        .flatten();
    let target = all_motifs.as_ref().unwrap_or(flat);
    let dec = decompose_slice_for_branch(target, 0, alt_seq, None, scratch)?;
    let mc_ok = allele.motif_counts.len() != dec.motif_counts.len()
        || dec.motif_counts == allele.motif_counts;
    if dec.purity < 1.0 - 1e-9 || !mc_ok {
        return None;
    }
    let (structure, longest_pure_run) = architecture(target, 0, &dec)?;
    Some(AlleleArchitecture {
        structure,
        longest_pure_run,
        structure_strand: "ref_plus",
    })
}

fn derive_call_architectures(
    c: &LocusCall,
    spec: Option<&LocusSpec>,
) -> Vec<Option<AlleleArchitecture>> {
    if let Some(locus) = spec {
        return (0..c.alleles.len())
            .map(|idx| derive_allele_architecture(locus, c, idx))
            .collect();
    }
    let any_eligible = c.alleles.iter().any(|a| has_multi_read_consensus(c, a));
    if !any_eligible {
        return vec![None; c.alleles.len()];
    }
    let Some(flat) = flat_spec_for_call(c).filter(|s| !is_degenerate_wobble(s)) else {
        return vec![None; c.alleles.len()];
    };
    let mut scratch = DecompScratch::new();
    (0..c.alleles.len())
        .map(|idx| derive_flat_allele_arch(&flat, c, idx, &mut scratch))
        .collect()
}

fn allele_views<'a>(c: &'a LocusCall, spec: Option<&LocusSpec>) -> Vec<JsonAlleleView<'a>> {
    let archs = derive_call_architectures(c, spec);
    // The interval `REPCI` prints; an open upper end (`.` there) is `null`.
    c.alleles
        .iter()
        .zip(archs)
        .map(|(a, arch)| {
            let (ci_lo, ci_hi) = a.reported_ci();
            let (structure, longest_pure_run, structure_strand) =
                arch.map_or((None, None, None), |x| {
                    (
                        Some(x.structure),
                        Some(x.longest_pure_run),
                        Some(x.structure_strand),
                    )
                });
            JsonAlleleView {
                ci_lo,
                ci_hi,
                structure,
                longest_pure_run,
                structure_strand,
                ..JsonAlleleView::from(a)
            }
        })
        .collect()
}

/// The view of `c`, a call in output order ([`LocusCall::in_output_order`]).
fn locus_view(c: &LocusCall, pass_gq: PassGqParams) -> JsonLocusView<'_> {
    locus_view_with_spec(c, None, pass_gq)
}

/// [`locus_view`] using an optional full [`LocusSpec`] for branch-aware architecture derivation.
fn locus_view_with_spec<'a>(
    c: &'a LocusCall,
    spec: Option<&LocusSpec>,
    pass_gq: PassGqParams,
) -> JsonLocusView<'a> {
    let alleles = allele_views(c, spec);
    JsonLocusView {
        locus_id: &c.locus_id,
        chrom: &c.chrom,
        pos_1based: c.pos_1based,
        end_1based: c.end_1based,
        ref_bases: String::from_utf8_lossy(&c.ref_bases).into_owned(),
        has_pad_base: c.has_pad_base,
        motifs: c
            .motifs_ref
            .iter()
            .map(|m| String::from_utf8_lossy(m).into_owned())
            .collect(),
        struc: &c.struc,
        ploidy: c.ploidy,
        gq: c.gq,
        filter: record_filter(c, pass_gq),
        biallelic_ridge: c.biallelic_ridge,
        sum_repcn_ci: c.sum_repcn_ci,
        both_alleles_ge: c.both_alleles_ge,
        capture_lower_bound: c.capture_lower_bound,
        lower_bound_bp: c.lower_bound_bp,
        alleles,
        frameshift: &c.frameshift,
        repeat_mut: &c.repeat_mut,
        read_counts: c.read_counts,
        pack_gene: c.pack_gene.as_deref(),
        str_band: &c.str_band,
        str_zyg: c.str_zyg.as_deref(),
        str_flags: &c.str_flags,
        low_support: c.low_support,
        mosaic_repcn: &c.mosaic_repcn,
        mosaic_frac: &c.mosaic_frac,
        mosaic_switch: c.mosaic_switch.then_some(true),
        no_reads: no_reads_filter(c).map(|_| true),
        no_call_reason: NoCallReason::of(c),
        read_evidence: c.read_evidence.as_deref(),
        pool_evidence: c.pool_evidence.as_ref(),
        hemi_test: c.hemi_test,
    }
}

/// `(sample, irr_sinks, sex, provenance)` of [`write_json_report_with_sinks`]; the provenance
/// is any serializable object, written in its own field order.
pub type JsonHead<'a, P> = (
    &'a str,
    Option<&'a str>,
    Option<&'a SexReport>,
    Option<&'a P>,
);

#[derive(Serialize)]
struct JsonSampleReport<'a, P: Serialize> {
    schema: &'static str,
    version: &'static str,
    sample: &'a str,
    #[serde(skip_serializing_if = "Option::is_none")]
    irr_sinks: Option<&'a str>,
    #[serde(skip_serializing_if = "Option::is_none")]
    sex: Option<&'a SexReport>,
    #[serde(skip_serializing_if = "Option::is_none")]
    provenance: Option<&'a P>,
    #[serde(skip_serializing_if = "<[(String, u64)]>::is_empty")]
    contigs: &'a [(String, u64)],
    loci: Vec<JsonLocusView<'a>>,
}

/// Writes a human-readable structured `JSON` diagnostic report sorted by `contigs` into `writer`.
pub fn write_json_report_with_contigs<W: Write>(
    writer: &mut W,
    sample_name: &str,
    contigs: &[(String, u64)],
    calls: &[LocusCall],
) -> Result<(), CoreError> {
    let head: JsonHead<'_, ()> = (sample_name, None, None, None);
    write_json_report_with_sinks(writer, head, contigs, calls)
}

/// [`write_json_report_with_contigs`] with top-level `irr_sinks` label, `sex` report and
/// run `provenance` object (`head.1`, `head.2`, `head.3`, if any).
pub fn write_json_report_with_sinks<W: Write, P: Serialize>(
    writer: &mut W,
    (sample_name, irr_sinks, sex, provenance): JsonHead<'_, P>,
    contigs: &[(String, u64)],
    calls: &[LocusCall],
) -> Result<(), CoreError> {
    let head = (sample_name, irr_sinks, sex, provenance);
    write_json_report_filtered(writer, head, contigs, calls, PassGqParams::DEFAULT)
}

/// [`write_json_report_with_sinks`] with each locus's `filter` set by `pass_gq`, as
/// [`crate::vcf::write_vcf_filtered`] sets its `FILTER`.
pub fn write_json_report_filtered<W: Write, P: Serialize>(
    writer: &mut W,
    (sample_name, irr_sinks, sex, provenance): JsonHead<'_, P>,
    contigs: &[(String, u64)],
    calls: &[LocusCall],
    pass_gq: PassGqParams,
) -> Result<(), CoreError> {
    let calls_out: Vec<_> = calls.iter().map(LocusCall::in_output_order).collect();
    let loci = (sorted_call_indices(calls, contigs).into_iter())
        .map(|idx| locus_view(&calls_out[idx], pass_gq))
        .collect();
    let report = JsonSampleReport {
        schema: CALL_JSON_SCHEMA,
        version: crate::VERSION,
        sample: sample_name,
        irr_sinks,
        sex,
        provenance,
        contigs,
        loci,
    };
    serde_json::to_writer_pretty(&mut *writer, &report)
        .map_err(|e| CoreError::Serialization(e.to_string()))?;
    writeln!(writer).map_err(|e| io_to_core(&e))
}

/// Writes a human-readable structured `JSON` diagnostic report for `calls` into `writer`.
pub fn write_json_report<W: Write>(
    writer: &mut W,
    sample_name: &str,
    calls: &[LocusCall],
) -> Result<(), CoreError> {
    write_json_report_with_contigs(writer, sample_name, &[], calls)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genotype::{CalledAllele, EvidenceCounts, TechMode};
    use crate::repeat_mut::RepeatMutReport;

    fn sample_allele(repcn: u32, class_resolved: bool, alt_seq: Option<Vec<u8>>) -> CalledAllele {
        CalledAllele {
            repcn,
            ci_lo: repcn,
            ci_hi: repcn,
            allele_bp: repcn * 3,
            motif_counts: vec![repcn],
            branch_id: "default".to_owned(),
            alt_seq,
            class_resolved,
            purity: Some(1.0),
            somatic_sd: None,
            cpg_meth: None,
            spread: None,
            km_sized: false,
        }
    }

    fn sample_call() -> LocusCall {
        LocusCall {
            locus_id: "HTT".to_owned(),
            read_tech: TechMode::HiFi,
            chrom: "chr4".to_owned(),
            pos_1based: 3_074_877,
            end_1based: 3_074_933,
            ref_bases: b"ACAGCAG".to_vec(),
            has_pad_base: true,
            motifs_ref: vec![b"CAG".to_vec()],
            struc: "(CAG)n".to_owned(),
            ploidy: 2,
            alleles: vec![
                sample_allele(17, true, Some(b"CAG".repeat(17))),
                sample_allele(45, false, None),
            ],
            gq: 42,
            biallelic_ridge: false,
            sum_repcn_ci: None,
            both_alleles_ge: None,
            capture_lower_bound: false,
            lower_bound_bp: None,
            frameshift: None,
            repeat_mut: RepeatMutReport::default(),
            read_counts: EvidenceCounts::default(),
            pack_gene: Some("HTT".to_owned()),
            str_band: vec![Some("normal".to_owned()), Some("pathogenic".to_owned())],
            str_zyg: Some("affected".to_owned()),
            str_flags: Vec::new(),
            low_support: false,
            mosaic_repcn: Vec::new(),
            mosaic_frac: Vec::new(),
            mosaic_switch: false,
            read_evidence: None,
            pool_evidence: None,
            hemi_test: Some((0.48, 0.002)),
        }
    }

    #[test]
    fn lossless_fields_serialize_and_optional_ones_omit_when_empty()
    -> Result<(), Box<dyn std::error::Error>> {
        let contigs = vec![("chr4".to_owned(), 190_214_555)];
        let call = sample_call();
        let mut buf = Vec::new();
        write_json_report_with_contigs(&mut buf, "S1", &contigs, std::slice::from_ref(&call))?;
        let doc: serde_json::Value = serde_json::from_slice(&buf)?;
        assert_eq!(doc["schema"], CALL_JSON_SCHEMA);
        assert_eq!(doc["contigs"], serde_json::json!([["chr4", 190_214_555]]));
        assert_eq!(doc["loci"][0]["has_pad_base"], true);
        assert_eq!(
            doc["loci"][0]["hemi_test"],
            serde_json::json!([0.48, 0.002])
        );
        assert_eq!(doc["loci"][0]["alleles"][0]["class_resolved"], true);
        assert_eq!(doc["loci"][0]["alleles"][1]["class_resolved"], false);

        let mut bare = call;
        bare.has_pad_base = false;
        bare.hemi_test = None;
        let mut buf2 = Vec::new();
        write_json_report(&mut buf2, "S1", &[bare])?;
        let doc2: serde_json::Value = serde_json::from_slice(&buf2)?;
        assert!(doc2.get("contigs").is_none());
        assert_eq!(doc2["loci"][0]["has_pad_base"], false);
        assert!(doc2["loci"][0].get("hemi_test").is_none());
        Ok(())
    }

    #[test]
    fn post_pass_architecture_emits_only_for_non_degenerate_multi_read_consensus()
    -> Result<(), Box<dyn std::error::Error>> {
        let mut fmr1 = sample_call();
        fmr1.locus_id = "FXS_FMR1".to_owned();
        fmr1.motifs_ref = vec![b"CGG".to_vec(), b"AGG".to_vec()];
        fmr1.struc = "<TR>".to_owned();
        let seq = [b"CGG".repeat(9), b"AGG".to_vec(), b"CGG".repeat(10)].concat();
        fmr1.alleles[0] = sample_allele(20, true, Some(seq));
        fmr1.alleles[0].spread = Some(UnitSpread {
            min: 20,
            q1: 20,
            q3: 20,
            max: 20,
            support: 8,
        });
        // Allele 1 is non-spanning (alt_seq == None) -> omitted.
        let mut buf = Vec::new();
        write_json_report(&mut buf, "S1", std::slice::from_ref(&fmr1))?;
        let doc: serde_json::Value = serde_json::from_slice(&buf)?;
        assert_eq!(
            doc["loci"][0]["alleles"][0]["structure"],
            "(CGG){9}(AGG){1}(CGG){10}"
        );
        assert_eq!(doc["loci"][0]["alleles"][0]["longest_pure_run"], 10);
        assert_eq!(doc["loci"][0]["alleles"][0]["structure_strand"], "ref_plus");
        assert!(doc["loci"][0]["alleles"][1].get("structure").is_none());

        // Single-read / 2-read medoid -> omitted.
        fmr1.alleles[0].spread = Some(UnitSpread {
            min: 20,
            q1: 20,
            q3: 20,
            max: 20,
            support: 2,
        });
        let mut buf_low = Vec::new();
        write_json_report(&mut buf_low, "S1", std::slice::from_ref(&fmr1))?;
        let doc_low: serde_json::Value = serde_json::from_slice(&buf_low)?;
        assert!(doc_low["loci"][0]["alleles"][0].get("structure").is_none());

        // Degenerate (GCN)n -> omitted even with >= 3 supporting reads.
        let mut arx = sample_call();
        arx.locus_id = "EIEE1_ARX".to_owned();
        arx.motifs_ref = vec![
            b"CGC".to_vec(),
            b"GGC".to_vec(),
            b"TGC".to_vec(),
            b"AGC".to_vec(),
        ];
        arx.struc = "<TR>".to_owned();
        arx.alleles = vec![sample_allele(10, true, Some(b"CGC".repeat(10)))];
        arx.alleles[0].spread = Some(UnitSpread {
            min: 10,
            q1: 10,
            q3: 10,
            max: 10,
            support: 15,
        });
        let mut buf_arx = Vec::new();
        write_json_report(&mut buf_arx, "S1", &[arx])?;
        let doc_arx: serde_json::Value = serde_json::from_slice(&buf_arx)?;
        assert!(doc_arx["loci"][0]["alleles"][0].get("structure").is_none());
        Ok(())
    }

    #[test]
    fn post_pass_htt_fixed_literal_and_loi_safety() -> Result<(), Box<dyn std::error::Error>> {
        let mut htt = sample_call();
        htt.locus_id = "HD_HTT".to_owned();
        htt.motifs_ref = vec![b"CAG".to_vec(), b"CCG".to_vec()];
        htt.struc = "(CAG)nCAACAGCCGCCA(CCG)n".to_owned();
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
        let mut a0 = sample_allele(19, true, Some(norm_seq));
        a0.allele_bp = 90;
        a0.spread = Some(UnitSpread {
            min: 19,
            q1: 19,
            q3: 19,
            max: 19,
            support: 12,
        });
        let mut a1 = sample_allele(19, true, Some(loi_seq));
        a1.branch_id = "loss_of_interruption".to_owned();
        a1.allele_bp = 90;
        a1.spread = Some(UnitSpread {
            min: 19,
            q1: 19,
            q3: 19,
            max: 19,
            support: 12,
        });
        htt.alleles = vec![a0, a1];

        // Without full LocusSpec: normal emits exact literal; LOI does NOT fabricate CAACAGCCGCCA.
        let mut buf = Vec::new();
        write_json_report(&mut buf, "S1", std::slice::from_ref(&htt))?;
        let doc: serde_json::Value = serde_json::from_slice(&buf)?;
        assert_eq!(
            doc["loci"][0]["alleles"][0]["structure"],
            "(CAG){19}CAACAGCCGCCA(CCG){7}"
        );
        assert!(doc["loci"][0]["alleles"][1].get("structure").is_none());

        // With full LocusSpec: both normal and LOI emit their exact literals.
        let pack_text = std::fs::read_to_string(
            std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../packs/HD_HTT/pack.json"),
        )?;
        let spec = crate::catalog::load_pack_json(&pack_text, "hg38")?;
        let view = locus_view_with_spec(&htt, Some(&spec), PassGqParams::DEFAULT);
        assert_eq!(
            view.alleles[0].structure.as_deref(),
            Some("(CAG){19}CAACAGCCGCCA(CCG){7}")
        );
        assert_eq!(
            view.alleles[1].structure.as_deref(),
            Some("(CAG){19}CAGCAGCCGCCA(CCG){7}")
        );
        Ok(())
    }

    #[test]
    fn post_pass_motif_switch_and_long_vntr_never_fabricate_wrong_motif()
    -> Result<(), Box<dyn std::error::Error>> {
        let mut rfc1 = sample_call();
        rfc1.locus_id = "CANVAS_RFC1".to_owned();
        rfc1.motifs_ref = vec![b"AAAAG".to_vec(), b"AAGGG".to_vec()];
        rfc1.struc = "(AAAAG)n".to_owned();
        let aaggg = b"AAGGG".repeat(20);
        let acagg = b"ACAGG".repeat(20);
        let mut a0 = sample_allele(20, true, Some(aaggg));
        a0.allele_bp = 100;
        a0.motif_counts = vec![0, 20];
        a0.branch_id = "AAGGG_exp".to_owned();
        a0.spread = Some(UnitSpread {
            min: 20,
            q1: 20,
            q3: 20,
            max: 20,
            support: 12,
        });
        let mut a1 = sample_allele(20, true, Some(acagg));
        a1.allele_bp = 100;
        a1.motif_counts = vec![0, 0];
        a1.branch_id = "ACAGG_exp".to_owned();
        a1.spread = a0.spread;
        rfc1.alleles = vec![a0, a1];

        let mut buf = Vec::new();
        write_json_report(&mut buf, "S1", &[rfc1])?;
        let doc: serde_json::Value = serde_json::from_slice(&buf)?;
        assert_eq!(doc["loci"][0]["alleles"][0]["structure"], "(AAGGG){20}");
        assert_eq!(doc["loci"][0]["alleles"][0]["longest_pure_run"], 20);
        assert!(doc["loci"][0]["alleles"][1].get("structure").is_none());

        // Coding VNTR (>= 20 bp motif, e.g. MUC1 60 bp) omits STR architecture in post-pass.
        let mut muc1 = sample_call();
        muc1.locus_id = "ADTKD_MUC1".to_owned();
        let unit60 = b"ACCCC".repeat(12);
        muc1.motifs_ref = vec![unit60.clone()];
        muc1.struc = "<TR>".to_owned();
        let mut mv = sample_allele(5, true, Some(unit60.repeat(5)));
        mv.allele_bp = 300;
        mv.spread = Some(UnitSpread {
            min: 5,
            q1: 5,
            q3: 5,
            max: 5,
            support: 15,
        });
        muc1.alleles = vec![mv];
        let mut buf_m = Vec::new();
        write_json_report(&mut buf_m, "S1", &[muc1])?;
        let doc_m: serde_json::Value = serde_json::from_slice(&buf_m)?;
        assert!(doc_m["loci"][0]["alleles"][0].get("structure").is_none());
        Ok(())
    }
}
