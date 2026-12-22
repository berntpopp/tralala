//! `JSON` report views of [`crate::vcf`] (`write_json_report`).

use std::io::Write;

use serde::Serialize;

use crate::automaton::FrameshiftCall;
use crate::catalog::SexReport;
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
    pub(crate) alt_seq: Option<String>,
    pub(crate) purity: Option<f64>,
    pub(crate) somatic_sd: Option<f64>,
    pub(crate) cpg_meth: Option<f64>,
    pub(crate) spread: Option<UnitSpread>,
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
            alt_seq: a
                .alt_seq
                .as_ref()
                .map(|s| String::from_utf8_lossy(s).into_owned()),
            purity: a.purity,
            somatic_sd: a.somatic_sd,
            cpg_meth: a.cpg_meth,
            spread: a.spread,
        }
    }
}

#[derive(Serialize)]
struct JsonLocusView<'a> {
    locus_id: &'a str,
    chrom: &'a str,
    pos_1based: u64,
    end_1based: u64,
    ref_bases: String,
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
    let order = sorted_call_indices(calls, contigs);
    let mut loci_views = Vec::with_capacity(calls.len());
    let calls_out: Vec<_> = calls.iter().map(LocusCall::in_output_order).collect();
    for idx in order {
        let c = &*calls_out[idx];
        // The interval `REPCI` prints; an open upper end (`.` there) is `null`.
        let alleles = (c.alleles.iter())
            .map(|a| {
                let (ci_lo, ci_hi) = a.reported_ci();
                JsonAlleleView {
                    ci_lo,
                    ci_hi,
                    ..JsonAlleleView::from(a)
                }
            })
            .collect();
        loci_views.push(JsonLocusView {
            locus_id: &c.locus_id,
            chrom: &c.chrom,
            pos_1based: c.pos_1based,
            end_1based: c.end_1based,
            ref_bases: String::from_utf8_lossy(&c.ref_bases).into_owned(),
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
        });
    }
    let report = JsonSampleReport {
        schema: CALL_JSON_SCHEMA,
        version: crate::VERSION,
        sample: sample_name,
        irr_sinks,
        sex,
        provenance,
        loci: loci_views,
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
