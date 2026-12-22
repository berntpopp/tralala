//! Deterministic `VCFv4.2` and structured `JSON` serializers (`Opus I6` & `Opus M7`).

use std::collections::BTreeMap;
use std::io::Write;

use serde::Serialize;

use crate::automaton::FrameshiftCall;
use crate::catalog::SexReport;
use crate::error::CoreError;
use crate::genotype::read_evidence::{PoolEvidence, ReadEvidence};
use crate::genotype::{EvidenceCounts, LocusCall};
use crate::repeat_mut::RepeatMutReport;
use crate::vcf_alleles::{AlleleText, SymbolicAlts, joined_bands, optional_formats, symbolic_alts};
use crate::vcf_json::JsonAlleleView;
use crate::vcf_mut::{
    NoCallReason, VCF_MUT_META, append_ridge_info, build_tr_filter, format_tsv_vmut,
    write_sibling_vntrmut,
};

const VCF_FORMAT_KEYS: &str = "GT:AL:MC:REPCN:REPCI:GQ:AP:SOM_SD:METH:FS:ALLR:ALIQR:SD";

fn io_to_core(err: &std::io::Error) -> CoreError {
    CoreError::Serialization(err.to_string())
}

fn sorted_call_indices(calls: &[LocusCall], contigs: &[(String, u64)]) -> Vec<usize> {
    let mut contig_rank: BTreeMap<&str, usize> = BTreeMap::new();
    for (idx, (name, _)) in contigs.iter().enumerate() {
        contig_rank.entry(name.as_str()).or_insert(idx);
    }
    let mut order: Vec<usize> = (0..calls.len()).collect();
    order.sort_by(|&ia, &ib| {
        let a = &calls[ia];
        let b = &calls[ib];
        let ra = contig_rank
            .get(a.chrom.as_str())
            .copied()
            .unwrap_or(usize::MAX);
        let rb = contig_rank
            .get(b.chrom.as_str())
            .copied()
            .unwrap_or(usize::MAX);
        ra.cmp(&rb)
            .then_with(|| a.chrom.cmp(&b.chrom))
            .then_with(|| a.pos_1based.cmp(&b.pos_1based))
            .then_with(|| a.locus_id.cmp(&b.locus_id))
    });
    order
}

fn write_vcf_header<W: Write>(
    writer: &mut W,
    (sample_name, meta): (&str, &[String]),
    contigs: &[(String, u64)],
    symbolic: &SymbolicAlts,
) -> Result<(), CoreError> {
    writeln!(writer, "##fileformat=VCFv4.2").map_err(|e| io_to_core(&e))?;
    writeln!(writer, "##source=tralala-v{}", crate::VERSION).map_err(|e| io_to_core(&e))?;
    for line in meta {
        writeln!(writer, "{line}").map_err(|e| io_to_core(&e))?;
    }
    for (name, len) in contigs {
        writeln!(writer, "##contig=<ID={name},length={len}>").map_err(|e| io_to_core(&e))?;
    }
    for ((n, suffix), description) in symbolic {
        writeln!(
            writer,
            "##ALT=<ID=STR{n}{suffix},Description=\"{description}\">"
        )
        .map_err(|e| io_to_core(&e))?;
    }
    write_vcf_meta_definitions(writer)?;
    writeln!(
        writer,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}"
    )
    .map_err(|e| io_to_core(&e))
}

fn write_vcf_meta_definitions<W: Write>(writer: &mut W) -> Result<(), CoreError> {
    const META: &[&str] = &[
        "##INFO=<ID=TRID,Number=1,Type=String,Description=\"Tandem repeat locus identifier\">",
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of reference repeat\">",
        "##INFO=<ID=MOTIFS,Number=.,Type=String,Description=\"Reference-oriented repeat motifs\">",
        "##INFO=<ID=STRUC,Number=1,Type=String,Description=\"Repeat structure summary\">",
        "##INFO=<ID=CLASS,Number=.,Type=String,Description=\"Structural branch ID per allele\">",
        "##INFO=<ID=BIALLELIC_RIDGE,Number=0,Type=Flag,Description=\"Supra-fragment sum ridge\">",
        "##INFO=<ID=STR_BAND,Number=.,Type=String,Description=\"Clinical band per allele in CLASS order (pack loci only)\">",
        "##INFO=<ID=STR_ZYG,Number=1,Type=String,Description=\"Clinical status: affected, at_risk (rule met only with reduced-penetrance alleles), carrier, unaffected or inconclusive (pack loci only)\">",
        "##INFO=<ID=STR_FLAGS,Number=.,Type=String,Description=\"Clinical flags (CLASS_UNRESOLVED: allele class not seen, worst plausible band reported; SINGLE_READ_ALLELE: an allele from one spanning long read, STR_ZYG inconclusive; LOWER_BOUND_SIZE: the longest allele is sized only from long-read ends inside the repeat, so its REPCN is a lower bound (>=, the longest observed in-repeat tail) and the upper end of its REPCI is an extrapolation; MOSAIC_<BAND>: a mosaic allele (MOSAIC_REPCN) in that band, STR_ZYG not unaffected at premutation or worse; LongGqHomLean, LongGqSomaticSe, LongGqMixedMotif: long-read GQ capped for one-sided +-1-unit reads, an imprecise somatic median, an impure mixed-motif allele; SizeUncertain: a long-read call PASSing on certain clinical bands (pass_gq.long_band_pass) whose GQ is under the floor, its size not confident even to long_gq.size_tolerance_frac; THIN_EVIDENCE: reads at the locus, too few for a genotype, FILTER NotAssessable; CAPTURE_POOL_EMPTY: capture locus covered, but without in-repeat pairs an expansion cannot be assessed, FILTER NotAssessable; UNENCLOSABLE: short reads, no read encloses the locus and an allele is longer than a read can enclose with no partial read through its counted repeat, so its exact size rests on partial and paired reads: GQ capped under the PASS floor, FILTER LowGQ)\">",
        "##INFO=<ID=SUMMED_MOTIFS,Number=0,Type=Flag,Description=\"Multi-motif catalog line without a pack; REPCN sums all motifs\">",
        "##INFO=<ID=MOSAIC_REPCN,Number=.,Type=Integer,Description=\"Counted repeat units (REPCN convention) of each minority (mosaic) component; on clinical loci GT is never rewritten, so it may also be a GT allele\">",
        "##INFO=<ID=MOSAIC_FRAC,Number=.,Type=Float,Description=\"Estimated share of the sample's molecules at the locus per MOSAIC_REPCN component\">",
        "##INFO=<ID=FS_VAR,Number=1,Type=String,Description=\"Detected VNTR frameshift variant\">",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
        "##FORMAT=<ID=AL,Number=.,Type=Integer,Description=\"Allele repeat lengths in bp\">",
        "##FORMAT=<ID=MC,Number=.,Type=String,Description=\"Per-motif unit counts per allele\">",
        "##FORMAT=<ID=REPCN,Number=1,Type=String,Description=\"Clinical repeat copy counts\">",
        "##FORMAT=<ID=REPCI,Number=1,Type=String,Description=\"95% HPD repeat copy intervals that set STR_BAND and STR_ZYG (FILTER=PoolShared: widened after the band was set); an upper end '.' is open and its lower end is taken from the reads (FILTER=LowerBound marks alleles longer than the reads)\">",
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">",
        "##FORMAT=<ID=AP,Number=.,Type=Float,Description=\"Allele sequence purity\">",
        "##FORMAT=<ID=SOM_SD,Number=.,Type=Float,Description=\"Somatic mosaicism SD in units\">",
        "##FORMAT=<ID=METH,Number=.,Type=Float,Description=\"Mean haplotype CpG methylation\">",
        "##FORMAT=<ID=FS,Number=1,Type=String,Description=\"Frameshift variant|mut|wt counts\">",
        "##FORMAT=<ID=ALLR,Number=.,Type=String,Description=\"Per-allele min-max unit count over supporting long reads\">",
        "##FORMAT=<ID=ALIQR,Number=.,Type=String,Description=\"Per-allele interquartile unit-count range over supporting long reads\">",
        "##FORMAT=<ID=SD,Number=.,Type=Integer,Description=\"Per-allele supporting long-read count\">",
    ];
    for line in META.iter().chain(VCF_MUT_META.iter()) {
        writeln!(writer, "{line}").map_err(|e| io_to_core(&e))?;
    }
    Ok(())
}

pub(crate) fn sanitize_vcf_token(raw: &str) -> String {
    raw.chars()
        .map(|ch| match ch {
            ';' | ',' | '=' | '\t' | '\n' | '\r' | ' ' => '_',
            other => other,
        })
        .collect()
}

/// `INFO`; `classes`: `CLASS`, `None` without alleles.
fn build_info_field(call: &LocusCall, classes: Option<&str>) -> String {
    let motifs = if call.motifs_ref.is_empty() {
        "N".to_owned()
    } else {
        call.motifs_ref
            .iter()
            .map(|m| String::from_utf8_lossy(m).into_owned())
            .collect::<Vec<_>>()
            .join(",")
    };
    let struc = sanitize_vcf_token(&call.struc);
    let mut info = format!(
        "TRID={};END={};MOTIFS={motifs};STRUC={struc}",
        sanitize_vcf_token(&call.locus_id),
        call.end_1based
    );
    if let Some(classes) = classes {
        info.push_str(";CLASS=");
        info.push_str(classes);
    }
    if call.biallelic_ridge {
        info.push_str(";BIALLELIC_RIDGE");
    }
    if call.pack_gene.is_none() && call.motifs_ref.len() > 1 {
        info.push_str(";SUMMED_MOTIFS");
    }
    if !call.str_band.is_empty() {
        info.push_str(";STR_BAND=");
        info.push_str(&joined_bands(call));
    }
    if let Some(z) = &call.str_zyg {
        info.push_str(";STR_ZYG=");
        info.push_str(z);
    }
    if !call.str_flags.is_empty() {
        info.push_str(";STR_FLAGS=");
        info.push_str(&call.str_flags.join(","));
    }
    append_ridge_info(call, &mut info);
    if let Some(fs) = &call.frameshift {
        info.push_str(";FS_VAR=");
        info.push_str(&sanitize_fs_token(&fs.variant_name));
    }
    info
}

/// [`sanitize_vcf_token`] plus `:` and `|`, which separate `FORMAT` keys and `FS` parts.
fn sanitize_fs_token(raw: &str) -> String {
    sanitize_vcf_token(raw).replace([':', '|'], "_")
}

fn format_sanitized_fs(fs: Option<&FrameshiftCall>) -> String {
    fs.map_or_else(
        || ".".to_owned(),
        |f| {
            format!(
                "{}|{}|{}",
                sanitize_fs_token(&f.variant_name),
                f.mut_count,
                f.wt_count
            )
        },
    )
}

fn build_sample_field(call: &LocusCall, text: &AlleleText) -> String {
    let gq = call.gq.min(99);
    let fs = format_sanitized_fs(call.frameshift.as_ref());
    let (quality, reads) = optional_formats(call);
    format!(
        "{}:{}:{}:{}:{}:{gq}:{quality}:{fs}:{reads}",
        text.gt, text.al_bp, text.mc, text.copies, text.ci
    )
}

/// `NoReads` (#45) or `NotAssessable` (ws-48) for a locus present in the sample without alleles.
fn no_reads_filter(call: &LocusCall) -> Option<&'static str> {
    NoCallReason::of(call).map(NoCallReason::filter)
}

/// Missing `GT` with one `.` per allele (`.` for an absent locus).
fn missing_gt(call: &LocusCall) -> String {
    vec!["."; call.ploidy.max(1)].join("/")
}

/// Writes sorted, deterministic `VCFv4.2` records (`bench.py` drop-in compatible) into `writer`.
pub fn write_vcf<W: Write>(
    writer: &mut W,
    sample_name: &str,
    contigs: &[(String, u64)],
    calls: &[LocusCall],
) -> Result<(), CoreError> {
    write_vcf_with_meta(writer, (sample_name, &[]), contigs, calls)
}

/// [`write_vcf`] with extra `##` header lines (`head.1`, written verbatim after `##source`).
pub fn write_vcf_with_meta<W: Write>(
    writer: &mut W,
    head: (&str, &[String]),
    contigs: &[(String, u64)],
    calls: &[LocusCall],
) -> Result<(), CoreError> {
    let pg = crate::genotype::pass_gq::PassGqParams::DEFAULT;
    write_vcf_filtered(writer, head, contigs, calls, pg)
}

/// [`write_vcf_with_meta`] with `FILTER=LowGQ` below each call's `pass_gq` floor (by `read_tech`).
pub fn write_vcf_filtered<W: Write>(
    writer: &mut W,
    head: (&str, &[String]),
    contigs: &[(String, u64)],
    calls: &[LocusCall],
    pass_gq: crate::genotype::pass_gq::PassGqParams,
) -> Result<(), CoreError> {
    let calls_out: Vec<_> = calls.iter().map(LocusCall::in_output_order).collect();
    let symbolic = symbolic_alts(calls_out.iter().map(AsRef::as_ref));
    let meta = crate::genotype::pool_shared::header_meta(head.1, calls);
    write_vcf_header(writer, (head.0, &meta), contigs, &symbolic)?;
    let order = sorted_call_indices(calls, contigs);

    for idx in order {
        let call: &LocusCall = &calls_out[idx];
        let id_col = sanitize_vcf_token(&call.locus_id);
        let ref_col = if call.ref_bases.is_empty() {
            "N".to_owned()
        } else {
            String::from_utf8_lossy(&call.ref_bases).into_owned()
        };
        if call.ploidy == 0 || call.alleles.is_empty() {
            let info = build_info_field(call, None);
            let (gt, flt) = (missing_gt(call), no_reads_filter(call).unwrap_or("PASS"));
            writeln!(
                writer,
                "{}\t{}\t{id_col}\t{ref_col}\t.\t.\t{flt}\t{info}\t{VCF_FORMAT_KEYS}\t{gt}:.:.:.:.:.:.:.:.:.",
                call.chrom, call.pos_1based
            )
            .map_err(|e| io_to_core(&e))?;
            write_sibling_vntrmut(writer, call, &id_col)?;
            continue;
        }
        let text = AlleleText::of(call);
        let flt_col = build_tr_filter(call, pass_gq);
        let info = build_info_field(call, Some(&text.class));
        let sample = build_sample_field(call, &text);
        writeln!(
            writer,
            "{}\t{}\t{id_col}\t{ref_col}\t{}\t.\t{flt_col}\t{info}\t{VCF_FORMAT_KEYS}\t{sample}",
            call.chrom, call.pos_1based, text.alt
        )
        .map_err(|e| io_to_core(&e))?;
        write_sibling_vntrmut(writer, call, &id_col)?;
    }
    Ok(())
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

impl<'a> From<&'a LocusCall> for JsonLocusView<'a> {
    /// `c` in output order ([`LocusCall::in_output_order`]).
    fn from(c: &'a LocusCall) -> Self {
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
        Self {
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
        }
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
    let order = sorted_call_indices(calls, contigs);
    let calls_out: Vec<_> = calls.iter().map(LocusCall::in_output_order).collect();
    let loci = (order.into_iter())
        .map(|idx| JsonLocusView::from(&*calls_out[idx]))
        .collect();
    let report = JsonSampleReport {
        version: crate::VERSION,
        sample: sample_name,
        irr_sinks,
        sex,
        provenance,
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

const TSV_HEADER: &str = "sample\tlocus\tchrom\tpos\tend\tmotifs\tploidy\tgt\trepcn\trepci\tal_bp\tmc\tclass\tgq\tridge\tfs\tenclosing\tspanning\tanchored_irr\tpaired_irr\tcensored_long\tvmut_status\tvmut\tstr_band\tstr_zyg\tstr_flags";

/// Trailing `str_band`, `str_zyg`, `str_flags` `TSV` columns (`.` when absent; a no-call's `FILTER` appended).
fn format_tsv_clinical(call: &LocusCall) -> String {
    let or_dot = |s: String| if s.is_empty() { ".".to_owned() } else { s };
    let flags: Vec<&str> = call
        .str_flags
        .iter()
        .map(String::as_str)
        .chain(no_reads_filter(call))
        .collect();
    format!(
        "{}\t{}\t{}",
        or_dot(joined_bands(call)),
        call.str_zyg.as_deref().unwrap_or("."),
        or_dot(flags.join(","))
    )
}

/// Writes a deterministic per-locus summary `TSV` table into `writer`.
pub fn write_tsv_report<W: Write>(
    writer: &mut W,
    sample_name: &str,
    contigs: &[(String, u64)],
    calls: &[LocusCall],
) -> Result<(), CoreError> {
    writeln!(writer, "{TSV_HEADER}").map_err(|e| io_to_core(&e))?;
    let order = sorted_call_indices(calls, contigs);
    for idx in order {
        let call: &LocusCall = &calls[idx].in_output_order();
        let motifs = if call.motifs_ref.is_empty() {
            "N".to_owned()
        } else {
            call.motifs_ref
                .iter()
                .map(|m| String::from_utf8_lossy(m).into_owned())
                .collect::<Vec<_>>()
                .join(",")
        };
        let (gt, repeats) = format_tsv_alleles(call);
        let fs = format_sanitized_fs(call.frameshift.as_ref());
        let (vmut_st, vmut_str) = format_tsv_vmut(&call.repeat_mut);
        let rc = &call.read_counts;
        let id_col = sanitize_vcf_token(&call.locus_id);
        let clinical = format_tsv_clinical(call);
        writeln!(
            writer,
            "{sample_name}\t{id_col}\t{}\t{}\t{}\t{motifs}\t{}\t{gt}\t{repeats}\t{}\t{}\t{fs}\t{}\t{}\t{}\t{}\t{}\t{vmut_st}\t{vmut_str}\t{clinical}",
            call.chrom,
            call.pos_1based,
            call.end_1based,
            call.ploidy,
            call.gq.min(99),
            u8::from(call.biallelic_ridge),
            rc.enclosing,
            rc.spanning_pairs,
            rc.anchored_irr,
            rc.paired_irr,
            rc.censored_long,
        )
        .map_err(|e| io_to_core(&e))?;
    }
    Ok(())
}

/// `gt`, and the `repcn` to `class` columns.
fn format_tsv_alleles(call: &LocusCall) -> (String, String) {
    if call.ploidy == 0 || call.alleles.is_empty() {
        return (missing_gt(call), ["."; 5].join("\t"));
    }
    let t = AlleleText::of(call);
    (t.gt, [t.copies, t.ci, t.al_bp, t.mc, t.class].join("\t"))
}
