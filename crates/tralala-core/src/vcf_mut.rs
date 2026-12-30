//! Sibling `<VNTRMUT>` `VCFv4.2` emitter, clinical `FILTER` builder, and supra-fragment ridge `INFO` tags.

use std::fmt::Write as _;
use std::io::Write;

use crate::error::CoreError;
use crate::genotype::LocusCall;
use crate::genotype::no_reads::THIN_EVIDENCE_FLAG;
use crate::genotype::par_split::PAR_UNRESOLVED_FLAG;
use crate::genotype::pass_gq::PassGqParams;
use crate::genotype::pool_only::{CAPTURE_POOL_EMPTY_FLAG, POOL_ONLY_FLAG};
use crate::genotype::pool_shared::POOL_SHARED_FLAG;
use crate::genotype::reference_mismatch::REFERENCE_MISMATCH_FLAG;
use crate::genotype::satellite::SATELLITE_FLAG;
use crate::num::f64_to_u32_clamped;
use crate::repeat_mut::{RepeatMutReport, RepeatMutStatus, VntrMutFilter, VntrMutationCall};
use crate::vcf::sanitize_vcf_token;

/// Additional `VCFv4.2` header definitions for clinical `FILTER`s, ridge `INFO`s, and `<VNTRMUT>`.
pub(crate) const VCF_MUT_META: &[&str] = &[
    "##FILTER=<ID=LowDepth,Description=\"Insufficient repeat or haplotype read depth\">",
    "##FILTER=<ID=LowGQ,Description=\"GQ below the read type's floor (##tralala_low_gq_below; not on band-certain long-read calls, pass_gq.long_band_pass)\">",
    "##FILTER=<ID=LowSupport,Description=\"Second allele at GQ <= 5 with no enclosing/IRR support or a het minor allele from at most pass_gq.thin_het_max_minor_reads reads (short), or a single spanning long read, or reads of a possible second allele that would change STR_ZYG (long)\">",
    "##FILTER=<ID=NoReads,Description=\"No informative reads at the locus\">",
    "##FILTER=<ID=NotAssessable,Description=\"Reads present but the locus cannot be assessed (see STR_FLAGS: THIN_EVIDENCE, CAPTURE_POOL_EMPTY)\">",
    "##FILTER=<ID=SumRidge,Description=\"Supra-fragment biallelic expansion ridge\">",
    "##FILTER=<ID=MosaicSwitch,Description=\"GT is a majority homozygote replacing a het whose longer allele fits as a minority share (MOSAIC_REPCN); allelic bias can mimic it\">",
    "##FILTER=<ID=LowerBound,Description=\"An allele longer than the reads is a lower bound (its REPCI stays the HPD that set STR_BAND): the motif GC lies outside the flank GC the sample was fitted on, and too few pure in-repeat pairs show it keeps such reads; or, in amplicon and Cas9 data, no read encloses it\">",
    "##FILTER=<ID=PoolOnly,Description=\"A supra-fragment allele sized by pooled in-repeat pairs with too few locus-anchored IRRs (STR_FLAGS=POOL_ONLY)\">",
    "##FILTER=<ID=SatelliteFlank,Description=\"Locus flank is a satellite of its motif: in-repeat pairs unusable, an allele longer than a read is a flanking lower bound (STR_FLAGS=SATELLITE_FLANK)\">",
    "##FILTER=<ID=WideCI,Description=\"An allele 95% CI spans >= 6 repeat units (imprecise length; not on band-certain long-read calls, pass_gq.long_band_pass)\">",
    "##FILTER=<ID=AlleleDropout,Description=\"Suspected allele dropout: under 5 reads on one allele of a heterozygous amplicon or phased long-read het\">",
    "##FILTER=<ID=StrandBias,Description=\"Mutant support confined to a single sequencing strand\">",
    "##FILTER=<ID=NovelReview,Description=\"Uncataloged frame-rule mutation candidate requiring review\">",
    "##FILTER=<ID=HpNoise,Description=\"Long-read homopolymer slips in this sample too frequent to rule out a het frameshift in that run\">",
    "##ALT=<ID=VNTRMUT,Description=\"Intra-repeat mutation evaluation\">",
    "##INFO=<ID=SUMCN,Number=1,Type=Integer,Description=\"Sum of diploid repeat copy numbers on ridge\">",
    "##INFO=<ID=SUMCI,Number=1,Type=String,Description=\"95% HPD interval of diploid repeat copy sum\">",
    "##INFO=<ID=BOTH_GE,Number=1,Type=Integer,Description=\"95% credible lower bound on both alleles\">",
    "##INFO=<ID=CAPTURE_LB,Number=0,Type=Flag,Description=\"Supra-fragment capture lower-bound estimate\">",
    "##INFO=<ID=VMUT_TRID,Number=1,Type=String,Description=\"Parent tandem repeat locus ID for VNTRMUT\">",
    "##INFO=<ID=VMUT_STATUS,Number=1,Type=String,Description=\"Intra-repeat mutation evaluation status\">",
    "##INFO=<ID=VMUT,Number=.,Type=String,Description=\"Canonical 3'-normalized intra-unit mutation\">",
    "##INFO=<ID=VMUT_ID,Number=.,Type=String,Description=\"Matched catalog variant ID or . for novel\">",
    "##INFO=<ID=VMUT_TIER,Number=.,Type=String,Description=\"Mutation discovery tier (catalog|novel)\">",
    "##INFO=<ID=VMUT_UNIT,Number=.,Type=String,Description=\"Wild-type repeat unit symbol\">",
    "##INFO=<ID=VMUT_POS,Number=.,Type=Integer,Description=\"1-based canonical edit offset in unit\">",
    "##INFO=<ID=VMUT_FRAME,Number=.,Type=Integer,Description=\"Net base-pair length delta in unit\">",
    "##INFO=<ID=VMUT_HAP,Number=.,Type=String,Description=\"Phased carrier haplotype (1, 2, or .)\">",
    "##INFO=<ID=VMUT_IDX5,Number=.,Type=String,Description=\"1-based 5'-to-3' mutant unit index or .\">",
    "##INFO=<ID=VMUT_IDX3,Number=.,Type=String,Description=\"0-based 3'-distance unit index or .\">",
    "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Effective diagnostic read depth\">",
    "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Wild-type and mutant supporting read counts\">",
];

/// `VCFv4.5` header definitions for clinical `FILTER`s, `<VNTRMUT>`, site `VMUT_TRID`, and
/// per-sample `FORMAT` `VMUT_*` fields (moving per-sample tags out of `INFO` for `bcftools merge -m id`).
pub(crate) const VCF_MUT_V45_META: &[&str] = &[
    "##FILTER=<ID=LowDepth,Description=\"Insufficient repeat or haplotype read depth\">",
    "##FILTER=<ID=LowGQ,Description=\"GQ below the read type's floor (##tralala_low_gq_below; not on band-certain long-read calls, pass_gq.long_band_pass)\">",
    "##FILTER=<ID=LowSupport,Description=\"Second allele at GQ <= 5 with no enclosing/IRR support or a het minor allele from at most pass_gq.thin_het_max_minor_reads reads (short), or a single spanning long read, or reads of a possible second allele that would change STR_ZYG (long)\">",
    "##FILTER=<ID=NoReads,Description=\"No informative reads at the locus\">",
    "##FILTER=<ID=NotAssessable,Description=\"Reads present but the locus cannot be assessed (see STR_FLAGS: THIN_EVIDENCE, CAPTURE_POOL_EMPTY)\">",
    "##FILTER=<ID=SumRidge,Description=\"Supra-fragment biallelic expansion ridge\">",
    "##FILTER=<ID=MosaicSwitch,Description=\"GT is a majority homozygote replacing a het whose longer allele fits as a minority share (MOSAIC_REPCN); allelic bias can mimic it\">",
    "##FILTER=<ID=LowerBound,Description=\"An allele longer than the reads is a lower bound (its REPCI stays the HPD that set STR_BAND): the motif GC lies outside the flank GC the sample was fitted on, and too few pure in-repeat pairs show it keeps such reads; or, in amplicon and Cas9 data, no read encloses it\">",
    "##FILTER=<ID=PoolOnly,Description=\"A supra-fragment allele sized by pooled in-repeat pairs with too few locus-anchored IRRs (STR_FLAGS=POOL_ONLY)\">",
    "##FILTER=<ID=SatelliteFlank,Description=\"Locus flank is a satellite of its motif: in-repeat pairs unusable, an allele longer than a read is a flanking lower bound (STR_FLAGS=SATELLITE_FLANK)\">",
    "##FILTER=<ID=WideCI,Description=\"An allele 95% CI spans >= 6 repeat units (imprecise length; not on band-certain long-read calls, pass_gq.long_band_pass)\">",
    "##FILTER=<ID=AlleleDropout,Description=\"Suspected allele dropout: under 5 reads on one allele of a heterozygous amplicon or phased long-read het\">",
    "##FILTER=<ID=StrandBias,Description=\"Mutant support confined to a single sequencing strand\">",
    "##FILTER=<ID=NovelReview,Description=\"Uncataloged frame-rule mutation candidate requiring review\">",
    "##FILTER=<ID=HpNoise,Description=\"Long-read homopolymer slips in this sample too frequent to rule out a het frameshift in that run\">",
    "##ALT=<ID=VNTRMUT,Description=\"Intra-repeat mutation evaluation\">",
    "##INFO=<ID=VMUT_TRID,Number=1,Type=String,Description=\"Parent tandem repeat locus ID for VNTRMUT\">",
    "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Effective diagnostic read depth\">",
    "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Wild-type and mutant supporting read counts\">",
    "##FORMAT=<ID=VMUT_STATUS,Number=1,Type=String,Description=\"Intra-repeat mutation evaluation status\">",
    "##FORMAT=<ID=VMUT,Number=.,Type=String,Description=\"Canonical 3'-normalized intra-unit mutation (':' escaped to '_')\">",
    "##FORMAT=<ID=VMUT_ID,Number=.,Type=String,Description=\"Matched catalog variant ID or . for novel\">",
    "##FORMAT=<ID=VMUT_TIER,Number=.,Type=String,Description=\"Mutation discovery tier (catalog|novel)\">",
    "##FORMAT=<ID=VMUT_UNIT,Number=.,Type=String,Description=\"Wild-type repeat unit symbol\">",
    "##FORMAT=<ID=VMUT_POS,Number=.,Type=Integer,Description=\"1-based canonical edit offset in unit\">",
    "##FORMAT=<ID=VMUT_FRAME,Number=.,Type=Integer,Description=\"Net base-pair length delta in unit\">",
    "##FORMAT=<ID=VMUT_HAP,Number=.,Type=String,Description=\"Phased carrier haplotype (1, 2, or .)\">",
    "##FORMAT=<ID=VMUT_IDX5,Number=.,Type=String,Description=\"1-based 5'-to-3' mutant unit index or .\">",
    "##FORMAT=<ID=VMUT_IDX3,Number=.,Type=String,Description=\"0-based 3'-distance unit index or .\">",
];

const VCF_V45_VMUT_FORMAT_KEYS: &str = "GT:GQ:FT:DP:AD:VMUT_STATUS:VMUT:VMUT_ID:VMUT_TIER:VMUT_UNIT:VMUT_POS:VMUT_FRAME:VMUT_HAP:VMUT_IDX5:VMUT_IDX3";

/// Why a locus present in the sample has no alleles (`JSON` `no_call_reason`, ws-48): read
/// from the `STR_FLAGS` the clearing site set, so the flag is the one record of it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub(crate) enum NoCallReason {
    /// No informative read at the locus (pooled pairs alone are not the locus's reads).
    NoReads,
    /// Reads at the locus, too few for a genotype (`sink_gate.no_reads`).
    ThinEvidence,
    /// Capture: reads at the locus, but no pooled pairs to assess an expansion.
    CapturePoolEmpty,
}

impl NoCallReason {
    /// The reason for `call`, `None` when it has alleles or is absent from the sample.
    pub(crate) fn of(call: &LocusCall) -> Option<Self> {
        if call.ploidy == 0 || !call.alleles.is_empty() {
            return None;
        }
        let has = |flag: &str| call.str_flags.iter().any(|f| f == flag);
        Some(if has(CAPTURE_POOL_EMPTY_FLAG) {
            Self::CapturePoolEmpty
        } else if has(THIN_EVIDENCE_FLAG) {
            Self::ThinEvidence
        } else {
            Self::NoReads
        })
    }

    /// The `FILTER`: `NoReads` only when the locus has no reads.
    pub(crate) const fn filter(self) -> &'static str {
        match self {
            Self::NoReads => NO_READS_FILTER,
            Self::ThinEvidence | Self::CapturePoolEmpty => NOT_ASSESSABLE_FILTER,
        }
    }
}

/// `FILTER` of a locus without reads.
pub(crate) const NO_READS_FILTER: &str = "NoReads";
/// `FILTER` of a no-call whose locus has reads (ws-48).
pub(crate) const NOT_ASSESSABLE_FILTER: &str = "NotAssessable";

/// [`sanitize_vcf_token`] plus `|`, which separates per-carrier `VMUT_*` values.
fn sanitize_tok(raw: &str) -> String {
    sanitize_vcf_token(raw).replace('|', "_")
}

/// [`sanitize_tok`] plus `:`, which separates `VCF` `FORMAT` subfields.
fn sanitize_fmt_tok(raw: &str) -> String {
    sanitize_tok(raw).replace(':', "_")
}

/// The filters about the place rather than the alleles: they hold for a locus without any too.
fn site_filters(call: &LocusCall) -> Vec<&'static str> {
    let has = |flag: &str| call.str_flags.iter().any(|f| f == flag);
    let mut filters = Vec::new();
    if has(PAR_UNRESOLVED_FLAG) {
        filters.push("ParUnresolved");
    }
    if has(REFERENCE_MISMATCH_FLAG) {
        filters.push("ReferenceMismatch");
    }
    filters
}

/// The `FILTER` column of `filters`, `PASS` for none.
fn joined(filters: &[&str]) -> String {
    if filters.is_empty() {
        "PASS".to_owned()
    } else {
        filters.join(";")
    }
}

/// Computes the clinical `FILTER` string for a parent tandem-repeat `VCF` row.
#[must_use]
pub(crate) fn build_tr_filter(call: &LocusCall, pass_gq: PassGqParams) -> String {
    if call.ploidy == 0 || call.alleles.is_empty() {
        return joined(&site_filters(call));
    }
    let rc = &call.read_counts;
    let total_ev = rc.enclosing
        + rc.spanning_pairs
        + rc.flanking_partial
        + rc.anchored_irr
        + rc.paired_irr
        + rc.censored_long;
    let mut filters: Vec<&'static str> = Vec::new();
    if call.biallelic_ridge {
        filters.push("SumRidge");
    }
    let band_ok = pass_gq.band_confident(call);
    if call.gq < pass_gq.for_tech(call.read_tech) && !band_ok {
        filters.push("LowGQ");
    }
    if call.low_support {
        filters.push("LowSupport");
    }
    if (call.lower_bound_bp).is_some_and(|bp| call.alleles.iter().any(|a| a.allele_bp > bp)) {
        filters.push("LowerBound");
    }
    if call.mosaic_switch {
        filters.push("MosaicSwitch");
    }
    if call.str_flags.iter().any(|f| f == SATELLITE_FLAG) {
        filters.push("SatelliteFlank");
    }
    if call.str_flags.iter().any(|f| f == POOL_ONLY_FLAG) {
        filters.push("PoolOnly");
    }
    if call.str_flags.iter().any(|f| f == POOL_SHARED_FLAG) {
        filters.push("PoolShared");
    }
    filters.extend(site_filters(call));
    if total_ev < 4 && rc.paired_irr == 0 {
        filters.push("LowDepth");
    }
    if !band_ok
        && call
            .alleles
            .iter()
            .any(|a| a.ci_hi.saturating_sub(a.ci_lo) >= 6)
    {
        filters.push("WideCI");
    }
    joined(&filters)
}

/// Appends supra-fragment ridge and capture lower-bound tags onto a parent `TR` `INFO` field.
pub(crate) fn append_ridge_info(call: &LocusCall, info: &mut String) {
    if let Some((sum_cn, lo, hi)) = call.sum_repcn_ci {
        let _ = write!(info, ";SUMCN={sum_cn};SUMCI={lo}-{hi}");
    }
    if let Some(both_ge) = call.both_alleles_ge {
        let _ = write!(info, ";BOTH_GE={both_ge}");
    }
    if call.capture_lower_bound {
        info.push_str(";CAPTURE_LB");
    }
    if let Some((ratio, p)) = call.hemi_test {
        let _ = write!(info, ";HEMI_RATIO={ratio:.3};HEMI_P={p:.3e}");
    }
    if !call.mosaic_repcn.is_empty() {
        let join = |v: Vec<String>| v.join(",");
        let reps = join(call.mosaic_repcn.iter().map(u32::to_string).collect());
        let fracs = join(call.mosaic_frac.iter().map(|f| format!("{f:.4}")).collect());
        let _ = write!(info, ";MOSAIC_REPCN={reps};MOSAIC_FRAC={fracs}");
    }
}

fn format_mut_filters(filters: &[VntrMutFilter]) -> String {
    if filters.is_empty() {
        "PASS".to_owned()
    } else {
        filters
            .iter()
            .map(|f| f.as_vcf_str())
            .collect::<Vec<_>>()
            .join(";")
    }
}

fn build_detected_vmut_info(clean_id: &str, end_1based: u64, calls: &[VntrMutationCall]) -> String {
    let join_f =
        |f: fn(&VntrMutationCall) -> String| calls.iter().map(f).collect::<Vec<_>>().join(",");
    let vmut = join_f(|c| sanitize_tok(&c.canonical_name));
    let vmut_id = join_f(|c| {
        c.catalog_id
            .as_deref()
            .map_or_else(|| ".".to_owned(), sanitize_tok)
    });
    let tier = join_f(|c| c.tier.as_vcf_str().to_owned());
    let unit = join_f(|c| sanitize_tok(&c.unit_symbol));
    let pos = join_f(|c| c.pos_1based.to_string());
    let frame = join_f(|c| c.net_len.to_string());
    let hap = join_f(|c| {
        c.haplotype
            .map_or_else(|| ".".to_owned(), |h| h.to_string())
    });
    let idx5 = join_f(|c| {
        c.unit_idx5
            .map_or_else(|| ".".to_owned(), |i| i.to_string())
    });
    let idx3 = join_f(|c| {
        c.unit_idx3
            .map_or_else(|| ".".to_owned(), |i| i.to_string())
    });
    format!(
        "VMUT_TRID={clean_id};END={end_1based};VMUT_STATUS=detected;VMUT={vmut};VMUT_ID={vmut_id};\
         VMUT_TIER={tier};VMUT_UNIT={unit};VMUT_POS={pos};VMUT_FRAME={frame};\
         VMUT_HAP={hap};VMUT_IDX5={idx5};VMUT_IDX3={idx3}"
    )
}

/// Unphased `GT` with one slot per `ploidy` (at least 1): leading `0`s, then `alt` `1`s, or all
/// `.` when `alt` is `None`.
fn ploidy_gt(ploidy: usize, alt: Option<usize>) -> String {
    let n = ploidy.max(1);
    let slots: Vec<&str> = (0..n)
        .map(|i| match alt {
            None => ".",
            Some(k) if i + k >= n => "1",
            Some(_) => "0",
        })
        .collect();
    slots.join("/")
}

fn format_detected_gt(ploidy: usize, top: &VntrMutationCall) -> String {
    if ploidy == 2 && top.copy_state < 2 {
        match top.haplotype {
            Some(1) => return "1|0".to_owned(),
            Some(2) => return "0|1".to_owned(),
            _ => {}
        }
    }
    let alt = usize::from(top.copy_state).clamp(1, ploidy.max(1));
    ploidy_gt(ploidy, Some(alt))
}

fn format_sibling_vmut_fields(
    call: &LocusCall,
    clean_id: &str,
) -> (&'static str, String, String, String) {
    let rm = &call.repeat_mut;
    match (rm.status, rm.calls.first()) {
        (RepeatMutStatus::Detected, Some(top)) => {
            let gt = format_detected_gt(call.ploidy, top);
            let gq = top.phred_qual.min(99);
            let dp = if rm.spanning_reads > 0 {
                rm.spanning_reads
            } else {
                top.wt_count + top.mut_count
            };
            (
                "<VNTRMUT>",
                top.phred_qual.to_string(),
                build_detected_vmut_info(clean_id, call.end_1based, &rm.calls),
                format!("{gt}:{gq}:{dp}:{},{}", top.wt_count, top.mut_count),
            )
        }
        (RepeatMutStatus::NotDetected, _) => {
            let gt = ploidy_gt(call.ploidy, Some(0));
            let gq = f64_to_u32_clamped((rm.hap_depth * 3.0).round()).clamp(20, 99);
            let dp = if rm.spanning_reads > 0 {
                rm.spanning_reads
            } else {
                rm.wt_depth
            };
            (
                ".",
                ".".to_owned(),
                format!(
                    "VMUT_TRID={clean_id};END={};VMUT_STATUS=not_detected",
                    call.end_1based
                ),
                // ALT is `.`, so `AD` (Number=R) carries only the REF depth.
                format!("{gt}:{gq}:{dp}:{dp}"),
            )
        }
        _ => {
            let gt = ploidy_gt(call.ploidy, None);
            let dp = if rm.spanning_reads > 0 {
                rm.spanning_reads
            } else {
                rm.wt_depth
            };
            (
                ".",
                ".".to_owned(),
                format!(
                    "VMUT_TRID={clean_id};END={};VMUT_STATUS=inconclusive",
                    call.end_1based
                ),
                format!("{gt}:0:{dp}:{dp}"),
            )
        }
    }
}

/// Emits a sibling `<VNTRMUT>` row immediately following its parent `TR` row when evaluated.
pub(crate) fn write_sibling_vntrmut<W: Write>(
    writer: &mut W,
    call: &LocusCall,
    clean_id: &str,
) -> Result<(), CoreError> {
    let rm = &call.repeat_mut;
    if call.ploidy == 0 || rm.status == RepeatMutStatus::NotEvaluated {
        return Ok(());
    }
    let ref_b = call
        .ref_bases
        .first()
        .map_or('N', |&b| char::from(b.to_ascii_uppercase()));
    let flt = format_mut_filters(&rm.filters);
    let (alt, qual, info, sample) = format_sibling_vmut_fields(call, clean_id);
    writeln!(
        writer,
        "{}\t{}\t{clean_id}:VNTRMUT\t{ref_b}\t{alt}\t{qual}\t{flt}\t{info}\tGT:GQ:DP:AD\t{sample}",
        call.chrom, call.pos_1based
    )
    .map_err(|e| CoreError::Serialization(e.to_string()))
}

fn build_detected_vmut_format(calls: &[VntrMutationCall]) -> String {
    let join_f =
        |f: fn(&VntrMutationCall) -> String| calls.iter().map(f).collect::<Vec<_>>().join(",");
    let vmut = join_f(|c| sanitize_fmt_tok(&c.canonical_name));
    let vmut_id = join_f(|c| {
        c.catalog_id
            .as_deref()
            .map_or_else(|| ".".to_owned(), sanitize_fmt_tok)
    });
    let tier = join_f(|c| c.tier.as_vcf_str().to_owned());
    let unit = join_f(|c| sanitize_fmt_tok(&c.unit_symbol));
    let pos = join_f(|c| c.pos_1based.to_string());
    let frame = join_f(|c| c.net_len.to_string());
    let hap = join_f(|c| {
        c.haplotype
            .map_or_else(|| ".".to_owned(), |h| h.to_string())
    });
    let idx5 = join_f(|c| {
        c.unit_idx5
            .map_or_else(|| ".".to_owned(), |i| i.to_string())
    });
    let idx3 = join_f(|c| {
        c.unit_idx3
            .map_or_else(|| ".".to_owned(), |i| i.to_string())
    });
    format!("detected:{vmut}:{vmut_id}:{tier}:{unit}:{pos}:{frame}:{hap}:{idx5}:{idx3}")
}

fn format_sibling_vmut_v45_fields(call: &LocusCall, flt: &str) -> (&'static str, String, String) {
    let rm = &call.repeat_mut;
    match (rm.status, rm.calls.first()) {
        (RepeatMutStatus::Detected, Some(top)) => {
            let gt = format_detected_gt(call.ploidy, top);
            let gq = top.phred_qual.min(99);
            let dp = if rm.spanning_reads > 0 {
                rm.spanning_reads
            } else {
                top.wt_count + top.mut_count
            };
            let vmut_fmt = build_detected_vmut_format(&rm.calls);
            (
                "<VNTRMUT>",
                top.phred_qual.to_string(),
                format!(
                    "{gt}:{gq}:{flt}:{dp}:{},{}:{vmut_fmt}",
                    top.wt_count, top.mut_count
                ),
            )
        }
        (RepeatMutStatus::NotDetected, _) => {
            let gt = ploidy_gt(call.ploidy, Some(0));
            let gq = f64_to_u32_clamped((rm.hap_depth * 3.0).round()).clamp(20, 99);
            let dp = if rm.spanning_reads > 0 {
                rm.spanning_reads
            } else {
                rm.wt_depth
            };
            (
                ".",
                ".".to_owned(),
                format!("{gt}:{gq}:{flt}:{dp}:{dp}:not_detected:.:.:.:.:.:.:.:.:."),
            )
        }
        _ => {
            let gt = ploidy_gt(call.ploidy, None);
            let dp = if rm.spanning_reads > 0 {
                rm.spanning_reads
            } else {
                rm.wt_depth
            };
            (
                ".",
                ".".to_owned(),
                format!("{gt}:0:{flt}:{dp}:{dp}:inconclusive:.:.:.:.:.:.:.:.:."),
            )
        }
    }
}

/// Emits a `VCFv4.5` sibling `<VNTRMUT>` row with per-sample `FT` and `VMUT_*` in `FORMAT`
/// (`INFO` keeps only site-level `VMUT_TRID;END` for clean `bcftools merge -m id`).
pub(crate) fn write_sibling_vntrmut_v45<W: Write>(
    writer: &mut W,
    call: &LocusCall,
    clean_id: &str,
) -> Result<(), CoreError> {
    let rm = &call.repeat_mut;
    if call.ploidy == 0 || rm.status == RepeatMutStatus::NotEvaluated {
        return Ok(());
    }
    let ref_b = call
        .ref_bases
        .first()
        .map_or('N', |&b| char::from(b.to_ascii_uppercase()));
    let flt = format_mut_filters(&rm.filters);
    let (alt, qual, sample) = format_sibling_vmut_v45_fields(call, &flt);
    writeln!(
        writer,
        "{}\t{}\t{clean_id}:VNTRMUT\t{ref_b}\t{alt}\t{qual}\t{flt}\tVMUT_TRID={clean_id};END={}\t{VCF_V45_VMUT_FORMAT_KEYS}\t{sample}",
        call.chrom, call.pos_1based, call.end_1based
    )
    .map_err(|e| CoreError::Serialization(e.to_string()))
}

/// Formats `(vmut_status, vmut_summary)` columns for `TSV` output.
#[must_use]
pub(crate) fn format_tsv_vmut(rm: &RepeatMutReport) -> (&'static str, String) {
    let summary = if rm.calls.is_empty() {
        ".".to_owned()
    } else {
        rm.calls
            .iter()
            .map(|c| {
                format!(
                    "{}|{}|{}|{}",
                    sanitize_tok(&c.canonical_name),
                    c.tier.as_vcf_str(),
                    c.mut_count,
                    c.wt_count
                )
            })
            .collect::<Vec<_>>()
            .join(",")
    };
    (rm.status.as_vcf_str(), summary)
}

#[cfg(test)]
pub(crate) mod no_call_tests {
    use crate::genotype::LocusCall;

    /// `(FILTER, INFO, JSON no_call_reason)` of `call`'s `VCF` record and `JSON` locus.
    pub(crate) fn render(
        call: &LocusCall,
    ) -> Result<(String, String, serde_json::Value), Box<dyn std::error::Error>> {
        let calls = std::slice::from_ref(call);
        let mut vcf = Vec::new();
        crate::vcf::write_vcf(&mut vcf, "S", &[], calls)?;
        let vcf = String::from_utf8(vcf)?;
        let row = vcf
            .lines()
            .find(|l| !l.starts_with('#'))
            .ok_or("no record")?;
        let cols: Vec<&str> = row.split('\t').collect();
        let mut json = Vec::new();
        crate::vcf::write_json_report(&mut json, "S", calls)?;
        let v: serde_json::Value = serde_json::from_slice(&json)?;
        let reason = v["loci"][0]["no_call_reason"].clone();
        Ok((cols[6].to_owned(), cols[7].to_owned(), reason))
    }
}
