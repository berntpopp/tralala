//! GA4GH `VCFv4.5` Section 5.7 tandem-repeat (`<CNV:TR>`) serializer.

use std::fmt::Write as _;
use std::io::Write;

use crate::catalog::DEFAULT_BRANCH_ID;
use crate::error::CoreError;
use crate::genotype::pass_gq::PassGqParams;
use crate::genotype::{CalledAllele, LocusCall};
use crate::num::{u32_to_f64, u64_to_f64};
use crate::vcf::{
    append_clinical_info, build_info_field, format_sanitized_fs, io_to_core, missing_gt,
    record_filter, sanitize_vcf_token, sorted_call_indices,
};
use crate::vcf_alleles::{AlleleText, optional_formats};
use crate::vcf_mut::{VCF_MUT_META, write_sibling_vntrmut};

const VCF_V45_FORMAT_KEYS: &str = "GT:CN:AL:MC:REPCN:REPCI:GQ:AP:SOM_SD:METH:FS:ALLR:ALIQR:SD";

/// Maximum motif length (bp) emitted via `INFO/RUS`; longer motifs use `INFO/RUL` per `VCFv4.5`.
const STR_MAX_MOTIF_BP: usize = 20;

const VCF_V45_META: &[&str] = &[
    "##ALT=<ID=CNV:TR,Description=\"Tandem repeat determined based on DNA abundance\">",
    "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of the longest variant described in this record\">",
    "##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"Length of structural variant\">",
    "##INFO=<ID=CN,Number=A,Type=Float,Description=\"Copy number of allele\">",
    "##INFO=<ID=RN,Number=A,Type=Integer,Description=\"Total number of repeat sequences in this allele\">",
    "##INFO=<ID=RUS,Number=.,Type=String,Description=\"Repeat unit sequence of the corresponding repeat sequence\">",
    "##INFO=<ID=RUL,Number=.,Type=Integer,Description=\"Repeat unit length of the corresponding repeat sequence\">",
    "##INFO=<ID=RUC,Number=.,Type=Float,Description=\"Repeat unit count of corresponding repeat sequence\">",
    "##INFO=<ID=RB,Number=.,Type=Integer,Description=\"Total number of bases in the corresponding repeat sequence\">",
    "##INFO=<ID=CIRUC,Number=.,Type=Float,Description=\"Confidence interval around RUC\">",
    "##INFO=<ID=CIRB,Number=.,Type=Integer,Description=\"Confidence interval around RB\">",
    "##INFO=<ID=TRID,Number=1,Type=String,Description=\"Tandem repeat locus identifier\">",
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
    "##FORMAT=<ID=CN,Number=1,Type=Float,Description=\"Copy number genotype for imprecise events\">",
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

fn sanitize_iupac_base(raw: u8) -> char {
    let up = raw.to_ascii_uppercase();
    if b"ACGTURYSWKMBDHVN".contains(&up) {
        char::from(up)
    } else {
        'N'
    }
}

fn sanitize_iupac_motif(raw: &[u8]) -> String {
    if raw.is_empty() {
        return "N".to_owned();
    }
    raw.iter().copied().map(sanitize_iupac_base).collect()
}

fn single_ref_base(call: &LocusCall) -> char {
    call.ref_bases
        .first()
        .copied()
        .map_or('N', sanitize_iupac_base)
}

/// Reference repeat length in bp (`0` for a novel 0-bp insertion with `end == pos`).
fn ref_repeat_bp(call: &LocusCall) -> u64 {
    if call.has_pad_base {
        call.end_1based.saturating_sub(call.pos_1based)
    } else if call.ref_bases.is_empty() {
        0
    } else {
        call.end_1based
            .saturating_sub(call.pos_1based)
            .saturating_add(1)
    }
}

/// Formats a non-negative copy-number float with up to 4 decimals (keeping at least `.0`).
fn format_cn(val: f64) -> String {
    let clean = if val.abs() < 5e-5 { 0.0 } else { val };
    let raw = format!("{clean:.4}");
    let trimmed = raw.trim_end_matches('0');
    if trimmed.ends_with('.') {
        format!("{trimmed}0")
    } else {
        trimmed.to_owned()
    }
}

fn is_ref_allele(call: &LocusCall, a: &CalledAllele, ref_bp: u64) -> bool {
    if u64::from(a.allele_bp) != ref_bp || a.branch_id != DEFAULT_BRANCH_ID {
        return false;
    }
    let Some(seq) = &a.alt_seq else {
        return true;
    };
    let ref_body = if call.has_pad_base {
        call.ref_bases.get(1..).unwrap_or(&[])
    } else {
        call.ref_bases.as_slice()
    };
    if ref_body.len() as u64 == ref_bp {
        seq.eq_ignore_ascii_case(ref_body)
    } else {
        true
    }
}

fn same_v45_alt(a: &CalledAllele, b: &CalledAllele) -> bool {
    let two_classes = a.class_resolved && b.class_resolved && a.branch_id != b.branch_id;
    a.repcn == b.repcn
        && a.allele_bp == b.allele_bp
        && a.motif_counts == b.motif_counts
        && !two_classes
}

fn collect_alts_and_gt<'a>(call: &'a LocusCall, ref_bp: u64) -> (Vec<&'a CalledAllele>, String) {
    let unresolved = call.ploidy.saturating_sub(call.alleles.len());
    let mut gt = vec![".".to_owned(); unresolved];
    let mut alts: Vec<&'a CalledAllele> = Vec::new();
    for a in &call.alleles {
        if is_ref_allele(call, a, ref_bp) {
            gt.push("0".to_owned());
        } else if let Some(pos) = alts.iter().position(|e| same_v45_alt(e, a)) {
            gt.push((pos + 1).to_string());
        } else {
            alts.push(a);
            gt.push(alts.len().to_string());
        }
    }
    (alts, gt.join("/"))
}

struct RepeatSeqEntry {
    unit_seq: String,
    unit_len: u32,
    ruc: u32,
    rb: u32,
    ciruc: Option<(i64, Option<i64>)>,
    cirb: Option<(i64, Option<i64>)>,
}

fn allele_ci_offsets(
    a: &CalledAllele,
    unit_len: u32,
    rb: u32,
) -> ((i64, Option<i64>), (i64, Option<i64>)) {
    let (lo, hi) = a.reported_ci();
    let lo_diff = i64::from(lo) - i64::from(a.repcn);
    let hi_diff = hi.map(|h| i64::from(h) - i64::from(a.repcn));
    let ulen = i64::from(unit_len.max(1));
    let rb_lo = (lo_diff * ulen).max(-i64::from(rb));
    let rb_hi = hi_diff.map(|d| d * ulen);
    ((lo_diff, hi_diff), (rb_lo, rb_hi))
}

fn primary_motif<'a>(call: &'a LocusCall, a: &'a CalledAllele) -> &'a [u8] {
    if let Some(novel) = a.branch_id.strip_prefix("novel:")
        && !novel.is_empty()
        && novel.bytes().all(|b| b.is_ascii_alphabetic())
    {
        return novel.as_bytes();
    }
    call.motifs_ref.first().map_or(&b"N"[..], Vec::as_slice)
}

fn make_entry(
    raw_motif: &[u8],
    ruc: u32,
    rb: u32,
    ci_allele: Option<&CalledAllele>,
) -> RepeatSeqEntry {
    let unit_seq = sanitize_iupac_motif(raw_motif);
    let unit_len = u32::try_from(unit_seq.len()).unwrap_or(u32::MAX).max(1);
    let (ciruc, cirb) = ci_allele.map_or((None, None), |a| {
        let (cu, cb) = allele_ci_offsets(a, unit_len, rb);
        (Some(cu), Some(cb))
    });
    RepeatSeqEntry {
        unit_seq,
        unit_len,
        ruc,
        rb,
        ciruc,
        cirb,
    }
}

fn allele_repeat_entries(call: &LocusCall, a: &CalledAllele) -> Vec<RepeatSeqEntry> {
    let motifs = &call.motifs_ref;
    if motifs.len() > 1 && a.motif_counts.len() == motifs.len() {
        let non_zero: Vec<(usize, u32)> = a
            .motif_counts
            .iter()
            .copied()
            .enumerate()
            .filter(|&(_, c)| c > 0)
            .collect();
        if non_zero.is_empty() {
            let ci = (a.repcn == 0).then_some(a);
            return vec![make_entry(&motifs[0], 0, a.allele_bp, ci)];
        }
        let single = non_zero.len() == 1;
        let first_counted = !single && a.repcn == a.motif_counts[0] && a.motif_counts[0] > 0;
        return non_zero
            .into_iter()
            .map(|(idx, count)| {
                let unit_len = u32::try_from(motifs[idx].len()).unwrap_or(u32::MAX).max(1);
                let rb = if single {
                    a.allele_bp
                } else {
                    count.saturating_mul(unit_len)
                };
                let has_ci = (single && a.repcn == count) || (first_counted && idx == 0);
                make_entry(&motifs[idx], count, rb, has_ci.then_some(a))
            })
            .collect();
    }
    vec![make_entry(
        primary_motif(call, a),
        a.repcn,
        a.allele_bp,
        Some(a),
    )]
}

fn format_ci_pair(pair: Option<(i64, Option<i64>)>) -> String {
    match pair {
        None => ".,.".to_owned(),
        Some((lo, None)) => format!("{lo},."),
        Some((lo, Some(hi))) => format!("{lo},{hi}"),
    }
}

fn build_v45_tr_info(
    call: &LocusCall,
    alts: &[&CalledAllele],
    svlen_ref: u64,
    classes: &str,
) -> String {
    let mut info = String::new();
    let ref_f = u64_to_f64(svlen_ref);
    let svlens = vec![svlen_ref.to_string(); alts.len()].join(",");
    let cns: Vec<String> = alts
        .iter()
        .map(|a| format_cn(u32_to_f64(a.allele_bp) / ref_f))
        .collect();
    let mut rns: Vec<String> = Vec::with_capacity(alts.len());
    let mut entries: Vec<RepeatSeqEntry> = Vec::new();
    for a in alts {
        let e = allele_repeat_entries(call, a);
        rns.push(e.len().to_string());
        entries.extend(e);
    }
    let is_vntr = call.motifs_ref.iter().any(|m| m.len() > STR_MAX_MOTIF_BP)
        || entries
            .iter()
            .any(|e| e.unit_len as usize > STR_MAX_MOTIF_BP);
    let _ = write!(
        info,
        "END={};SVLEN={svlens};CN={};RN={}",
        call.end_1based,
        cns.join(","),
        rns.join(",")
    );
    if is_vntr {
        let ruls: Vec<String> = entries.iter().map(|e| e.unit_len.to_string()).collect();
        let _ = write!(info, ";RUL={}", ruls.join(","));
    } else {
        let russ: Vec<&str> = entries.iter().map(|e| e.unit_seq.as_str()).collect();
        let _ = write!(info, ";RUS={}", russ.join(","));
    }
    let rucs: Vec<String> = entries.iter().map(|e| e.ruc.to_string()).collect();
    let rbs: Vec<String> = entries.iter().map(|e| e.rb.to_string()).collect();
    let cirucs: Vec<String> = entries.iter().map(|e| format_ci_pair(e.ciruc)).collect();
    let cirbs: Vec<String> = entries.iter().map(|e| format_ci_pair(e.cirb)).collect();
    let _ = write!(
        info,
        ";RUC={};RB={};CIRUC={};CIRB={}",
        rucs.join(","),
        rbs.join(","),
        cirucs.join(","),
        cirbs.join(",")
    );
    append_clinical_info(call, Some(classes), false, &mut info);
    info
}

fn sample_cn(call: &LocusCall, svlen_ref: u64) -> String {
    if call.ploidy == 0 || call.alleles.is_empty() || call.alleles.len() < call.ploidy {
        return ".".to_owned();
    }
    let total_bp: u64 = call.alleles.iter().map(|a| u64::from(a.allele_bp)).sum();
    format_cn(u64_to_f64(total_bp) / u64_to_f64(svlen_ref))
}

fn build_v45_sample(call: &LocusCall, gt: &str, cn: &str, text: &AlleleText) -> String {
    let gq = call.gq.min(99);
    let fs = format_sanitized_fs(call.frameshift.as_ref());
    let (quality, reads) = optional_formats(call);
    format!(
        "{gt}:{cn}:{}:{}:{}:{}:{gq}:{quality}:{fs}:{reads}",
        text.al_bp, text.mc, text.copies, text.ci
    )
}

/// Writes the GA4GH `VCFv4.5` header for streaming or batch emission (`O(1)` memory, no pre-scan).
pub fn write_vcf_v45_header<W: Write>(
    writer: &mut W,
    (sample_name, meta): (&str, &[String]),
    contigs: &[(String, u64)],
) -> Result<(), CoreError> {
    writeln!(writer, "##fileformat=VCFv4.5").map_err(|e| io_to_core(&e))?;
    writeln!(writer, "##source=tralala-v{}", crate::VERSION).map_err(|e| io_to_core(&e))?;
    for line in meta {
        writeln!(writer, "{line}").map_err(|e| io_to_core(&e))?;
    }
    for (name, len) in contigs {
        writeln!(writer, "##contig=<ID={name},length={len}>").map_err(|e| io_to_core(&e))?;
    }
    for line in VCF_V45_META.iter().chain(VCF_MUT_META.iter()) {
        writeln!(writer, "{line}").map_err(|e| io_to_core(&e))?;
    }
    writeln!(
        writer,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}"
    )
    .map_err(|e| io_to_core(&e))
}

/// Writes one GA4GH `VCFv4.5` tandem-repeat record (and any evaluated sibling `<VNTRMUT>` row).
pub fn write_vcf_v45_record<W: Write>(
    writer: &mut W,
    call: &LocusCall,
    pass_gq: PassGqParams,
) -> Result<(), CoreError> {
    let ordered = call.in_output_order();
    let call: &LocusCall = &ordered;
    let id_col = sanitize_vcf_token(&call.locus_id);
    let ref_col = single_ref_base(call);
    let flt_col = record_filter(call, pass_gq);
    if call.ploidy == 0 || call.alleles.is_empty() {
        let info = build_info_field(call, None);
        let gt = missing_gt(call);
        writeln!(
            writer,
            "{}\t{}\t{id_col}\t{ref_col}\t.\t.\t{flt_col}\t{info}\t{VCF_V45_FORMAT_KEYS}\t{gt}:.:.:.:.:.:.:.:.:.:.:.:.:.",
            call.chrom, call.pos_1based
        )
        .map_err(|e| io_to_core(&e))?;
        return write_sibling_vntrmut(writer, call, &id_col);
    }
    let ref_bp = ref_repeat_bp(call);
    let svlen_ref = ref_bp.max(1);
    let (alts, gt) = collect_alts_and_gt(call, ref_bp);
    let text = AlleleText::of(call);
    let alt_col = if alts.is_empty() {
        ".".to_owned()
    } else {
        vec!["<CNV:TR>"; alts.len()].join(",")
    };
    let info = if alts.is_empty() {
        build_info_field(call, Some(&text.class))
    } else {
        build_v45_tr_info(call, &alts, svlen_ref, &text.class)
    };
    let cn = sample_cn(call, svlen_ref);
    let sample = build_v45_sample(call, &gt, &cn, &text);
    writeln!(
        writer,
        "{}\t{}\t{id_col}\t{ref_col}\t{alt_col}\t.\t{flt_col}\t{info}\t{VCF_V45_FORMAT_KEYS}\t{sample}",
        call.chrom, call.pos_1based
    )
    .map_err(|e| io_to_core(&e))?;
    write_sibling_vntrmut(writer, call, &id_col)
}

/// Writes sorted, deterministic GA4GH `VCFv4.5` tandem-repeat records into `writer`.
pub fn write_vcf_v45_filtered<W: Write>(
    writer: &mut W,
    head: (&str, &[String]),
    contigs: &[(String, u64)],
    calls: &[LocusCall],
    pass_gq: PassGqParams,
) -> Result<(), CoreError> {
    let meta = crate::genotype::pool_shared::header_meta(head.1, calls);
    write_vcf_v45_header(writer, (head.0, &meta), contigs)?;
    for idx in sorted_call_indices(calls, contigs) {
        write_vcf_v45_record(writer, &calls[idx], pass_gq)?;
    }
    Ok(())
}

#[cfg(test)]
#[path = "vcf_45_tests.rs"]
mod tests;
