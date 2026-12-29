//! GA4GH `VCFv4.5` Section 5.7 tandem-repeat (`<CNV:TR>`) serializer.

use std::fmt::Write as _;
use std::io::Write;

use crate::catalog::DEFAULT_BRANCH_ID;
use crate::error::CoreError;
use crate::genotype::pass_gq::PassGqParams;
use crate::genotype::{CalledAllele, LocusCall};
use crate::num::{u32_to_f64, u64_to_f64};
use crate::vcf::{
    format_sanitized_fs, io_to_core, missing_gt, record_filter, sanitize_vcf_token,
    sorted_call_indices,
};
use crate::vcf_alleles::{AlleleText, joined_bands, optional_formats};
use crate::vcf_mut::{VCF_MUT_V45_META, write_sibling_vntrmut_v45};

const VCF_V45_FORMAT_KEYS: &str = "GT:CN:AL:MC:REPCN:REPCI:GQ:FT:AP:SOM_SD:METH:FS:ALLR:ALIQR:SD:CLASS:STR_BAND:STR_ZYG:STR_FLAGS:BIALLELIC_RIDGE:SUMCN:SUMCI:BOTH_GE:CAPTURE_LB:MOSAIC_REPCN:MOSAIC_FRAC:HEMI_RATIO:HEMI_P:FS_VAR";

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
    "##INFO=<ID=RUB,Number=.,Type=Integer,Description=\"Number of bases in each individual repeat unit\">",
    "##INFO=<ID=CIRUC,Number=.,Type=Float,Description=\"Confidence interval around RUC\">",
    "##INFO=<ID=CIRB,Number=.,Type=Integer,Description=\"Confidence interval around RB\">",
    "##INFO=<ID=TRID,Number=1,Type=String,Description=\"Tandem repeat locus identifier\">",
    "##INFO=<ID=MOTIFS,Number=.,Type=String,Description=\"Reference-oriented repeat motifs\">",
    "##INFO=<ID=STRUC,Number=1,Type=String,Description=\"Repeat structure summary\">",
    "##INFO=<ID=SUMMED_MOTIFS,Number=0,Type=Flag,Description=\"Multi-motif catalog line without a pack; REPCN sums all motifs\">",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "##FORMAT=<ID=CN,Number=1,Type=Float,Description=\"Copy number genotype for imprecise events\">",
    "##FORMAT=<ID=AL,Number=.,Type=Integer,Description=\"Allele repeat lengths in bp\">",
    "##FORMAT=<ID=MC,Number=.,Type=String,Description=\"Per-motif unit counts per allele\">",
    "##FORMAT=<ID=REPCN,Number=1,Type=String,Description=\"Clinical repeat copy counts\">",
    "##FORMAT=<ID=REPCI,Number=1,Type=String,Description=\"95% HPD repeat copy intervals that set STR_BAND and STR_ZYG (FILTER=PoolShared: widened after the band was set); an upper end '.' is open and its lower end is taken from the reads (FILTER=LowerBound marks alleles longer than the reads)\">",
    "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">",
    "##FORMAT=<ID=FT,Number=1,Type=String,Description=\"Sample genotype filter indicating if this genotype was called\">",
    "##FORMAT=<ID=AP,Number=.,Type=Float,Description=\"Allele sequence purity\">",
    "##FORMAT=<ID=SOM_SD,Number=.,Type=Float,Description=\"Somatic mosaicism SD in units\">",
    "##FORMAT=<ID=METH,Number=.,Type=Float,Description=\"Mean haplotype CpG methylation\">",
    "##FORMAT=<ID=FS,Number=1,Type=String,Description=\"Frameshift variant|mut|wt counts\">",
    "##FORMAT=<ID=ALLR,Number=.,Type=String,Description=\"Per-allele min-max unit count over supporting long reads\">",
    "##FORMAT=<ID=ALIQR,Number=.,Type=String,Description=\"Per-allele interquartile unit-count range over supporting long reads\">",
    "##FORMAT=<ID=SD,Number=.,Type=Integer,Description=\"Per-allele supporting long-read count\">",
    "##FORMAT=<ID=CLASS,Number=.,Type=String,Description=\"Structural branch ID per allele (':' escaped to '_')\">",
    "##FORMAT=<ID=STR_BAND,Number=.,Type=String,Description=\"Clinical band per allele in CLASS order (pack loci only)\">",
    "##FORMAT=<ID=STR_ZYG,Number=1,Type=String,Description=\"Clinical status: affected, at_risk (rule met only with reduced-penetrance alleles), carrier, unaffected or inconclusive (pack loci only)\">",
    "##FORMAT=<ID=STR_FLAGS,Number=.,Type=String,Description=\"Clinical flags (CLASS_UNRESOLVED, SINGLE_READ_ALLELE, LOWER_BOUND_SIZE, MOSAIC_<BAND>, LongGq*, SizeUncertain, THIN_EVIDENCE, CAPTURE_POOL_EMPTY, UNENCLOSABLE)\">",
    "##FORMAT=<ID=BIALLELIC_RIDGE,Number=1,Type=Integer,Description=\"Supra-fragment sum ridge indicator (1 when present, . otherwise)\">",
    "##FORMAT=<ID=SUMCN,Number=1,Type=Integer,Description=\"Sum of diploid repeat copy numbers on ridge\">",
    "##FORMAT=<ID=SUMCI,Number=1,Type=String,Description=\"95% HPD interval of diploid repeat copy sum\">",
    "##FORMAT=<ID=BOTH_GE,Number=1,Type=Integer,Description=\"95% credible lower bound on both alleles\">",
    "##FORMAT=<ID=CAPTURE_LB,Number=1,Type=Integer,Description=\"Supra-fragment capture lower-bound indicator (1 when present, . otherwise)\">",
    "##FORMAT=<ID=MOSAIC_REPCN,Number=.,Type=Integer,Description=\"Counted repeat units (REPCN convention) of each minority (mosaic) component; on clinical loci GT is never rewritten, so it may also be a GT allele\">",
    "##FORMAT=<ID=MOSAIC_FRAC,Number=.,Type=Float,Description=\"Estimated share of the sample's molecules at the locus per MOSAIC_REPCN component\">",
    "##FORMAT=<ID=HEMI_RATIO,Number=1,Type=Float,Description=\"Observed/expected depth ratio for hemizygous long-read homozygote check\">",
    "##FORMAT=<ID=HEMI_P,Number=1,Type=Float,Description=\"Two-sided p-value for hemizygous long-read homozygote depth check\">",
    "##FORMAT=<ID=FS_VAR,Number=1,Type=String,Description=\"Detected VNTR frameshift variant\">",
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

/// Escapes `:` in `FORMAT` string tokens (e.g. `novel:AAGGG` -> `novel_AAGGG`) to prevent
/// `htslib`/`bcftools` subfield-count crashes.
fn sanitize_format_token(raw: &str) -> String {
    sanitize_vcf_token(raw).replace(':', "_")
}

/// Computes `INFO/RUB` (per-unit lengths in bp, `len == sum(RUC)`) strictly on variable-unit
/// spanners (`alt_seq.is_some()` on every ALT allele and at least two distinct unit lengths).
fn compute_rub(alts: &[&CalledAllele], entries: &[RepeatSeqEntry]) -> Option<Vec<u32>> {
    if !alts.iter().all(|a| a.alt_seq.is_some()) {
        return None;
    }
    let mut rub = Vec::new();
    for e in entries {
        if e.ruc == 0 {
            continue;
        }
        if e.rb == e.ruc.saturating_mul(e.unit_len) {
            rub.extend(std::iter::repeat_n(e.unit_len, e.ruc as usize));
        } else {
            let base = e.rb.div_euclid(e.ruc);
            if base == 0 {
                return None;
            }
            let rem = e.rb.rem_euclid(e.ruc);
            rub.extend(std::iter::repeat_n(base, (e.ruc - rem) as usize));
            rub.extend(std::iter::repeat_n(base + 1, rem as usize));
        }
    }
    let first = *rub.first()?;
    rub.iter().any(|&len| len != first).then_some(rub)
}

/// Appends site-level `VCFv4.5` `INFO` tags (`TRID`, optional `END`, `MOTIFS`, `STRUC`,
/// `SUMMED_MOTIFS`); all per-sample fields live in `FORMAT`.
fn append_v45_site_info(call: &LocusCall, include_end: bool, info: &mut String) {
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
    if !info.is_empty() {
        info.push(';');
    }
    info.push_str("TRID=");
    info.push_str(&sanitize_vcf_token(&call.locus_id));
    if include_end {
        let _ = write!(info, ";END={}", call.end_1based);
    }
    let _ = write!(info, ";MOTIFS={motifs};STRUC={struc}");
    let first_motif_repcn = call
        .alleles
        .iter()
        .any(|a| a.motif_counts.len() > 1 && a.motif_counts[1..].iter().any(|&c| c > 0))
        && call
            .alleles
            .iter()
            .filter(|a| a.motif_counts.len() > 1)
            .all(|a| a.repcn == a.motif_counts[0]);
    if call.pack_gene.is_none() && call.motifs_ref.len() > 1 && !first_motif_repcn {
        info.push_str(";SUMMED_MOTIFS");
    }
}

fn build_v45_tr_info(call: &LocusCall, alts: &[&CalledAllele], svlen_ref: u64) -> String {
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
    let _ = write!(info, ";RUC={};RB={}", rucs.join(","), rbs.join(","));
    if let Some(rub) = compute_rub(alts, &entries) {
        let unit_lens: Vec<String> = rub.iter().map(u32::to_string).collect();
        let _ = write!(info, ";RUB={}", unit_lens.join(","));
    }
    let _ = write!(info, ";CIRUC={};CIRB={}", cirucs.join(","), cirbs.join(","));
    append_v45_site_info(call, false, &mut info);
    info
}

fn sample_cn(call: &LocusCall, svlen_ref: u64) -> String {
    if call.ploidy == 0 || call.alleles.is_empty() || call.alleles.len() < call.ploidy {
        return ".".to_owned();
    }
    let total_bp: u64 = call.alleles.iter().map(|a| u64::from(a.allele_bp)).sum();
    format_cn(u64_to_f64(total_bp) / u64_to_f64(svlen_ref))
}

fn build_v45_clinical_format(call: &LocusCall, classes: Option<&str>) -> String {
    let class = classes.map_or_else(|| ".".to_owned(), |c| c.replace(':', "_"));
    let raw_bands = joined_bands(call);
    let band = if raw_bands.is_empty() {
        ".".to_owned()
    } else {
        raw_bands.replace(':', "_")
    };
    let zyg = call
        .str_zyg
        .as_deref()
        .map_or_else(|| ".".to_owned(), sanitize_format_token);
    let flags = if call.str_flags.is_empty() {
        ".".to_owned()
    } else {
        call.str_flags
            .iter()
            .map(|f| sanitize_format_token(f))
            .collect::<Vec<_>>()
            .join(",")
    };
    let ridge = if call.biallelic_ridge { "1" } else { "." };
    let (ridge_sum, ridge_ci) = call.sum_repcn_ci.map_or_else(
        || (".".to_owned(), ".".to_owned()),
        |(s, lo, hi)| (s.to_string(), format!("{lo}-{hi}")),
    );
    let both_ge = call
        .both_alleles_ge
        .map_or_else(|| ".".to_owned(), |v| v.to_string());
    let cap_lb = if call.capture_lower_bound { "1" } else { "." };
    let m_repcn = if call.mosaic_repcn.is_empty() {
        ".".to_owned()
    } else {
        call.mosaic_repcn
            .iter()
            .map(u32::to_string)
            .collect::<Vec<_>>()
            .join(",")
    };
    let m_frac = if call.mosaic_frac.is_empty() {
        ".".to_owned()
    } else {
        call.mosaic_frac
            .iter()
            .map(|f| format!("{f:.4}"))
            .collect::<Vec<_>>()
            .join(",")
    };
    let (hemi_r, hemi_p) = call.hemi_test.map_or_else(
        || (".".to_owned(), ".".to_owned()),
        |(r, p)| (format!("{r:.3}"), format!("{p:.3e}")),
    );
    let fs_var = call.frameshift.as_ref().map_or_else(
        || ".".to_owned(),
        |f| sanitize_format_token(&f.variant_name).replace('|', "_"),
    );
    format!(
        "{class}:{band}:{zyg}:{flags}:{ridge}:{ridge_sum}:{ridge_ci}:{both_ge}:{cap_lb}:{m_repcn}:{m_frac}:{hemi_r}:{hemi_p}:{fs_var}"
    )
}

fn build_v45_sample(call: &LocusCall, gt: &str, cn: &str, flt: &str, text: &AlleleText) -> String {
    let gq = call.gq.min(99);
    let fs = format_sanitized_fs(call.frameshift.as_ref());
    let (quality, reads) = optional_formats(call);
    let clinical = build_v45_clinical_format(call, Some(&text.class));
    format!(
        "{gt}:{cn}:{}:{}:{}:{}:{gq}:{flt}:{quality}:{fs}:{reads}:{clinical}",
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
    for line in VCF_V45_META.iter().chain(VCF_MUT_V45_META.iter()) {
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
        let mut info = String::new();
        append_v45_site_info(call, true, &mut info);
        let gt = missing_gt(call);
        let clinical = build_v45_clinical_format(call, None);
        writeln!(
            writer,
            "{}\t{}\t{id_col}\t{ref_col}\t.\t.\t{flt_col}\t{info}\t{VCF_V45_FORMAT_KEYS}\t{gt}:.:.:.:.:.:.:{flt_col}:.:.:.:.:.:.:.:{clinical}",
            call.chrom, call.pos_1based
        )
        .map_err(|e| io_to_core(&e))?;
        return write_sibling_vntrmut_v45(writer, call, &id_col);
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
        let mut site = String::new();
        append_v45_site_info(call, true, &mut site);
        site
    } else {
        build_v45_tr_info(call, &alts, svlen_ref)
    };
    let cn = sample_cn(call, svlen_ref);
    let sample = build_v45_sample(call, &gt, &cn, &flt_col, &text);
    writeln!(
        writer,
        "{}\t{}\t{id_col}\t{ref_col}\t{alt_col}\t.\t{flt_col}\t{info}\t{VCF_V45_FORMAT_KEYS}\t{sample}",
        call.chrom, call.pos_1based
    )
    .map_err(|e| io_to_core(&e))?;
    write_sibling_vntrmut_v45(writer, call, &id_col)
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

#[cfg(test)]
#[path = "vcf_45_cohort_tests.rs"]
mod cohort_tests;
