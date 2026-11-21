//! Single-pass `BAM` auxiliary tag decoder (`CG:B,I`, `HP`, `rq`, `NM`, `dx`, `MN`, `SA`, `MM`/`ML` 5mC).

use tralala_core::num::u64_to_f64;
use tralala_core::seq::complement_base;

use super::{BamRecord, CigarKind, CigarOp};
use crate::error::IoError;

#[derive(Default)]
struct RawModTags<'a> {
    mm_text: Option<&'a str>,
    ml_probs: Option<&'a [u8]>,
    mn_len: Option<i64>,
}

pub(super) fn decode_aux_block(aux: &[u8], rec: &mut BamRecord) -> Result<(), IoError> {
    rec.hp = None;
    rec.rq = None;
    rec.dx = None;
    rec.has_sa = false;
    rec.nm = None;
    rec.mean_cpg_methylation = None;
    rec.mm_raw.clear();
    rec.ml_raw.clear();

    let mut mod_tags = RawModTags::default();
    let mut cursor = 0_usize;
    while cursor < aux.len() {
        if cursor + 3 > aux.len() {
            return Err(IoError::InvalidBam(
                "truncated 3-byte auxiliary tag header".to_owned(),
            ));
        }
        let tag = [aux[cursor], aux[cursor + 1]];
        let val_type = aux[cursor + 2];
        cursor = inspect_aux_entry(aux, cursor + 3, tag, val_type, (rec, &mut mod_tags))?;
    }

    check_cigar_query_len(rec)?;
    // SAMtags allows omitting ML; reads listing sites without it still fail the ML bounds walk.
    let ml = mod_tags.ml_probs.unwrap_or(&[]);
    if let Some(mm) = mod_tags.mm_text
        && mn_and_cigar_allow_mm(mod_tags.mn_len, rec.seq.len(), &rec.cigar)
        && let Some((mean, _)) =
            compute_cpg_methylation_in_range(&rec.seq, rec.is_reverse(), mm, ml, (0, rec.seq.len()))
    {
        rec.mean_cpg_methylation = Some(mean);
        rec.mm_raw.extend_from_slice(mm.as_bytes());
        rec.ml_raw.extend_from_slice(ml);
    }
    Ok(())
}

/// Like htslib: after `CG` promotion, query-consuming `CIGAR` length must equal `l_seq`.
fn check_cigar_query_len(rec: &BamRecord) -> Result<(), IoError> {
    if rec.seq.is_empty() || rec.cigar.is_empty() {
        return Ok(());
    }
    let query_len: u64 = rec
        .cigar
        .iter()
        .filter(|op| op.consumes_query())
        .map(|op| u64::from(op.len()))
        .sum();
    if usize::try_from(query_len).ok() != Some(rec.seq.len()) {
        return Err(IoError::InvalidBam(format!(
            "CIGAR query length {query_len} != l_seq {} for read '{}'",
            rec.seq.len(),
            String::from_utf8_lossy(&rec.qname)
        )));
    }
    Ok(())
}

fn mn_and_cigar_allow_mm(mn_len: Option<i64>, seq_len: usize, cigar: &[CigarOp]) -> bool {
    match mn_len {
        Some(mn) => usize::try_from(mn).ok() == Some(seq_len),
        None => !cigar.iter().any(|op| op.kind() == CigarKind::HardClip),
    }
}

fn record_int_tag(tag: [u8; 2], int_val: i64, rec: &mut BamRecord, mod_tags: &mut RawModTags<'_>) {
    if tag == *b"HP" {
        rec.hp = u8::try_from(int_val).ok();
    } else if tag == *b"dx" {
        rec.dx = i32::try_from(int_val).ok();
    } else if tag == *b"NM" {
        rec.nm = u32::try_from(int_val).ok();
    } else if tag == *b"MN" {
        mod_tags.mn_len = Some(int_val);
    }
}

fn inspect_aux_entry<'a>(
    aux: &'a [u8],
    pos: usize,
    tag: [u8; 2],
    val_type: u8,
    state: (&mut BamRecord, &mut RawModTags<'a>),
) -> Result<usize, IoError> {
    let (rec, mod_tags) = state;
    match val_type {
        b'c' | b'C' | b's' | b'S' | b'i' | b'I' => {
            let (int_val, next) = read_aux_int(aux, pos, val_type)?;
            record_int_tag(tag, int_val, rec, mod_tags);
            Ok(next)
        }
        b'f' => {
            let bytes = slice_exact(aux, pos, 4)?;
            let val = f32::from_le_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]);
            if tag == *b"rq" && val.is_finite() {
                rec.rq = Some(val);
            }
            Ok(pos + 4)
        }
        b'A' => Ok(slice_exact(aux, pos, 1).map(|_| pos + 1)?),
        b'd' => Ok(slice_exact(aux, pos, 8).map(|_| pos + 8)?),
        b'Z' | b'H' => {
            let (str_bytes, next) = read_nul_terminated(aux, pos)?;
            if val_type == b'Z' {
                if tag == *b"SA" {
                    rec.has_sa = true;
                } else if (tag == *b"MM" || tag == *b"Mm")
                    && let Ok(s) = std::str::from_utf8(str_bytes)
                {
                    mod_tags.mm_text = Some(s);
                }
            }
            Ok(next)
        }
        b'B' => {
            let placeholder = is_cg_placeholder(&rec.cigar, rec.seq.len());
            inspect_aux_array(
                aux,
                pos,
                tag,
                mod_tags,
                placeholder.then_some(&mut rec.cigar),
            )
        }
        other => Err(IoError::InvalidBam(format!(
            "unsupported BAM aux type {:?}",
            char::from(other)
        ))),
    }
}

fn inspect_aux_array<'a>(
    aux: &'a [u8],
    pos: usize,
    tag: [u8; 2],
    mod_tags: &mut RawModTags<'a>,
    cigar_out: Option<&mut Vec<CigarOp>>,
) -> Result<usize, IoError> {
    let hdr = slice_exact(aux, pos, 5)?;
    let elem_type = hdr[0];
    let count = u32::from_le_bytes([hdr[1], hdr[2], hdr[3], hdr[4]]) as usize;
    let elem_size = match elem_type {
        b'c' | b'C' => 1_usize,
        b's' | b'S' => 2_usize,
        b'i' | b'I' | b'f' => 4_usize,
        other => {
            return Err(IoError::InvalidBam(format!(
                "invalid BAM B-array subtype {:?}",
                char::from(other)
            )));
        }
    };
    let byte_len = count
        .checked_mul(elem_size)
        .ok_or_else(|| IoError::InvalidBam("BAM B-array byte length overflow".to_owned()))?;
    let data = slice_exact(aux, pos + 5, byte_len)?;

    if tag == *b"CG"
        && (elem_type == b'I' || elem_type == b'i')
        && let Some(cigar_out) = cigar_out
    {
        cigar_out.clear();
        cigar_out.reserve(count);
        for &word in data.as_chunks::<4>().0 {
            cigar_out.push(CigarOp::from_raw(u32::from_le_bytes(word))?);
        }
    } else if (tag == *b"ML" || tag == *b"Ml") && elem_type == b'C' {
        mod_tags.ml_probs = Some(data);
    }
    Ok(pos + 5 + byte_len)
}

/// htslib only honours `CG` when the record `CIGAR` is the `<l_seq>S<ref_span>N` placeholder.
fn is_cg_placeholder(cigar: &[CigarOp], l_seq: usize) -> bool {
    matches!(cigar, [clip, skip]
        if clip.kind() == CigarKind::SoftClip
            && usize::try_from(clip.len()).is_ok_and(|n| n == l_seq)
            && skip.kind() == CigarKind::RefSkip)
}

fn slice_exact(buf: &[u8], start: usize, len: usize) -> Result<&[u8], IoError> {
    let end = start
        .checked_add(len)
        .ok_or_else(|| IoError::InvalidBam("BAM aux offset overflow".to_owned()))?;
    buf.get(start..end)
        .ok_or_else(|| IoError::InvalidBam("truncated BAM auxiliary tag value".to_owned()))
}

fn read_nul_terminated(buf: &[u8], start: usize) -> Result<(&[u8], usize), IoError> {
    let tail = buf
        .get(start..)
        .ok_or_else(|| IoError::InvalidBam("BAM aux string offset out of bounds".to_owned()))?;
    let nul_rel = tail
        .iter()
        .position(|&b| b == 0)
        .ok_or_else(|| IoError::InvalidBam("unterminated BAM aux Z/H string".to_owned()))?;
    Ok((&tail[..nul_rel], start + nul_rel + 1))
}

fn read_aux_int(buf: &[u8], pos: usize, val_type: u8) -> Result<(i64, usize), IoError> {
    match val_type {
        b'c' => {
            let s = slice_exact(buf, pos, 1)?;
            Ok((i64::from(s[0].cast_signed()), pos + 1))
        }
        b'C' => {
            let s = slice_exact(buf, pos, 1)?;
            Ok((i64::from(s[0]), pos + 1))
        }
        b's' => {
            let s = slice_exact(buf, pos, 2)?;
            Ok((i64::from(i16::from_le_bytes([s[0], s[1]])), pos + 2))
        }
        b'S' => {
            let s = slice_exact(buf, pos, 2)?;
            Ok((i64::from(u16::from_le_bytes([s[0], s[1]])), pos + 2))
        }
        b'i' => {
            let s = slice_exact(buf, pos, 4)?;
            Ok((
                i64::from(i32::from_le_bytes([s[0], s[1], s[2], s[3]])),
                pos + 4,
            ))
        }
        b'I' => {
            let s = slice_exact(buf, pos, 4)?;
            Ok((
                i64::from(u32::from_le_bytes([s[0], s[1], s[2], s[3]])),
                pos + 4,
            ))
        }
        _ => Err(IoError::InvalidBam(
            "unexpected integer tag type".to_owned(),
        )),
    }
}

#[derive(Debug, Clone, Copy)]
struct MmSeriesHeader {
    target_base: u8,
    mod_count: usize,
    five_mc_slot: Option<usize>,
    implicit_unmodified: bool,
}

fn parse_mm_header(hdr: &str) -> Option<MmSeriesHeader> {
    let bytes = hdr.as_bytes();
    if bytes.len() < 3 {
        return None;
    }
    let target_base = bytes[0].to_ascii_uppercase();
    let strand = bytes[1];
    if strand != b'+' && strand != b'-' {
        return None;
    }
    let mut rest = &bytes[2..];
    let mut mode: Option<u8> = None;
    if let Some(&last) = rest.last()
        && (last == b'?' || last == b'.')
    {
        mode = Some(last);
        rest = &rest[..(rest.len() - 1)];
    }
    if rest.is_empty() {
        return None;
    }

    let is_c_5mc =
        (target_base == b'C' && strand == b'+') || (target_base == b'G' && strand == b'-');
    let (mod_count, five_mc_slot) = if rest[0].is_ascii_digit() {
        let is_chebi_5mc = is_c_5mc && rest == b"27551";
        (1_usize, is_chebi_5mc.then_some(0))
    } else {
        let slot = if is_c_5mc {
            rest.iter().position(|&c| c == b'm')
        } else {
            None
        };
        (rest.len(), slot)
    };

    Some(MmSeriesHeader {
        target_base,
        mod_count,
        five_mc_slot,
        implicit_unmodified: mode != Some(b'?'),
    })
}

struct ReadView<'a> {
    seq: &'a [u8],
    is_reverse: bool,
    q_start: usize,
    q_end: usize,
}

impl ReadView<'_> {
    #[inline]
    const fn len(&self) -> usize {
        self.seq.len()
    }

    #[inline]
    fn base_5to3(&self, r_idx: usize) -> u8 {
        if self.is_reverse {
            complement_base(self.seq[self.seq.len() - 1 - r_idx])
        } else {
            self.seq[r_idx]
        }
    }

    #[inline]
    const fn in_window(&self, r_idx: usize) -> bool {
        let q_idx = if self.is_reverse {
            self.seq.len() - 1 - r_idx
        } else {
            r_idx
        };
        q_idx >= self.q_start && q_idx < self.q_end
    }

    #[inline]
    fn is_cpg_in_window(&self, r_idx: usize, target_base: u8) -> bool {
        if !self.in_window(r_idx) {
            return false;
        }
        if target_base == b'G' {
            r_idx > 0 && self.base_5to3(r_idx - 1) == b'C' && self.base_5to3(r_idx) == b'G'
        } else {
            r_idx + 1 < self.len()
                && self.base_5to3(r_idx) == b'C'
                && self.base_5to3(r_idx + 1) == b'G'
        }
    }
}

#[derive(Default)]
struct CpgStatsAccum {
    prob_sum: f64,
    cpg_count: u64,
    meth_gt_half: u64,
}

impl CpgStatsAccum {
    #[inline]
    fn push_raw_byte(&mut self, ml_byte: u8) {
        self.prob_sum += f64::from(ml_byte) / 255.0;
        self.cpg_count += 1;
        if ml_byte >= 128 {
            self.meth_gt_half += 1;
        }
    }

    fn finish(&self) -> Option<(f32, f32)> {
        if self.cpg_count == 0 {
            return None;
        }
        let denom = u64_to_f64(self.cpg_count);
        #[expect(
            clippy::cast_possible_truncation,
            reason = "probability mean in [0.0, 1.0] fits in f32"
        )]
        let mean = ((self.prob_sum / denom) as f32).clamp(0.0, 1.0);
        #[expect(
            clippy::cast_possible_truncation,
            reason = "fraction in [0.0, 1.0] fits in f32"
        )]
        let frac = ((u64_to_f64(self.meth_gt_half) / denom) as f32).clamp(0.0, 1.0);
        Some((mean, frac))
    }
}

fn step_to_called_base(
    view: &ReadView<'_>,
    hdr: MmSeriesHeader,
    mut rem_skip: usize,
    r_idx: &mut usize,
    acc: &mut CpgStatsAccum,
) -> Option<usize> {
    while *r_idx < view.len() {
        let cur = *r_idx;
        *r_idx += 1;
        let b = view.base_5to3(cur);
        if hdr.target_base != b'N' && b != hdr.target_base {
            continue;
        }
        if rem_skip == 0 {
            return Some(cur);
        }
        if hdr.five_mc_slot.is_some()
            && hdr.implicit_unmodified
            && view.is_cpg_in_window(cur, hdr.target_base)
        {
            acc.push_raw_byte(0);
        }
        rem_skip -= 1;
    }
    None
}

fn walk_mm_series(
    view: &ReadView<'_>,
    series: &str,
    ml_probs: &[u8],
    ml_cursor: &mut usize,
    acc: &mut CpgStatsAccum,
) -> Option<()> {
    let mut parts = series.split(',');
    let hdr = parse_mm_header(parts.next()?)?;
    let mut r_idx = 0_usize;
    for delta_str in parts {
        let delta = delta_str.parse::<usize>().ok()?;
        let next_ml = ml_cursor.checked_add(hdr.mod_count)?;
        let mod_slice = ml_probs.get(*ml_cursor..next_ml)?;
        *ml_cursor = next_ml;
        let called_r = step_to_called_base(view, hdr, delta, &mut r_idx, acc)?;
        if let Some(m_slot) = hdr.five_mc_slot
            && view.is_cpg_in_window(called_r, hdr.target_base)
        {
            acc.push_raw_byte(mod_slice[m_slot]);
        }
    }
    if hdr.five_mc_slot.is_some() && hdr.implicit_unmodified {
        while r_idx < view.len() {
            let cur = r_idx;
            r_idx += 1;
            let b = view.base_5to3(cur);
            if (hdr.target_base == b'N' || b == hdr.target_base)
                && view.is_cpg_in_window(cur, hdr.target_base)
            {
                acc.push_raw_byte(0);
            }
        }
    }
    Some(())
}

pub(super) fn compute_cpg_methylation_in_range(
    seq: &[u8],
    is_reverse: bool,
    mm_text: &str,
    ml_probs: &[u8],
    q_range: (usize, usize),
) -> Option<(f32, f32)> {
    let view = ReadView {
        seq,
        is_reverse,
        q_start: q_range.0,
        q_end: q_range.1,
    };
    let mut ml_cursor = 0_usize;
    let mut acc = CpgStatsAccum::default();
    for series in mm_text.split(';') {
        let trimmed = series.trim();
        if trimmed.is_empty() {
            continue;
        }
        walk_mm_series(&view, trimmed, ml_probs, &mut ml_cursor, &mut acc)?;
    }
    if ml_cursor != ml_probs.len() {
        return None;
    }
    acc.finish()
}

#[cfg(test)]
pub(super) fn compute_mean_cpg_methylation(
    seq: &[u8],
    is_reverse: bool,
    mm_text: &str,
    ml_probs: &[u8],
) -> Option<f32> {
    compute_cpg_methylation_in_range(seq, is_reverse, mm_text, ml_probs, (0, seq.len()))
        .map(|(m, _)| m)
}

fn contains_any_icase(haystack: &str, needles_lower: &[&[u8]]) -> bool {
    let bytes = haystack.as_bytes();
    needles_lower.iter().any(|needle| {
        bytes
            .windows(needle.len())
            .any(|w| w.eq_ignore_ascii_case(needle))
    })
}

fn extract_sam_tag<'a>(tab_fields: &'a str, prefix: &str) -> Option<&'a str> {
    tab_fields.split('\t').find_map(|f| f.strip_prefix(prefix))
}

pub(super) fn parse_rg_sample_name(sam_text: &str) -> Option<String> {
    sam_text
        .lines()
        .filter_map(|l| l.trim_end_matches('\r').strip_prefix("@RG\t"))
        .find_map(|rest| extract_sam_tag(rest, "SM:").filter(|s| !s.is_empty()))
        .map(str::to_owned)
}

pub(super) fn parse_platform_hint(sam_text: &str) -> Option<&'static str> {
    let mut saw_pacbio_rg = false;
    let mut rg_has_hifi = false;
    for line in sam_text.lines().map(|l| l.trim_end_matches('\r')) {
        let Some(rest) = line.strip_prefix("@RG\t") else {
            continue;
        };
        if contains_any_icase(rest, &[b"ccs", b"hifi"]) {
            rg_has_hifi = true;
        }
        if let Some(pl) = extract_sam_tag(rest, "PL:") {
            if contains_any_icase(pl, &[b"ont", b"nanopore"]) {
                return Some("ont");
            }
            if contains_any_icase(pl, &[b"pacbio"]) {
                saw_pacbio_rg = true;
            } else if contains_any_icase(
                pl,
                &[b"illumina", b"complete", b"mgi", b"ultima", b"element"],
            ) {
                return Some("sr");
            }
        }
    }
    let pg_hint = scan_pg_platform_hint(sam_text);
    if saw_pacbio_rg {
        return if rg_has_hifi || pg_hint == Some("hifi") {
            Some("hifi")
        } else {
            Some("pacbio")
        };
    }
    pg_hint
}

fn scan_pg_platform_hint(sam_text: &str) -> Option<&'static str> {
    for line in sam_text.lines().map(|l| l.trim_end_matches('\r')) {
        let Some(rest) = line.strip_prefix("@PG\t") else {
            continue;
        };
        for field in rest.split('\t') {
            if let Some((tag, val)) = field.split_once(':')
                && matches!(tag.as_bytes(), [b'P', b'N'] | b"CL" | b"ID")
            {
                if contains_any_icase(val, &[b"dorado", b"guppy", b"bonito"]) {
                    return Some("ont");
                }
                if contains_any_icase(val, &[b"ccs", b"pbmm2"]) {
                    return Some("hifi");
                }
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nm_tag_sets_the_edit_distance_and_resets_per_record() {
        let mut rec = BamRecord::default();
        decode_aux_block(b"NMC\x03", &mut rec).unwrap();
        assert_eq!(rec.nm, Some(3));
        decode_aux_block(b"", &mut rec).unwrap();
        assert_eq!(rec.nm, None);
    }

    #[test]
    fn mm_without_ml_is_accepted_for_zero_listed_sites_only() {
        // SAMtags lets ML be omitted when MM lists no sites: '.' mode means every CpG is 0%.
        let mut rec = BamRecord {
            seq: b"ACGTCGCG".to_vec(),
            ..BamRecord::default()
        };
        decode_aux_block(b"MMZC+m.\0", &mut rec).unwrap();
        assert_eq!(rec.mean_cpg_methylation, Some(0.0));
        assert_eq!(rec.cpg_methylation_in_query_range(0, 8), Some((0.0, 0.0)));
        // Listed sites still need ML probabilities.
        decode_aux_block(b"MMZC+m.,0\0", &mut rec).unwrap();
        assert_eq!(rec.mean_cpg_methylation, None);
    }

    #[test]
    fn omitted_mode_defaults_to_dot_and_post_delta_cpgs_count_as_zero() {
        // Fix #2a: omitted mode ('C+m,1,0') defaults to '.' -> 2/3 on "ACGTCGCG"
        let (m1, f1) =
            compute_cpg_methylation_in_range(b"ACGTCGCG", false, "C+m,1,0", &[255, 255], (0, 8))
                .unwrap();
        assert!((m1 - (2.0 / 3.0)).abs() < 1e-5, "got {m1}");
        assert!((f1 - (2.0 / 3.0)).abs() < 1e-5, "got {f1}");

        // Fix #2b: trailing unlisted CpGs after last delta count as 0.0 -> 1/3 on "ACGTCGCG"
        let (m2, f2) =
            compute_cpg_methylation_in_range(b"ACGTCGCG", false, "C+m.,0", &[255], (0, 8)).unwrap();
        assert!((m2 - (1.0 / 3.0)).abs() < 1e-5, "got {m2}");
        assert!((f2 - (1.0 / 3.0)).abs() < 1e-5, "got {f2}");

        // Fix #3: delta walking past seq.len() returns None
        assert!(
            compute_cpg_methylation_in_range(b"ACGT", false, "C+m.,1", &[255], (0, 4)).is_none()
        );
    }

    #[test]
    fn platform_hints_detect_ont_hifi_pacbio_and_short_read_headers() {
        assert_eq!(
            parse_platform_hint("@RG\tID:1\tPL:ONT\tSM:S1\n"),
            Some("ont")
        );
        assert_eq!(
            parse_platform_hint("@PG\tID:d\tPN:dorado\tCL:dorado basecaller\n"),
            Some("ont")
        );
        assert_eq!(
            parse_platform_hint("@RG\tID:1\tPL:PACBIO\tDS:READTYPE=CCS\n"),
            Some("hifi")
        );
        assert_eq!(
            parse_platform_hint("@RG\tID:1\tPL:PACBIO\n@PG\tID:p\tPN:pbmm2\n"),
            Some("hifi")
        );
        assert_eq!(
            parse_platform_hint("@RG\tID:1\tPL:PACBIO\n@PG\tID:m\tPN:minimap2\n"),
            Some("pacbio")
        );
        assert_eq!(parse_platform_hint("@RG\tID:1\tPL:ILLUMINA\n"), Some("sr"));
        assert_eq!(parse_platform_hint("@RG\tID:1\tPL:ELEMENT\n"), Some("sr"));
        assert_eq!(parse_platform_hint("@HD\tVN:1.6\n"), None);
    }

    #[test]
    fn parses_implicit_dot_multimod_multiseries_and_reverse_strand_5mc() {
        // 1) Explicit '.' mode: "ACGTCGCG" has 3 CpGs at indices 1, 4, 6.
        // Skipping delta=1 CpG (0.0) then calling 255 and 255 -> (0 + 1 + 1) / 3 = 2/3!
        let dot_mean =
            compute_mean_cpg_methylation(b"ACGTCGCG", false, "C+m.,1,0;", &[255, 255]).unwrap();
        assert!((dot_mean - (2.0 / 3.0)).abs() < 1e-5);

        // 2) Preceding 6mA series + interleaved 5mC/5hmC `C+mh?`:
        // A+a? consumes 2 ML bytes [10, 20]; C+mh? consumes 2*2=4 bytes [255, 12, 0, 99] -> m=[255, 0] -> 0.5!
        let multi = compute_mean_cpg_methylation(
            b"AACGCGT",
            false,
            "A+a?,0,0;C+mh?,0,0;",
            &[10, 20, 255, 12, 0, 99],
        )
        .unwrap();
        assert!((multi - 0.5).abs() < 1e-5);
        // Any series walking past seq.len() (2 A deltas on 1-A sequence) returns None:
        assert!(
            compute_mean_cpg_methylation(
                b"ACGCGT",
                false,
                "A+a?,0,0;C+mh?,0,0;",
                &[10, 20, 255, 12, 0, 99],
            )
            .is_none()
        );

        // 3) Reverse-complemented BAM SEQ (`is_reverse = true`):
        // Original sequenced read = "TCGCGA" (two CpGs at C#0 and C#1); BAM SEQ = revcomp("TCGCGA") = "TCGCGA"
        // Let's use asymmetric original read "AACGCGTT" -> BAM SEQ = "AACGCGTT" vs "TTACGCGT" (BAM SEQ = "ACGCGTAA"):
        // Original 5'->3' = revcomp("ACGCGTAA") = "TTACGCGT" (C#0 at idx 3 is CG, C#1 at idx 5 is CG).
        let rev =
            compute_mean_cpg_methylation(b"ACGCGTAA", true, "C+m?,0,0;", &[255, 255]).unwrap();
        assert!((rev - 1.0).abs() < 1e-6);
    }
}
