//! Single-pass `BAM` auxiliary tag decoder (`CG:B,I`, `HP`, `rq`, `NM`, `dx`, `MN`, `SA`, `MM`/`ML` 5mC).

use tralala_core::num::u64_to_f64;
use tralala_core::seq::complement_base;

use super::{BamRecord, CigarKind, CigarOp};
use crate::error::IoError;

/// Every 2-byte `BAM` auxiliary tag name [`decode_aux_block`] consumes (single source of truth
/// shared with `cram_lite` full-mode tag filtering).
#[cfg(feature = "cram")]
pub(crate) const USED_AUX_TAGS: &[[u8; 2]] = &[
    *b"HP", *b"rq", *b"dx", *b"SA", *b"NM", *b"MN", *b"MM", *b"Mm", *b"ML", *b"Ml", *b"CG",
];

#[derive(Default)]
struct RawModTags<'a> {
    mm_text: Option<&'a str>,
    ml_probs: Option<&'a [u8]>,
    mn_len: Option<i64>,
}

pub(super) fn decode_aux_block(aux: &[u8], rec: &mut BamRecord, lite: bool) -> Result<(), IoError> {
    rec.hp = None;
    rec.rq = None;
    rec.dx = None;
    rec.has_sa = false;
    rec.nm = None;
    rec.mean_cpg_methylation = None;
    rec.cpg_sites.clear();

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
        cursor = inspect_aux_entry(aux, cursor + 3, tag, val_type, (rec, &mut mod_tags, lite))?;
    }

    check_cigar_query_len(rec)?;
    if lite {
        return Ok(());
    }
    // SAMtags allows omitting ML; reads listing sites without it still fail the ML bounds walk.
    let ml = mod_tags.ml_probs.unwrap_or(&[]);
    if let Some(mm) = mod_tags.mm_text
        && mn_and_cigar_allow_mm(mod_tags.mn_len, rec.seq.len(), &rec.cigar)
    {
        // One walk per record: later windowed queries filter its sites instead of walking again.
        let mut sites = std::mem::take(&mut rec.cpg_sites);
        let (read, whole) = ((rec.seq.as_slice(), rec.is_reverse()), (0, rec.seq.len()));
        let mean = walk_cpg_sites(read, (mm, ml), whole, &mut sites)
            .and_then(|()| cpg_stats(&sites, whole));
        if mean.is_none() {
            sites.clear();
        }
        rec.mean_cpg_methylation = mean.map(|(m, _)| m);
        rec.cpg_sites = sites;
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

fn record_int_tag(
    tag: [u8; 2],
    int_val: i64,
    rec: &mut BamRecord,
    mod_tags: &mut RawModTags<'_>,
    lite: bool,
) {
    if tag == *b"dx" {
        rec.dx = i32::try_from(int_val).ok();
    } else if tag == *b"NM" {
        rec.nm = u32::try_from(int_val).ok();
    } else if !lite && tag == *b"HP" {
        rec.hp = u8::try_from(int_val).ok();
    } else if !lite && tag == *b"MN" {
        mod_tags.mn_len = Some(int_val);
    }
}

fn inspect_aux_entry<'a>(
    aux: &'a [u8],
    pos: usize,
    tag: [u8; 2],
    val_type: u8,
    state: (&mut BamRecord, &mut RawModTags<'a>, bool),
) -> Result<usize, IoError> {
    let (rec, mod_tags, lite) = state;
    match val_type {
        b'c' | b'C' | b's' | b'S' | b'i' | b'I' => {
            let (int_val, next) = read_aux_int(aux, pos, val_type)?;
            record_int_tag(tag, int_val, rec, mod_tags, lite);
            Ok(next)
        }
        b'f' => {
            let bytes = slice_exact(aux, pos, 4)?;
            if !lite && tag == *b"rq" {
                let val = f32::from_le_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]);
                if val.is_finite() {
                    rec.rq = Some(val);
                }
            }
            Ok(pos + 4)
        }
        b'A' => Ok(slice_exact(aux, pos, 1).map(|_| pos + 1)?),
        b'd' => Ok(slice_exact(aux, pos, 8).map(|_| pos + 8)?),
        b'Z' | b'H' => {
            let (str_bytes, next) = read_nul_terminated(aux, pos)?;
            if !lite && val_type == b'Z' {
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

    /// The first 5'->3' index at or after `from` holding `target` (`N`: any base): one slice
    /// scan per MM delta instead of a strand branch and bounds check per base.
    fn next_target(&self, from: usize, target: u8) -> Option<usize> {
        let n = self.seq.len();
        if from >= n || target == b'N' {
            return (from < n).then_some(from);
        }
        if self.is_reverse {
            let q = (self.seq[..n - from].iter()).rposition(|&b| complement_base(b) == target);
            q.map(|q| n - 1 - q)
        } else {
            let i = self.seq[from..].iter().position(|&b| b == target);
            i.map(|i| from + i)
        }
    }

    /// The query index of 5'->3' index `r_idx`, as a [`CpgSite`] holds it.
    #[inline]
    fn q_idx(&self, r_idx: usize) -> u32 {
        let q = if self.is_reverse {
            self.seq.len() - 1 - r_idx
        } else {
            r_idx
        };
        u32::try_from(q).unwrap_or(u32::MAX)
    }

    #[inline]
    fn in_window(&self, r_idx: usize) -> bool {
        (self.q_start..self.q_end).contains(&(self.q_idx(r_idx) as usize))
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
    acc: &mut Vec<CpgSite>,
) -> Option<usize> {
    while let Some(cur) = view.next_target(*r_idx, hdr.target_base) {
        *r_idx = cur + 1;
        if rem_skip == 0 {
            return Some(cur);
        }
        if hdr.five_mc_slot.is_some()
            && hdr.implicit_unmodified
            && view.is_cpg_in_window(cur, hdr.target_base)
        {
            acc.push((view.q_idx(cur), 0));
        }
        rem_skip -= 1;
    }
    *r_idx = view.len();
    None
}

fn walk_mm_series(
    view: &ReadView<'_>,
    series: &str,
    ml_probs: &[u8],
    ml_cursor: &mut usize,
    acc: &mut Vec<CpgSite>,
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
            acc.push((view.q_idx(called_r), mod_slice[m_slot]));
        }
    }
    if hdr.five_mc_slot.is_some() && hdr.implicit_unmodified {
        while let Some(cur) = view.next_target(r_idx, hdr.target_base) {
            r_idx = cur + 1;
            if view.is_cpg_in_window(cur, hdr.target_base) {
                acc.push((view.q_idx(cur), 0));
            }
        }
    }
    Some(())
}

/// One `CpG` 5mC call in `MM` walk order: its query index and `ML` byte (`0`: implicit).
pub(super) type CpgSite = (u32, u8);

/// Fills `out` with the `CpG` 5mC calls of `mm_text` / `ml_probs` inside `q_range`, in walk
/// order; `None` (and `out` unspecified) when the tags do not fit the read.
pub(super) fn walk_cpg_sites(
    (seq, is_reverse): (&[u8], bool),
    (mm_text, ml_probs): (&str, &[u8]),
    q_range: (usize, usize),
    out: &mut Vec<CpgSite>,
) -> Option<()> {
    out.clear();
    let view = ReadView {
        seq,
        is_reverse,
        q_start: q_range.0,
        q_end: q_range.1,
    };
    let mut ml_cursor = 0_usize;
    for series in mm_text.split(';') {
        let trimmed = series.trim();
        if trimmed.is_empty() {
            continue;
        }
        walk_mm_series(&view, trimmed, ml_probs, &mut ml_cursor, out)?;
    }
    (ml_cursor == ml_probs.len()).then_some(())
}

/// `(mean 5mC probability, fraction > 0.5)` of the `sites` in `[q_start, q_end)`, summed in
/// walk order: equal to walking the tags again with that window.
pub(super) fn cpg_stats(sites: &[CpgSite], (q_start, q_end): (usize, usize)) -> Option<(f32, f32)> {
    let mut acc = CpgStatsAccum::default();
    for &(q, ml) in sites {
        if (q_start..q_end).contains(&(q as usize)) {
            acc.push_raw_byte(ml);
        }
    }
    acc.finish()
}

#[cfg(test)]
pub(super) fn compute_cpg_methylation_in_range(
    seq: &[u8],
    is_reverse: bool,
    mm_text: &str,
    ml_probs: &[u8],
    q_range: (usize, usize),
) -> Option<(f32, f32)> {
    let mut sites = Vec::new();
    walk_cpg_sites((seq, is_reverse), (mm_text, ml_probs), q_range, &mut sites)?;
    cpg_stats(&sites, (0, usize::MAX))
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
#[path = "aux_tests.rs"]
mod tests;
