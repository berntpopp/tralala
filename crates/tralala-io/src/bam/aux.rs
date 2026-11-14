//! Single-pass `BAM` auxiliary tag decoder (`CG:B,I`, `HP`, `rq`, `NM`, `SA`, `MM`/`ML` 5mC).

use tralala_core::num::u64_to_f64;
use tralala_core::seq::revcomp_bytes;

use super::CigarOp;
use crate::error::IoError;

#[derive(Debug, Default)]
pub(super) struct DecodedAux {
    pub(super) hp: Option<u8>,
    pub(super) rq: Option<f32>,
    pub(super) nm: Option<u32>,
    pub(super) has_sa: bool,
    pub(super) sa_tag: Option<String>,
    pub(super) mean_cpg_methylation: Option<f32>,
}

struct RawModTags<'a> {
    mm_text: Option<&'a str>,
    ml_probs: Option<&'a [u8]>,
}

pub(super) fn decode_aux_block(
    aux: &[u8],
    seq: &[u8],
    is_reverse: bool,
    cigar_out: &mut Vec<CigarOp>,
) -> Result<DecodedAux, IoError> {
    let mut out = DecodedAux::default();
    let mut mod_tags = RawModTags {
        mm_text: None,
        ml_probs: None,
    };
    let mut cursor = 0_usize;

    while cursor < aux.len() {
        if cursor + 3 > aux.len() {
            return Err(IoError::InvalidBam(
                "truncated 3-byte auxiliary tag header".to_owned(),
            ));
        }
        let tag = [aux[cursor], aux[cursor + 1]];
        let val_type = aux[cursor + 2];
        cursor += 3;
        cursor = inspect_aux_entry(
            aux,
            cursor,
            tag,
            val_type,
            (&mut out, &mut mod_tags, cigar_out),
        )?;
    }

    if let (Some(mm), Some(ml)) = (mod_tags.mm_text, mod_tags.ml_probs) {
        out.mean_cpg_methylation = compute_mean_cpg_methylation(seq, is_reverse, mm, ml);
    }
    Ok(out)
}

fn inspect_aux_entry<'a>(
    aux: &'a [u8],
    pos: usize,
    tag: [u8; 2],
    val_type: u8,
    state: (&mut DecodedAux, &mut RawModTags<'a>, &mut Vec<CigarOp>),
) -> Result<usize, IoError> {
    let (out, mod_tags, cigar_out) = state;
    match val_type {
        b'c' | b'C' | b's' | b'S' | b'i' | b'I' => {
            let (int_val, next) = read_aux_int(aux, pos, val_type)?;
            if tag == *b"HP"
                && let Ok(hp) = u8::try_from(int_val)
            {
                out.hp = Some(hp);
            } else if tag == *b"NM"
                && let Ok(nm) = u32::try_from(int_val)
            {
                out.nm = Some(nm);
            }
            Ok(next)
        }
        b'f' => {
            let bytes = slice_exact(aux, pos, 4)?;
            let val = f32::from_le_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]);
            if tag == *b"rq" && val.is_finite() {
                out.rq = Some(val);
            }
            Ok(pos + 4)
        }
        b'A' => Ok(slice_exact(aux, pos, 1).map(|_| pos + 1)?),
        b'd' => Ok(slice_exact(aux, pos, 8).map(|_| pos + 8)?),
        b'Z' | b'H' => {
            let (str_bytes, next) = read_nul_terminated(aux, pos)?;
            if val_type == b'Z' {
                if tag == *b"SA" {
                    out.has_sa = true;
                    out.sa_tag = Some(String::from_utf8_lossy(str_bytes).into_owned());
                } else if (tag == *b"MM" || tag == *b"Mm")
                    && let Ok(s) = std::str::from_utf8(str_bytes)
                {
                    mod_tags.mm_text = Some(s);
                }
            }
            Ok(next)
        }
        b'B' => inspect_aux_array(aux, pos, tag, mod_tags, cigar_out),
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
    cigar_out: &mut Vec<CigarOp>,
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

    if tag == *b"CG" && (elem_type == b'I' || elem_type == b'i') {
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
        implicit_unmodified: mode == Some(b'.'),
    })
}

#[derive(Default)]
struct MethAccum {
    cpg_sum: f64,
    cpg_count: u64,
    any_5mc_sum: f64,
    any_5mc_count: u64,
}

pub(super) fn compute_mean_cpg_methylation(
    seq: &[u8],
    is_reverse: bool,
    mm_text: &str,
    ml_probs: &[u8],
) -> Option<f32> {
    let rc_owned = is_reverse.then(|| revcomp_bytes(seq));
    let read_5to3: &[u8] = rc_owned.as_deref().unwrap_or(seq);
    let mut ml_cursor = 0_usize;
    let mut acc = MethAccum::default();

    for series in mm_text.split(';') {
        let trimmed = series.trim();
        if trimmed.is_empty() {
            continue;
        }
        let mut parts = trimmed.split(',');
        let hdr = parse_mm_header(parts.next()?)?;
        let mut deltas = Vec::new();
        for delta_str in parts {
            deltas.push(delta_str.parse::<usize>().ok()?);
        }
        let needed_ml = deltas.len().checked_mul(hdr.mod_count)?;
        if ml_cursor + needed_ml > ml_probs.len() {
            return None;
        }
        if let Some(m_slot) = hdr.five_mc_slot {
            accumulate_5mc_series(
                read_5to3,
                hdr,
                &deltas,
                &ml_probs[ml_cursor..(ml_cursor + needed_ml)],
                (&mut acc, m_slot),
            );
        }
        ml_cursor += needed_ml;
    }

    finalize_meth_mean(&acc)
}

fn accumulate_5mc_series(
    read_5to3: &[u8],
    hdr: MmSeriesHeader,
    deltas: &[usize],
    series_ml: &[u8],
    target: (&mut MethAccum, usize),
) {
    let (acc, m_slot) = target;
    let mut seq_idx = 0_usize;

    for (i, &delta) in deltas.iter().enumerate() {
        let prob = f64::from(series_ml[i * hdr.mod_count + m_slot]) / 255.0;
        acc.any_5mc_sum += prob;
        acc.any_5mc_count += 1;

        if read_5to3.is_empty() {
            continue;
        }
        let mut rem_skip = delta;
        while seq_idx < read_5to3.len() {
            let b = read_5to3[seq_idx];
            let matches_base = hdr.target_base == b'N' || b == hdr.target_base;
            if matches_base {
                if rem_skip == 0 {
                    if is_cpg_dinuc(read_5to3, seq_idx, hdr.target_base) {
                        acc.cpg_sum += prob;
                        acc.cpg_count += 1;
                    }
                    seq_idx += 1;
                    break;
                }
                if hdr.implicit_unmodified && is_cpg_dinuc(read_5to3, seq_idx, hdr.target_base) {
                    acc.cpg_count += 1;
                }
                rem_skip -= 1;
            }
            seq_idx += 1;
        }
    }
}

#[inline]
fn is_cpg_dinuc(seq: &[u8], idx: usize, target_base: u8) -> bool {
    if target_base == b'G' {
        idx > 0 && seq[idx - 1] == b'C' && seq[idx] == b'G'
    } else {
        idx + 1 < seq.len() && seq[idx] == b'C' && seq[idx + 1] == b'G'
    }
}

fn finalize_meth_mean(acc: &MethAccum) -> Option<f32> {
    let mean = if acc.cpg_count > 0 {
        acc.cpg_sum / u64_to_f64(acc.cpg_count)
    } else if acc.any_5mc_count > 0 {
        acc.any_5mc_sum / u64_to_f64(acc.any_5mc_count)
    } else {
        return None;
    };
    #[expect(
        clippy::cast_possible_truncation,
        reason = "probability mean in [0.0, 1.0] fits in f32"
    )]
    Some((mean as f32).clamp(0.0, 1.0))
}

#[cfg(test)]
mod tests {
    use super::*;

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
            b"ACGCGT",
            false,
            "A+a?,0,0;C+mh?,0,0;",
            &[10, 20, 255, 12, 0, 99],
        )
        .unwrap();
        assert!((multi - 0.5).abs() < 1e-5);

        // 3) Reverse-complemented BAM SEQ (`is_reverse = true`):
        // Original sequenced read = "TCGCGA" (two CpGs at C#0 and C#1); BAM SEQ = revcomp("TCGCGA") = "TCGCGA"
        // Let's use asymmetric original read "AACGCGTT" -> BAM SEQ = "AACGCGTT" vs "TTACGCGT" (BAM SEQ = "ACGCGTAA"):
        // Original 5'->3' = revcomp("ACGCGTAA") = "TTACGCGT" (C#0 at idx 3 is CG, C#1 at idx 5 is CG).
        let rev =
            compute_mean_cpg_methylation(b"ACGCGTAA", true, "C+m?,0,0;", &[255, 255]).unwrap();
        assert!((rev - 1.0).abs() < 1e-6);
    }
}
