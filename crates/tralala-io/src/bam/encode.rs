//! Binary `BAM` record writer of the tests' fixtures (`test-support` feature).

use std::io::Write;

use super::{BamRecord, CigarKind, CigarOp, FIXED_RECORD_HEADER_BYTES};
use crate::bai::{BAI_DEPTH, BAI_MIN_SHIFT, reg2bin};
use crate::error::IoError;

fn prepare_encoded_cigar(rec: &BamRecord, l_seq: u32) -> Result<(Vec<CigarOp>, Vec<u8>), IoError> {
    if u16::try_from(rec.cigar.len()).is_ok() {
        return Ok((rec.cigar.clone(), Vec::new()));
    }
    let ref_span = u32::try_from(rec.cigar_ref_len())
        .map_err(|_| IoError::InvalidBam("ref span exceeds u32".to_owned()))?;
    let n_cg = u32::try_from(rec.cigar.len())
        .map_err(|_| IoError::InvalidBam("CG array length exceeds u32".to_owned()))?;
    let mut cg_aux = Vec::with_capacity(8 + rec.cigar.len() * 4);
    cg_aux.extend_from_slice(b"CGBI");
    cg_aux.extend_from_slice(&n_cg.to_le_bytes());
    for op in &rec.cigar {
        cg_aux.extend_from_slice(&op.raw().to_le_bytes());
    }
    let placeholder = vec![
        CigarOp::new(CigarKind::SoftClip, l_seq)?,
        CigarOp::new(CigarKind::RefSkip, ref_span)?,
    ];
    Ok((placeholder, cg_aux))
}

/// Serializes one binary `BAM` record (including `block_size` prefix and automatic `CG:B,I`
/// long-read `CIGAR` overflow promotion when `rec.cigar.len() > 65535`) with optional raw `aux`.
pub fn encode_bam_record<W: Write>(
    out: &mut W,
    rec: &BamRecord,
    raw_aux: &[u8],
) -> Result<(), IoError> {
    if !rec.qual.is_empty() && rec.qual.len() != rec.seq.len() {
        return Err(IoError::InvalidBam("seq/qual length mismatch".to_owned()));
    }
    let l_read_name = u8::try_from(rec.qname.len() + 1)
        .map_err(|_| IoError::InvalidBam("qname exceeds 254 bytes".to_owned()))?;
    let l_seq = u32::try_from(rec.seq.len())
        .map_err(|_| IoError::InvalidBam("seq length exceeds u32".to_owned()))?;
    let (header_cigar, cg_aux) = prepare_encoded_cigar(rec, l_seq)?;
    let packed_seq = pack_bam_seq(&rec.seq);
    let block_len = FIXED_RECORD_HEADER_BYTES
        + usize::from(l_read_name)
        + header_cigar.len() * 4
        + packed_seq.len()
        + rec.seq.len()
        + cg_aux.len()
        + raw_aux.len();
    let block_size = u32::try_from(block_len)
        .map_err(|_| IoError::InvalidBam("BAM record exceeds 4 GiB".to_owned()))?;

    #[expect(
        clippy::cast_possible_truncation,
        reason = "header_cigar.len() <= u16::MAX due to CG:B,I promotion"
    )]
    let n_cigar_u16 = header_cigar.len() as u16;
    let bin = compute_bam_bin(rec);

    out.write_all(&block_size.to_le_bytes())?;
    out.write_all(&rec.ref_id.to_le_bytes())?;
    out.write_all(&rec.pos0.to_le_bytes())?;
    out.write_all(&[l_read_name, rec.mapq])?;
    out.write_all(&bin.to_le_bytes())?;
    out.write_all(&n_cigar_u16.to_le_bytes())?;
    out.write_all(&rec.flag.to_le_bytes())?;
    out.write_all(&l_seq.to_le_bytes())?;
    out.write_all(&rec.next_ref_id.to_le_bytes())?;
    out.write_all(&rec.next_pos0.to_le_bytes())?;
    out.write_all(&rec.tlen.to_le_bytes())?;
    out.write_all(&rec.qname)?;
    out.write_all(&[0])?;
    for op in &header_cigar {
        out.write_all(&op.raw().to_le_bytes())?;
    }
    out.write_all(&packed_seq)?;
    if rec.qual.is_empty() && !rec.seq.is_empty() {
        out.write_all(&vec![0xFF_u8; rec.seq.len()])?;
    } else {
        out.write_all(&rec.qual)?;
    }
    out.write_all(&cg_aux)?;
    out.write_all(raw_aux)?;
    Ok(())
}

fn compute_bam_bin(rec: &BamRecord) -> u16 {
    if rec.ref_id < 0 || rec.pos0 < 0 {
        return 4680;
    }
    let start0 = u64::try_from(rec.pos0).unwrap_or(0);
    let end = if rec.is_unmapped() {
        start0 + 1
    } else {
        rec.reference_end0()
    };
    let bin = reg2bin(start0, end, BAI_MIN_SHIFT, BAI_DEPTH);
    u16::try_from(bin).unwrap_or(0)
}

fn pack_bam_seq(seq: &[u8]) -> Vec<u8> {
    let mut out = vec![0_u8; (seq.len() + 1) >> 1];
    for (idx, &b) in seq.iter().enumerate() {
        let nib: u8 = match b.to_ascii_uppercase() {
            b'A' => 1,
            b'C' => 2,
            b'G' => 4,
            b'T' | b'U' => 8,
            _ => 15,
        };
        if (idx & 1) == 0 {
            out[idx >> 1] |= nib << 4;
        } else {
            out[idx >> 1] |= nib;
        }
    }
    out
}
