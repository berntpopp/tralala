//! Decodes a `CRAM` slice's core and external blocks from the raw container body: rANS 4x8,
//! rANS Nx16 and name-tokeniser blocks with our own decoders, gzip with `flate2`, raw blocks as they are. A slice with any other
//! codec returns `None`, and the caller falls back to `noodles`' own slice decode.

use std::borrow::Cow;
use std::io::Result;

use crate::rans_nx16::{Src, bad};

/// A slice's `(core data, [(content id, external data)])`, as `noodles`' `decode_blocks`.
pub(crate) type SliceBlocks<'c> = (Cow<'c, [u8]>, Vec<(i32, Cow<'c, [u8]>)>);

/// One block header and its compressed bytes.
pub(crate) struct Block<'c> {
    pub(crate) method: u8,
    pub(crate) content_type: u8,
    pub(crate) content_id: i32,
    ulen: usize,
    pub(crate) data: &'c [u8],
}

/// `ITF8` integer (inlined 1- and 2-byte fast paths cover ~98% of CRAM fields).
#[inline]
pub(crate) fn itf8(src: &mut Src<'_>) -> Result<i32> {
    let b = src.0;
    let first = *b.first().ok_or_else(|| bad("unexpected end of data"))?;
    if first < 0x80 {
        src.0 = &b[1..];
        return Ok(i32::from(first));
    }
    if first < 0xc0 {
        let b1 = *b.get(1).ok_or_else(|| bad("unexpected end of data"))?;
        src.0 = &b[2..];
        return Ok(((i32::from(first) & 0x3f) << 8) | i32::from(b1));
    }
    itf8_slow(src)
}

#[cold]
fn itf8_slow(src: &mut Src<'_>) -> Result<i32> {
    let first = src.u8()?;
    let extra = first.leading_ones() as usize;
    let b0 = u32::from(first);
    let mut v = if extra >= 4 {
        b0 & 0x0f
    } else {
        b0 & (0xff >> (extra + 1))
    };
    for (i, &b) in src.take(extra.min(4))?.iter().enumerate() {
        v = if i == 3 {
            (v << 4) | (u32::from(b) & 0x0f)
        } else {
            (v << 8) | u32::from(b)
        };
    }
    Ok(v.cast_signed())
}

/// `LTF8` integer (only skipped here).
fn skip_ltf8(src: &mut Src<'_>) -> Result<()> {
    let extra = src.u8()?.leading_ones() as usize;
    src.take(extra).map(|_| ())
}

/// `LTF8` integer: as many leading one bits in the first byte as bytes follow (big-endian).
pub(crate) fn ltf8(src: &mut Src<'_>) -> Result<u64> {
    let first = src.u8()?;
    let extra = first.leading_ones() as usize;
    let mut v = u64::from(first) & (0xff_u64 >> (extra + 1).min(8));
    for &b in src.take(extra)? {
        v = (v << 8) | u64::from(b);
    }
    Ok(v)
}

pub(crate) fn read_block<'c>(src: &mut Src<'c>) -> Result<Block<'c>> {
    let start = src.0;
    let method = src.u8()?;
    let content_type = src.u8()?;
    let content_id = itf8(src)?;
    let comp_len = usize::try_from(itf8(src)?).map_err(|_| bad("block size"))?;
    let ulen = usize::try_from(itf8(src)?).map_err(|_| bad("block size"))?;
    let data = src.take(comp_len)?;
    let mut crc = flate2::Crc::new();
    crc.update(&start[..start.len() - src.0.len()]);
    if crc.sum() != src.u32()? {
        return Err(bad("block checksum mismatch"));
    }
    let method = if ulen == 0 { 0 } else { method };
    Ok(Block {
        method,
        content_type,
        content_id,
        ulen,
        data,
    })
}

/// Decodes one block (`None` for a codec left to `noodles`).
pub(crate) fn decode_block<'c>(b: &Block<'c>) -> Result<Option<Cow<'c, [u8]>>> {
    let out = match b.method {
        0 => return Ok(Some(Cow::from(b.data))),
        1 => gunzip(b.data, b.ulen)?,
        4 => crate::rans4x8::decode(b.data, b.ulen)?,
        5 => crate::rans_nx16::decode(b.data, b.ulen)?,
        8 => crate::tok3::decode(b.data, b.ulen)?,
        _ => return Ok(None),
    };
    if out.len() != b.ulen {
        return Err(bad("decoded block length"));
    }
    Ok(Some(Cow::from(out)))
}

fn gunzip(src: &[u8], ulen: usize) -> Result<Vec<u8>> {
    let mut out = Vec::with_capacity(ulen);
    std::io::Read::read_to_end(&mut flate2::read::MultiGzDecoder::new(src), &mut out)?;
    if out.len() != ulen {
        return Err(bad("gzip block length"));
    }
    Ok(out)
}

/// Decodes the blocks of the slice `src` (from its header block to the slice end).
pub(crate) fn decode_slice(src: &[u8]) -> Result<Option<SliceBlocks<'_>>> {
    Ok(slice_parts(src, |_| true)?.map(|(_, blocks)| blocks))
}

/// The slice `src`'s (raw) header block data, its core block and the external blocks whose
/// content id `keep` accepts, decoded; `None` when one of them has a codec left to `noodles`.
pub(crate) fn slice_parts(
    src: &[u8],
    keep: impl Fn(i32) -> bool,
) -> Result<Option<(&[u8], SliceBlocks<'_>)>> {
    let mut src = Src(src);
    let header = read_block(&mut src)?;
    if header.method != 0 || header.content_type != 2 {
        return Ok(None);
    }
    let mut h = Src(header.data);
    for _ in 0..4 {
        itf8(&mut h)?;
    }
    skip_ltf8(&mut h)?;
    let n_blocks = usize::try_from(itf8(&mut h)?).map_err(|_| bad("block count"))?;
    let core = read_block(&mut src)?;
    if core.content_type != 5 {
        return Err(bad("expected a core data block"));
    }
    let Some(core_out) = decode_block(&core)? else {
        return Ok(None);
    };
    // The count is untrusted: blocks past the slice end fail to read.
    let mut external = Vec::with_capacity(n_blocks.saturating_sub(1).min(1 << 8));
    for _ in 1..n_blocks {
        let b = read_block(&mut src)?;
        if b.content_type != 4 {
            return Err(bad("expected an external data block"));
        }
        if !keep(b.content_id) {
            continue;
        }
        let Some(out) = decode_block(&b)? else {
            return Ok(None);
        };
        external.push((b.content_id, out));
    }
    Ok(Some((header.data, (core_out, external))))
}

#[cfg(test)]
#[path = "cram_blocks_tests.rs"]
mod tests;
