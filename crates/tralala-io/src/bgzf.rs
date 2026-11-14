//! Zero-allocation reusable `zlib-rs` `BGZF` reader, `VirtualOffset` algebra, and block writer.

use std::io::{Read, Seek, SeekFrom, Write};

use flate2::{Compress, Compression, Crc, Decompress, FlushCompress, FlushDecompress, Status};

use crate::error::IoError;

/// Maximum uncompressed payload length in a single `BGZF` block (`64 KiB`).
pub const MAX_BGZF_BLOCK_UNCOMPRESSED: usize = 65_536;

/// Safe maximum uncompressed chunk size guaranteed to fit in a `64 KiB` compressed `BGZF` block.
pub const DEFAULT_BGZF_WRITE_CHUNK: usize = 65_280;

/// Canonical 28-byte empty `BGZF` `EOF` marker block.
pub const BGZF_EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

const FIXED_HEADER_LEN: usize = 12;
const TRAILER_LEN: usize = 8;

/// 64-bit `SAM`/`BAM` virtual file offset `(compressed_block_offset << 16) | uncompressed_offset`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Default)]
pub struct VirtualOffset(pub u64);

impl VirtualOffset {
    /// Packs `block_offset` (`48-bit` compressed file byte offset) and `uncompressed_offset`.
    #[inline]
    #[must_use]
    pub const fn new(block_offset: u64, uncompressed_offset: u16) -> Self {
        Self((block_offset << 16) | (uncompressed_offset as u64))
    }

    /// Raw packed `u64` value.
    #[inline]
    #[must_use]
    pub const fn raw(self) -> u64 {
        self.0
    }

    /// Compressed byte offset of the `BGZF` block in the underlying file (`voff >> 16`).
    #[inline]
    #[must_use]
    pub const fn block_offset(self) -> u64 {
        self.0 >> 16
    }

    /// Byte offset inside the decompressed `BGZF` block (`voff & 0xFFFF`).
    #[inline]
    #[must_use]
    pub const fn uncompressed_offset(self) -> usize {
        (self.0 & 0xFFFF) as usize
    }
}

/// Reusable zero-per-block-allocation `BGZF` reader backed by `flate2` (`zlib-rs`).
#[derive(Debug)]
pub struct BgzfReader<R> {
    inner: R,
    decompress: Decompress,
    crc: Crc,
    raw_block_buf: Vec<u8>,
    uncompressed_buf: Vec<u8>,
    stream_pos: u64,
    block_offset: u64,
    next_block_offset: u64,
    block_len: usize,
    pos_in_block: usize,
    at_eof: bool,
    saw_eof_marker: bool,
}

impl<R: Read> BgzfReader<R> {
    /// Wraps `inner` in a `BGZF` block reader with pre-allocated `64 KiB` buffers.
    #[must_use]
    pub fn new(inner: R) -> Self {
        Self {
            inner,
            decompress: Decompress::new(false),
            crc: Crc::new(),
            raw_block_buf: vec![0_u8; MAX_BGZF_BLOCK_UNCOMPRESSED + 256],
            uncompressed_buf: vec![0_u8; MAX_BGZF_BLOCK_UNCOMPRESSED],
            stream_pos: 0,
            block_offset: 0,
            next_block_offset: 0,
            block_len: 0,
            pos_in_block: 0,
            at_eof: false,
            saw_eof_marker: false,
        }
    }

    /// Returns the normalized current [`VirtualOffset`].
    ///
    /// When the current block's payload is completely consumed (`pos_in_block == block_len`),
    /// this normalizes automatically to `(next_block_offset << 16) | 0`.
    #[inline]
    #[must_use]
    pub const fn virtual_offset(&self) -> VirtualOffset {
        if self.at_eof || self.pos_in_block >= self.block_len {
            VirtualOffset::new(self.next_block_offset, 0)
        } else {
            #[expect(
                clippy::cast_possible_truncation,
                reason = "pos_in_block < block_len <= 65536 guarantees pos_in_block <= 65535"
            )]
            let uoff = self.pos_in_block as u16;
            VirtualOffset::new(self.block_offset, uoff)
        }
    }

    /// Returns `true` if a 28-byte empty `BGZF` `EOF` marker block has been encountered.
    #[inline]
    #[must_use]
    pub const fn saw_eof_marker(&self) -> bool {
        self.saw_eof_marker
    }

    /// Borrows the underlying byte reader.
    #[inline]
    #[must_use]
    pub const fn get_ref(&self) -> &R {
        &self.inner
    }

    /// Reads exactly `len` uncompressed bytes into `dst`, reusing `dst`'s heap allocation
    /// across arbitrarily many `BGZF` blocks (including `> 1 MiB` long-read `BAM` records).
    pub fn read_exact_into(&mut self, dst: &mut Vec<u8>, len: usize) -> Result<(), IoError> {
        dst.clear();
        dst.reserve(len.min(MAX_BGZF_BLOCK_UNCOMPRESSED));
        while dst.len() < len {
            let chunk = self.fill_uncompressed_slice()?;
            if chunk.is_empty() {
                return Err(IoError::InvalidBgzf(format!(
                    "unexpected BGZF EOF after {} of {len} requested bytes",
                    dst.len()
                )));
            }
            let take = chunk.len().min(len - dst.len());
            dst.extend_from_slice(&chunk[..take]);
            self.consume_uncompressed(take);
        }
        Ok(())
    }

    /// Reads a little-endian `u32` (such as a `BAM` `block_size`), returning `Ok(None)` on clean `EOF`.
    pub fn read_u32_le_or_eof(&mut self) -> Result<Option<u32>, IoError> {
        let first = self.fill_uncompressed_slice()?;
        if first.is_empty() {
            return Ok(None);
        }
        let mut bytes = [0_u8; 4];
        let mut got = 0_usize;
        while got < 4 {
            let avail = self.fill_uncompressed_slice()?;
            if avail.is_empty() {
                return Err(IoError::InvalidBgzf(
                    "truncated 4-byte integer at BGZF EOF".to_owned(),
                ));
            }
            let take = avail.len().min(4 - got);
            bytes[got..(got + take)].copy_from_slice(&avail[..take]);
            self.consume_uncompressed(take);
            got += take;
        }
        Ok(Some(u32::from_le_bytes(bytes)))
    }

    /// Ensures a non-empty uncompressed slice is buffered (or returns `&[]` at `EOF`).
    pub fn fill_uncompressed_slice(&mut self) -> Result<&[u8], IoError> {
        while !self.at_eof && self.pos_in_block >= self.block_len {
            self.load_next_block(true)?;
        }
        if self.at_eof {
            Ok(&[])
        } else {
            Ok(&self.uncompressed_buf[self.pos_in_block..self.block_len])
        }
    }

    /// Advances the uncompressed cursor within the active `BGZF` block.
    #[inline]
    pub fn consume_uncompressed(&mut self, amt: usize) {
        self.pos_in_block = (self.pos_in_block + amt).min(self.block_len);
    }

    fn load_next_block(&mut self, skip_empty: bool) -> Result<(), IoError> {
        loop {
            let start_pos = self.stream_pos;
            let first_read =
                read_full_or_eof(&mut self.inner, &mut self.raw_block_buf[..FIXED_HEADER_LEN])?;
            if first_read == 0 {
                self.block_offset = start_pos;
                self.next_block_offset = start_pos;
                self.block_len = 0;
                self.pos_in_block = 0;
                self.at_eof = true;
                return Ok(());
            }
            if first_read < FIXED_HEADER_LEN {
                return Err(IoError::InvalidBgzf(format!(
                    "truncated BGZF fixed header ({first_read} bytes) at offset {start_pos}"
                )));
            }
            let (total_block_size, header_end) = self.read_rest_of_block(start_pos)?;
            self.stream_pos = start_pos + (total_block_size as u64);
            let isize_len = self.inflate_and_verify(start_pos, header_end, total_block_size)?;
            self.block_offset = start_pos;
            self.next_block_offset = self.stream_pos;
            self.block_len = isize_len;
            self.pos_in_block = 0;
            self.saw_eof_marker = isize_len == 0 && total_block_size == BGZF_EOF_BLOCK.len();

            if isize_len == 0 && skip_empty {
                continue;
            }
            return Ok(());
        }
    }

    fn read_rest_of_block(&mut self, start_pos: u64) -> Result<(usize, usize), IoError> {
        let hdr = &self.raw_block_buf[..FIXED_HEADER_LEN];
        if hdr[0] != 0x1f || hdr[1] != 0x8b || hdr[2] != 0x08 || (hdr[3] & 0x04) == 0 {
            return Err(IoError::InvalidBgzf(format!(
                "invalid BGZF magic/flags {:02x?} at offset {start_pos}",
                &hdr[..4]
            )));
        }
        let flg = hdr[3];
        let xlen = usize::from(u16::from_le_bytes([hdr[10], hdr[11]]));
        let extra_end = FIXED_HEADER_LEN + xlen;
        if self.raw_block_buf.len() < extra_end {
            self.raw_block_buf.resize(extra_end, 0);
        }
        self.inner
            .read_exact(&mut self.raw_block_buf[FIXED_HEADER_LEN..extra_end])
            .map_err(|e| {
                IoError::InvalidBgzf(format!(
                    "truncated BGZF XLEN ({xlen}) at offset {start_pos}: {e}"
                ))
            })?;

        let bsize = find_bc_bsize(&self.raw_block_buf[FIXED_HEADER_LEN..extra_end], start_pos)?;
        let total_size = usize::from(bsize) + 1;
        if total_size < extra_end + TRAILER_LEN {
            return Err(IoError::InvalidBgzf(format!(
                "BGZF BSIZE+1 ({total_size}) smaller than header+trailer at offset {start_pos}"
            )));
        }
        if self.raw_block_buf.len() < total_size {
            self.raw_block_buf.resize(total_size, 0);
        }
        self.inner
            .read_exact(&mut self.raw_block_buf[extra_end..total_size])
            .map_err(|e| {
                IoError::InvalidBgzf(format!(
                    "truncated BGZF block body at offset {start_pos}: {e}"
                ))
            })?;

        let header_end = skip_optional_gzip_fields(
            &self.raw_block_buf[..total_size - TRAILER_LEN],
            flg,
            extra_end,
            start_pos,
        )?;
        Ok((total_size, header_end))
    }

    fn inflate_and_verify(
        &mut self,
        start_pos: u64,
        header_end: usize,
        total_size: usize,
    ) -> Result<usize, IoError> {
        let trailer_start = total_size - TRAILER_LEN;
        let expected_crc = u32::from_le_bytes([
            self.raw_block_buf[trailer_start],
            self.raw_block_buf[trailer_start + 1],
            self.raw_block_buf[trailer_start + 2],
            self.raw_block_buf[trailer_start + 3],
        ]);
        let expected_isize = u32::from_le_bytes([
            self.raw_block_buf[trailer_start + 4],
            self.raw_block_buf[trailer_start + 5],
            self.raw_block_buf[trailer_start + 6],
            self.raw_block_buf[trailer_start + 7],
        ]) as usize;

        if expected_isize > MAX_BGZF_BLOCK_UNCOMPRESSED {
            return Err(IoError::InvalidBgzf(format!(
                "BGZF block ISIZE {expected_isize} exceeds 65536 at offset {start_pos}"
            )));
        }

        let deflate_slice = &self.raw_block_buf[header_end..trailer_start];
        self.decompress.reset(false);
        let status = self
            .decompress
            .decompress(
                deflate_slice,
                &mut self.uncompressed_buf[..expected_isize],
                FlushDecompress::Finish,
            )
            .map_err(|e| {
                IoError::InvalidBgzf(format!("deflate error at offset {start_pos}: {e}"))
            })?;

        let total_out = usize::try_from(self.decompress.total_out()).unwrap_or(usize::MAX);
        if status != Status::StreamEnd || total_out != expected_isize {
            return Err(IoError::InvalidBgzf(format!(
                "incomplete deflate stream (status={status:?}, out={total_out}, expected={expected_isize}) at offset {start_pos}"
            )));
        }

        self.crc.reset();
        self.crc.update(&self.uncompressed_buf[..expected_isize]);
        let got_crc = self.crc.sum();
        if got_crc != expected_crc {
            return Err(IoError::InvalidBgzf(format!(
                "BGZF CRC32 mismatch at offset {start_pos}: expected {expected_crc:#010x}, got {got_crc:#010x}"
            )));
        }
        Ok(expected_isize)
    }
}

impl<R: Read + Seek> BgzfReader<R> {
    /// Seeks to `target` [`VirtualOffset`], automatically normalizing block-end boundaries
    /// (`uncompressed_offset == current_block.len()`) to offset `0` of the next `BGZF` block.
    pub fn seek_virtual(&mut self, target: VirtualOffset) -> Result<(), IoError> {
        let block_off = target.block_offset();
        let uoff = target.uncompressed_offset();
        self.inner.seek(SeekFrom::Start(block_off))?;
        self.stream_pos = block_off;
        self.block_offset = block_off;
        self.next_block_offset = block_off;
        self.block_len = 0;
        self.pos_in_block = 0;
        self.at_eof = false;
        self.saw_eof_marker = false;

        self.load_next_block(false)?;
        if self.at_eof {
            if uoff != 0 {
                return Err(IoError::InvalidBgzf(format!(
                    "cannot seek to non-zero uncompressed offset {uoff} at physical EOF"
                )));
            }
            self.saw_eof_marker = self.has_eof_marker_before(block_off)?;
            return Ok(());
        }
        if uoff > self.block_len {
            return Err(IoError::InvalidBgzf(format!(
                "virtual offset uncompressed_offset {uoff} exceeds block length {} at block {block_off}",
                self.block_len
            )));
        }
        if uoff == self.block_len {
            self.pos_in_block = self.block_len;
            self.load_next_block(true)?;
        } else {
            self.pos_in_block = uoff;
        }
        Ok(())
    }

    fn has_eof_marker_before(&mut self, eof_pos: u64) -> Result<bool, IoError> {
        let marker_len = BGZF_EOF_BLOCK.len() as u64;
        if eof_pos < marker_len {
            return Ok(false);
        }
        self.inner.seek(SeekFrom::Start(eof_pos - marker_len))?;
        let mut tail = [0_u8; BGZF_EOF_BLOCK.len()];
        let got = read_full_or_eof(&mut self.inner, &mut tail)?;
        Ok(got == BGZF_EOF_BLOCK.len() && tail == BGZF_EOF_BLOCK)
    }
}

impl<R: Read> Read for BgzfReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let avail = self
            .fill_uncompressed_slice()
            .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e.to_string()))?;
        if avail.is_empty() {
            return Ok(0);
        }
        let take = avail.len().min(buf.len());
        buf[..take].copy_from_slice(&avail[..take]);
        self.consume_uncompressed(take);
        Ok(take)
    }
}

pub(crate) fn read_full_or_eof<R: Read>(reader: &mut R, buf: &mut [u8]) -> Result<usize, IoError> {
    let mut read_total = 0_usize;
    while read_total < buf.len() {
        match reader.read(&mut buf[read_total..]) {
            Ok(0) => break,
            Ok(n) => read_total += n,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
            Err(e) => return Err(IoError::Io(e)),
        }
    }
    Ok(read_total)
}

fn find_bc_bsize(extra: &[u8], start_pos: u64) -> Result<u16, IoError> {
    let mut idx = 0_usize;
    while idx + 4 <= extra.len() {
        let si1 = extra[idx];
        let si2 = extra[idx + 1];
        let slen = usize::from(u16::from_le_bytes([extra[idx + 2], extra[idx + 3]]));
        let data_start = idx + 4;
        let data_end = data_start + slen;
        if data_end > extra.len() {
            break;
        }
        if si1 == b'B' && si2 == b'C' && slen == 2 {
            return Ok(u16::from_le_bytes([
                extra[data_start],
                extra[data_start + 1],
            ]));
        }
        idx = data_end;
    }
    Err(IoError::InvalidBgzf(format!(
        "missing BC subfield in BGZF header at offset {start_pos}"
    )))
}

fn skip_optional_gzip_fields(
    buf: &[u8],
    flg: u8,
    mut pos: usize,
    start_pos: u64,
) -> Result<usize, IoError> {
    for flag_bit in [0x08_u8, 0x10_u8] {
        if (flg & flag_bit) != 0 {
            let rel_nul = buf
                .get(pos..)
                .and_then(|s| s.iter().position(|&b| b == 0))
                .ok_or_else(|| {
                    IoError::InvalidBgzf(format!(
                        "unterminated optional GZIP string field at offset {start_pos}"
                    ))
                })?;
            pos += rel_nul + 1;
        }
    }
    if (flg & 0x02) != 0 {
        pos += 2;
    }
    if pos > buf.len() {
        return Err(IoError::InvalidBgzf(format!(
            "optional GZIP header fields overflow BGZF block at offset {start_pos}"
        )));
    }
    Ok(pos)
}

const fn build_bgzf_header(bsize: u16) -> [u8; 18] {
    let bsize_le = bsize.to_le_bytes();
    [
        0x1f,
        0x8b,
        0x08,
        0x04,
        0,
        0,
        0,
        0,
        0,
        0xff,
        0x06,
        0x00,
        b'B',
        b'C',
        0x02,
        0x00,
        bsize_le[0],
        bsize_le[1],
    ]
}

/// Compresses `uncompressed` (`<= 65536` bytes) and writes a single `BGZF` block to `writer`.
///
/// Passing an empty slice writes the canonical 28-byte [`BGZF_EOF_BLOCK`].
pub fn write_bgzf_block<W: Write>(writer: &mut W, uncompressed: &[u8]) -> Result<usize, IoError> {
    if uncompressed.is_empty() {
        writer.write_all(&BGZF_EOF_BLOCK)?;
        return Ok(BGZF_EOF_BLOCK.len());
    }
    if uncompressed.len() > MAX_BGZF_BLOCK_UNCOMPRESSED {
        return Err(IoError::InvalidBgzf(format!(
            "uncompressed BGZF payload ({}) exceeds 65536 bytes",
            uncompressed.len()
        )));
    }

    let mut compressor = Compress::new(Compression::default(), false);
    let mut deflated = vec![0_u8; uncompressed.len() + 128];
    let status = compressor
        .compress(uncompressed, &mut deflated, FlushCompress::Finish)
        .map_err(|e| IoError::InvalidBgzf(format!("BGZF deflate compression failed: {e}")))?;
    if status != Status::StreamEnd {
        return Err(IoError::InvalidBgzf(
            "BGZF deflate buffer did not finish in one block".to_owned(),
        ));
    }
    let comp_len = usize::try_from(compressor.total_out()).unwrap_or(usize::MAX);
    let total_size = 18 + comp_len + TRAILER_LEN;
    if total_size > MAX_BGZF_BLOCK_UNCOMPRESSED {
        return Err(IoError::InvalidBgzf(format!(
            "compressed BGZF block ({total_size} bytes) exceeds 65536; split input <= {DEFAULT_BGZF_WRITE_CHUNK}"
        )));
    }

    #[expect(
        clippy::cast_possible_truncation,
        reason = "total_size <= 65536 and >= 26 guarantees total_size - 1 fits in u16"
    )]
    let header = build_bgzf_header((total_size - 1) as u16);
    let mut crc = Crc::new();
    crc.update(uncompressed);
    #[expect(
        clippy::cast_possible_truncation,
        reason = "uncompressed.len() <= 65536 fits in u32"
    )]
    let isize_u32 = uncompressed.len() as u32;

    writer.write_all(&header)?;
    writer.write_all(&deflated[..comp_len])?;
    writer.write_all(&crc.sum().to_le_bytes())?;
    writer.write_all(&isize_u32.to_le_bytes())?;
    Ok(total_size)
}

/// Writes an arbitrary uncompressed byte slice as `BGZF` blocks followed by [`BGZF_EOF_BLOCK`].
pub fn write_bgzf_stream<W: Write>(
    writer: &mut W,
    uncompressed: &[u8],
    max_chunk_bytes: usize,
) -> Result<(), IoError> {
    let chunk_cap = if max_chunk_bytes == 0 {
        DEFAULT_BGZF_WRITE_CHUNK
    } else {
        max_chunk_bytes.min(DEFAULT_BGZF_WRITE_CHUNK)
    };
    for chunk in uncompressed.chunks(chunk_cap) {
        write_bgzf_block(writer, chunk)?;
    }
    writer.write_all(&BGZF_EOF_BLOCK)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn virtual_offset_packs_and_normalizes_block_boundaries() {
        let mut raw = Vec::new();
        let full_block = vec![b'A'; 65_536];
        let b0_len = write_bgzf_block(&mut raw, &full_block).unwrap();
        let _b1_len = write_bgzf_block(&mut raw, b"HELLO_WORLD").unwrap();
        raw.extend_from_slice(&BGZF_EOF_BLOCK);

        let mut reader = BgzfReader::new(Cursor::new(raw));
        let mut first = Vec::new();
        reader.read_exact_into(&mut first, 65_536).unwrap();
        assert_eq!(first.len(), 65_536);

        // Consuming exact end of 65536-byte block normalizes to (b0_len, 0)!
        assert_eq!(
            reader.virtual_offset(),
            VirtualOffset::new(b0_len as u64, 0)
        );

        // Seeking explicitly to (0, block_len) on a smaller block also normalizes to next block!
        let mut raw2 = Vec::new();
        let s0 = write_bgzf_block(&mut raw2, b"ABCDEF").unwrap();
        let _s1 = write_bgzf_block(&mut raw2, b"XYZ").unwrap();
        raw2.extend_from_slice(&BGZF_EOF_BLOCK);

        let mut r2 = BgzfReader::new(Cursor::new(raw2));
        r2.seek_virtual(VirtualOffset::new(0, 6)).unwrap();
        assert_eq!(r2.virtual_offset(), VirtualOffset::new(s0 as u64, 0));
        let mut tail = Vec::new();
        r2.read_exact_into(&mut tail, 3).unwrap();
        assert_eq!(tail, b"XYZ");
        assert_eq!(r2.fill_uncompressed_slice().unwrap(), b"");
        assert!(r2.saw_eof_marker());
    }

    #[test]
    fn reads_multi_megabyte_payload_across_20_plus_bgzf_blocks_and_checks_crc() {
        let payload: Vec<u8> = (0..1_400_000_u32)
            .map(|i| ((i.wrapping_mul(31) ^ (i >> 5)) & 0xFF) as u8)
            .collect();
        let mut compressed = Vec::new();
        write_bgzf_stream(&mut compressed, &payload, DEFAULT_BGZF_WRITE_CHUNK).unwrap();

        let mut reader = BgzfReader::new(Cursor::new(compressed.clone()));
        let mut out = Vec::new();
        reader.read_exact_into(&mut out, payload.len()).unwrap();
        assert_eq!(out, payload);
        assert_eq!(reader.read_u32_le_or_eof().unwrap(), None);
        assert!(reader.saw_eof_marker());

        // Corrupt a payload byte -> deflate verification must fail!
        let mut bad_deflate = compressed.clone();
        bad_deflate[25] ^= 0xFF;
        let mut bad_reader = BgzfReader::new(Cursor::new(bad_deflate));
        assert!(bad_reader.read_exact_into(&mut out, payload.len()).is_err());

        // Corrupt the 4-byte CRC32 trailer of a valid single block -> CRC32 check itself must fail!
        let mut single_blk = Vec::new();
        let blk_len = write_bgzf_block(&mut single_blk, b"ACGTACGTACGTACGT").unwrap();
        single_blk.extend_from_slice(&BGZF_EOF_BLOCK);
        single_blk[blk_len - 8] ^= 0x01;
        let mut crc_reader = BgzfReader::new(Cursor::new(single_blk));
        let crc_err = crc_reader.read_exact_into(&mut out, 16).unwrap_err();
        assert!(crc_err.to_string().contains("CRC32 mismatch"));
    }

    #[test]
    fn saw_eof_marker_tracks_only_trailing_empty_eof_block() {
        let mut truncated_after_middle_empty = Vec::new();
        write_bgzf_block(&mut truncated_after_middle_empty, b"HEAD").unwrap();
        truncated_after_middle_empty.extend_from_slice(&BGZF_EOF_BLOCK);
        write_bgzf_block(&mut truncated_after_middle_empty, b"TAIL").unwrap();

        let mut reader = BgzfReader::new(Cursor::new(truncated_after_middle_empty));
        let mut buf = Vec::new();
        reader.read_exact_into(&mut buf, 8).unwrap();
        assert_eq!(buf, b"HEADTAIL");
        assert_eq!(reader.read_u32_le_or_eof().unwrap(), None);
        assert!(!reader.saw_eof_marker());
    }
}
