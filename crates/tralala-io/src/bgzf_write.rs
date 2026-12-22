//! `BGZF` block writer of the tests' fixtures (`test-support` feature).

use std::io::Write;

use flate2::{Compress, Compression, Crc, FlushCompress, Status};

use super::{BGZF_EOF_BLOCK, DEFAULT_BGZF_WRITE_CHUNK, MAX_BGZF_BLOCK_UNCOMPRESSED, TRAILER_LEN};
use crate::error::IoError;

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
