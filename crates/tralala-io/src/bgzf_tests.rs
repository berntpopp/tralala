//! `BGZF` reader tests.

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

/// Incompressible bytes, so each `BGZF` block stays near `64 KiB` compressed.
fn noise(len: usize) -> Vec<u8> {
    let mut x = 0x9E37_79B9_7F4A_7C15_u64;
    (0..len)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x.to_le_bytes()[3]
        })
        .collect()
}

/// Reads all of `bgzf` with read-ahead on a `threads`-wide pool: `(payload, offsets, went
/// parallel)` or the error.
fn read_with_prefetch(bgzf: &[u8], threads: usize) -> Result<(Vec<u8>, Vec<u64>, bool), String> {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(|e| e.to_string())?;
    pool.install(|| {
        let mut reader = BgzfReader::new(Cursor::new(bgzf));
        reader
            .seek_virtual(VirtualOffset(0))
            .map_err(|e| e.to_string())?;
        reader.set_prefetch_end(u64::MAX);
        let (mut out, mut voffs, mut piece) = (Vec::new(), Vec::new(), Vec::new());
        loop {
            voffs.push(reader.virtual_offset().raw());
            let avail = reader
                .fill_uncompressed_slice()
                .map_err(|e| e.to_string())?
                .len();
            if avail == 0 {
                return Ok((out, voffs, !reader.slots.is_empty()));
            }
            reader
                .read_exact_into(&mut piece, avail.min(40_009))
                .map_err(|e| e.to_string())?;
            out.extend_from_slice(&piece);
        }
    })
}

#[test]
fn parallel_prefetch_matches_serial_bytes_and_offsets_across_windows() {
    // ~100 blocks: more than one prefetch window.
    let payload = noise(100 * DEFAULT_BGZF_WRITE_CHUNK + 777);
    let mut compressed = Vec::new();
    write_bgzf_stream(&mut compressed, &payload, DEFAULT_BGZF_WRITE_CHUNK).unwrap();
    let serial = read_with_prefetch(&compressed, 1).unwrap();
    let parallel = read_with_prefetch(&compressed, 4).unwrap();
    assert_eq!(serial.0, payload);
    assert!(!serial.2 && parallel.2);
    assert_eq!((parallel.0, parallel.1), (serial.0, serial.1));
}

/// Compressed offset of block `n` (from each header's `BSIZE`).
fn block_start(bgzf: &[u8], n: usize) -> usize {
    (0..n).fold(0, |at, _| {
        at + usize::from(u16::from_le_bytes([bgzf[at + 16], bgzf[at + 17]])) + 1
    })
}

#[test]
fn parallel_prefetch_reports_corrupt_block_crc_like_serial() {
    let payload = noise(80 * DEFAULT_BGZF_WRITE_CHUNK);
    let mut compressed = Vec::new();
    write_bgzf_stream(&mut compressed, &payload, DEFAULT_BGZF_WRITE_CHUNK).unwrap();
    // Flip one CRC32 bit of block 70 (second prefetch window).
    let pos = block_start(&compressed, 70);
    let crc_at = block_start(&compressed, 71) - 8;
    compressed[crc_at] ^= 0x01;
    let serial = read_with_prefetch(&compressed, 1).unwrap_err();
    let parallel = read_with_prefetch(&compressed, 4).unwrap_err();
    assert!(
        serial.contains(&format!("CRC32 mismatch at offset {pos}")),
        "{serial}"
    );
    assert_eq!(parallel, serial);
}

#[test]
fn prefetched_corrupt_block_past_the_consumed_range_never_surfaces() {
    const N: usize = 40;
    let payload = noise(80 * DEFAULT_BGZF_WRITE_CHUNK);
    let mut compressed = Vec::new();
    write_bgzf_stream(&mut compressed, &payload, DEFAULT_BGZF_WRITE_CHUNK).unwrap();
    // Block N is read ahead (chunk ends at (N, 0)) and fails CRC; block N + 1 is never reached.
    let end_n = block_start(&compressed, N);
    for crc_at in [N + 1, N + 2].map(|b| block_start(&compressed, b) - 8) {
        compressed[crc_at] ^= 0x01;
    }
    let read_to_n = |threads: usize| -> Vec<Vec<u8>> {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        pool.install(|| {
            let mut reader = BgzfReader::new(Cursor::new(&compressed));
            let mut passes = Vec::new();
            for _ in 0..2 {
                reader.seek_virtual(VirtualOffset(0)).unwrap();
                reader.set_prefetch_end(end_n as u64);
                let mut got = Vec::new();
                reader
                    .read_exact_into(&mut got, N * DEFAULT_BGZF_WRITE_CHUNK)
                    .unwrap();
                assert_eq!(reader.virtual_offset(), VirtualOffset::new(end_n as u64, 0));
                passes.push(got);
            }
            assert_eq!(!reader.slots.is_empty(), threads > 1);
            passes
        })
    };
    let serial = read_to_n(1);
    assert_eq!(serial[0], payload[..N * DEFAULT_BGZF_WRITE_CHUNK]);
    assert_eq!(read_to_n(4), serial);
}
