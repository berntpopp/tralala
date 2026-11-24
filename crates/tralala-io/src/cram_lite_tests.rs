//! Hand-built slices against [`super::decode_slice`]: hostile counts are errors, never aborts.

use super::*;

type TestResult = std::result::Result<(), Box<dyn std::error::Error>>;

/// A raw block: method 0, content type, id, sizes, data and its `CRC32`.
fn block(content_type: u8, id: u8, data: &[u8]) -> Vec<u8> {
    let len = u8::try_from(data.len()).unwrap_or(0);
    let mut b = vec![0, content_type, id, len, len];
    b.extend_from_slice(data);
    let mut crc = flate2::Crc::new();
    crc.update(&b);
    b.extend_from_slice(&crc.sum().to_le_bytes());
    b
}

#[test]
fn a_slice_claiming_i32_max_records_is_an_error_not_an_abort() -> TestResult {
    // Preservation map {SM}, series {BF: EXTERNAL(1)}, no tags.
    let ch = [
        &[8, 1][..],
        b"SM",
        &[0x1b; 5],
        &[6, 1],
        b"BF",
        &[1, 1, 1],
        &[1, 0],
    ]
    .concat();
    let plan = Plan::new(CompressionMap::parse(&ch)?);
    // Unmapped slice (ref -1) of i32::MAX records, one block (core), no reference.
    let max = [0xf7, 0xff, 0xff, 0xff, 0x0f];
    let minus_one = [0xff, 0xff, 0xff, 0xff, 0x0f];
    let header = [
        &minus_one[..],
        &[0, 0],
        &max,
        &[0, 1, 0],
        &minus_one,
        &[0; 16],
    ]
    .concat();
    let src = [block(2, 0, &header), block(5, 0, &[])].concat();
    let contig = |_: usize, _: (u64, u64)| Err(std::io::Error::other("no reference"));
    let mut out = LiteRecords::default();
    // BF reads a block the slice lacks: the decode fails on the first record.
    assert!(decode_slice(&plan, &src, &contig, &mut out).is_err());
    Ok(())
}
