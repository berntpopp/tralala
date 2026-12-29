//! Security bounds (`tok3` `[0xC1, 0, 0]` & `DUP` bombs, `cram_blocks` propagation) and
//! deterministic `RngStream` mutation fuzz tests for `tok3`, `rans4x8`, `cram_blocks`, `cram_map`.

use std::io::ErrorKind;
use std::path::Path;

use tralala_core::rng::RngStream;

use super::{Block, check_container, decode_block, decode_slice, read_block};
use crate::cram::cram_io::SeekBuf;
use crate::cram_map::{CompressionMap, SliceHeader};
use crate::rans_nx16::Src;

/// Builds a `tok3` header (`ulen`, `n_names`, `arith=0`) followed by `body`.
fn tok3_frame(ulen: u32, n_names: u32, body: &[u8]) -> Vec<u8> {
    let mut v = Vec::with_capacity(9 + body.len());
    v.extend_from_slice(&ulen.to_le_bytes());
    v.extend_from_slice(&n_names.to_le_bytes());
    v.push(0);
    v.extend_from_slice(body);
    v
}

/// Wraps a raw uncompressed `CAT` rANS Nx16 stream with declared `len`.
fn rans_cat_stream(payload: &[u8]) -> Vec<u8> {
    let mut v = vec![0x20_u8]; // CAT, NO_SIZE=0
    let mut n = u32::try_from(payload.len()).unwrap();
    let mut parts = [0_u8; 5];
    let mut k = 0;
    loop {
        parts[k] = u8::try_from(n & 0x7f).unwrap();
        n >>= 7;
        k += 1;
        if n == 0 {
            break;
        }
    }
    for i in (0..k).rev() {
        v.push(parts[i] | if i == 0 { 0 } else { 0x80 });
    }
    v.extend_from_slice(payload);
    v
}

fn push_tok3_stream(out: &mut Vec<u8>, ttype: u8, payload: &[u8]) {
    let rans = rans_cat_stream(payload);
    out.push(ttype);
    assert!(rans.len() < 128);
    out.push(u8::try_from(rans.len()).unwrap());
    out.extend_from_slice(&rans);
}

#[test]
fn tok3_c1_dup_bomb_rejected_before_oom() {
    // Repeated [0xC1, 0, 0]: new_pos + dup + ALPHA(1) copying (0, 0) every entry.
    let small_body = [0xC1_u8, 0, 0].repeat(64);
    let small = tok3_frame(16, 16, &small_body);
    let err = crate::tok3::decode(&small, 16).unwrap_err();
    assert_eq!(err.kind(), ErrorKind::InvalidData);
    assert!(
        err.to_string().contains("budget") || err.to_string().contains("position"),
        "expected tok3 budget/position rejection, got: {err}"
    );

    // Larger block with n_names < ulen so pos alone wouldn't catch a cumulative byte explosion.
    let medium_body = [0xC1_u8, 0, 0].repeat(2_000);
    let medium = tok3_frame(65_536, 32_768, &medium_body);
    let err = crate::tok3::decode(&medium, 65_536).unwrap_err();
    assert_eq!(err.kind(), ErrorKind::InvalidData);
    assert!(
        err.to_string().contains("budget") || err.to_string().contains("position"),
        "expected tok3 budget/position rejection, got: {err}"
    );
}

#[test]
fn tok3_dup_output_explosion_and_substream_1gib_rejected() {
    // 1) Name 0 is 10 bytes ("abcdefghij"), Names 1..6 are DUP (dist=1) => 6*11=66 > ulen=16.
    let mut body = Vec::new();
    push_tok3_stream(&mut body, 0x80, &[6, 5, 5, 5, 5, 5]); // pos=0 TYPE: DIFF, DUP*5
    push_tok3_stream(&mut body, 6, &0_u32.to_le_bytes()); // pos=0 DIFF dist=0
    push_tok3_stream(&mut body, 5, &[1_u32; 5].map(u32::to_le_bytes).concat()); // pos=0 DUP dist=1
    push_tok3_stream(&mut body, 0x80, &[1]); // pos=1 TYPE: ALPHA
    push_tok3_stream(&mut body, 1, b"abcdefghij\0"); // pos=1 ALPHA
    push_tok3_stream(&mut body, 0x80, &[12]); // pos=2 TYPE: END
    let dup_bomb = tok3_frame(16, 6, &body);
    let err = crate::tok3::decode(&dup_bomb, 16).unwrap_err();
    assert_eq!(err.kind(), ErrorKind::InvalidData);
    assert!(
        err.to_string().contains("overflow"),
        "expected immediate DUP output overflow rejection, got: {err}"
    );

    // 2) Sub-stream inside tok3 declaring 1 GiB rANS Nx16 header inside block_len = 16.
    let sub_1gib = [0x00_u8, 0x84, 0x80, 0x80, 0x80, 0x00, 0x00, 0x00];
    let mut body2 = vec![0x80, u8::try_from(sub_1gib.len()).unwrap()];
    body2.extend_from_slice(&sub_1gib);
    let err2 = crate::tok3::decode(&tok3_frame(16, 1, &body2), 16).unwrap_err();
    assert_eq!(err2.kind(), ErrorKind::InvalidData);
    assert!(err2.to_string().contains("length"), "got: {err2}");

    // 3) Empty body with huge ulen/n_names must fail before allocating Vec::with_capacity(64 MiB).
    let empty_huge = tok3_frame(1 << 26, 1 << 26, &[]);
    let err3 = crate::tok3::decode(&empty_huge, 1 << 26).unwrap_err();
    assert_eq!(err3.kind(), ErrorKind::InvalidData);

    // 4) Out-of-bounds DUP target (dp > p or dt >= 16).
    let bad_pos = tok3_frame(16, 1, &[0xC1, 200, 0]);
    assert_eq!(
        crate::tok3::decode(&bad_pos, 16).unwrap_err().kind(),
        ErrorKind::InvalidData
    );
    let bad_type = tok3_frame(16, 1, &[0xC1, 0, 20]);
    assert_eq!(
        crate::tok3::decode(&bad_type, 16).unwrap_err().kind(),
        ErrorKind::InvalidData
    );
}

#[test]
fn cram_blocks_propagates_ulen_budget_to_all_decoders() {
    let hdr_1gib = [0x00_u8, 0x84, 0x80, 0x80, 0x80, 0x00, 0x00, 0x00];
    for ulen in [0_usize, 16] {
        let blk = Block {
            method: 5,
            content_type: 4,
            content_id: 0,
            ulen,
            data: &hdr_1gib,
        };
        let err = decode_block(&blk).unwrap_err();
        assert_eq!(err.kind(), ErrorKind::InvalidData, "ulen={ulen}: {err}");
        assert!(err.to_string().contains("length"), "ulen={ulen}: {err}");
    }

    let bomb = tok3_frame(16, 16, &[0xC1_u8, 0, 0].repeat(64));
    let blk_tok = Block {
        method: 8,
        content_type: 4,
        content_id: 0,
        ulen: 16,
        data: &bomb,
    };
    assert_eq!(
        decode_block(&blk_tok).unwrap_err().kind(),
        ErrorKind::InvalidData
    );

    let mut r4_huge = vec![0_u8];
    r4_huge.extend_from_slice(&20_u32.to_le_bytes());
    r4_huge.extend_from_slice(&(1_u32 << 30).to_le_bytes());
    let blk_r4 = Block {
        method: 4,
        content_type: 4,
        content_id: 0,
        ulen: 16,
        data: &r4_huge,
    };
    assert_eq!(
        decode_block(&blk_r4).unwrap_err().kind(),
        ErrorKind::InvalidData
    );
}

fn mutate_buf(rng: &mut RngStream, src: &[u8], max_len: usize) -> Vec<u8> {
    let mut out = src.to_vec();
    let ops = 1 + usize::try_from(rng.below(4)).unwrap();
    for _ in 0..ops {
        match rng.below(5) {
            0 if !out.is_empty() => {
                let i = usize::try_from(rng.below(out.len() as u64)).unwrap();
                out[i] ^= 1 << u8::try_from(rng.below(8)).unwrap();
            }
            1 if !out.is_empty() => {
                let i = usize::try_from(rng.below(out.len() as u64)).unwrap();
                out[i] = u8::try_from(rng.below(256)).unwrap();
            }
            2 if out.len() > 1 => {
                let n = usize::try_from(rng.below(out.len() as u64)).unwrap();
                out.truncate(n);
            }
            3 if out.len() + 3 <= max_len => {
                let pos = usize::try_from(rng.below((out.len() + 1) as u64)).unwrap();
                out.splice(pos..pos, [0xC1_u8, 0, 0]);
            }
            _ if out.len() < max_len => {
                out.push(u8::try_from(rng.below(256)).unwrap());
            }
            _ => {}
        }
    }
    out
}

type BlockSample = (u8, usize, Vec<u8>);

fn collect_slice_blocks(slice: &[u8], slices: &mut Vec<Vec<u8>>, blocks: &mut Vec<BlockSample>) {
    if slices.len() < 4 {
        slices.push(slice.to_vec());
    }
    let mut s = Src(slice);
    while let Ok(b) = read_block(&mut s) {
        if blocks.len() < 24 && b.ulen <= 4096 {
            blocks.push((b.method, b.ulen, b.data.to_vec()));
        }
    }
}

fn extract_fixture_blocks(name: &str) -> (Vec<Vec<u8>>, Vec<BlockSample>) {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(name);
    let file = SeekBuf::open(&path).unwrap();
    let mut reader = noodles_cram::io::Reader::new(file);
    reader.read_header().unwrap();
    let mut container = noodles_cram::io::reader::Container::default();
    let (mut slices, mut blocks) = (Vec::new(), Vec::new());
    loop {
        reader.get_mut().start_capture();
        let len = reader.read_container(&mut container).unwrap();
        let raw = reader.get_mut().take_capture();
        if len == 0 {
            return (slices, blocks);
        }
        let body = &raw[raw.len() - len..];
        let marks = container.header().landmarks();
        for (i, &start) in marks.iter().enumerate() {
            let end = marks.get(i + 1).copied().unwrap_or(body.len());
            collect_slice_blocks(&body[start..end], &mut slices, &mut blocks);
        }
    }
}

fn random_bytes(rng: &mut RngStream, max_len: u64) -> Vec<u8> {
    let n = usize::try_from(rng.below(max_len)).unwrap();
    (0..n)
        .map(|_| u8::try_from(rng.below(256)).unwrap())
        .collect()
}

#[test]
fn deterministic_rngstream_tok3_fuzz_never_panics() {
    let mut rng = RngStream::new(0x544F_4B33, "W0_2_TOK3_FUZZ");
    let (_, blocks31) = extract_fixture_blocks("v31_small.cram");
    let tok_seeds: Vec<(usize, Vec<u8>)> = blocks31
        .into_iter()
        .filter(|(m, _, _)| *m == 8)
        .map(|(_, u, d)| (u, d))
        .collect();
    for iter in 0..800_usize {
        if !tok_seeds.is_empty() && iter % 2 == 0 {
            let (u, seed) = &tok_seeds[iter % tok_seeds.len()];
            let mut m = mutate_buf(&mut rng, seed, seed.len() + 32);
            let target = (*u).min(256);
            if m.len() >= 4 {
                m[..4].copy_from_slice(&u32::try_from(target).unwrap().to_le_bytes());
            }
            if let Ok(out) = crate::tok3::decode(&m, target) {
                assert_eq!(out.len(), target);
            }
        } else {
            let raw = random_bytes(&mut rng, 64);
            let ulen = usize::try_from(rng.below(65)).unwrap();
            if let Ok(out) = crate::tok3::decode(&raw, ulen) {
                assert_eq!(out.len(), ulen);
            }
        }
    }
}

#[test]
fn deterministic_rngstream_rans4x8_fuzz_never_panics() {
    let mut rng = RngStream::new(0x5234_5838, "W0_2_RANS4X8_FUZZ");
    let (_, blocks30) = extract_fixture_blocks("v30_small.cram");
    let r4_seeds: Vec<(usize, Vec<u8>)> = blocks30
        .into_iter()
        .filter(|(m, _, _)| *m == 4)
        .map(|(_, u, d)| (u, d))
        .collect();
    for iter in 0..800_usize {
        if !r4_seeds.is_empty() && iter % 2 == 0 {
            let (u, seed) = &r4_seeds[iter % r4_seeds.len()];
            let m = mutate_buf(&mut rng, seed, seed.len() + 32);
            if let Ok(out) = crate::rans4x8::decode(&m, *u) {
                assert_eq!(out.len(), *u);
            }
        } else {
            let raw = random_bytes(&mut rng, 64);
            let ulen = usize::try_from(rng.below(65)).unwrap();
            if let Ok(out) = crate::rans4x8::decode(&raw, ulen) {
                assert_eq!(out.len(), ulen);
            }
        }
    }
}

#[test]
fn deterministic_rngstream_cram_block_and_header_parsers_never_panic() {
    let mut rng = RngStream::new(0x4352_414D, "W0_2_CRAM_PARSER_FUZZ");
    let (slices31, _) = extract_fixture_blocks("v31_small.cram");
    let (slices30, _) = extract_fixture_blocks("v30_small.cram");
    let all_slices: Vec<&[u8]> = slices31
        .iter()
        .chain(&slices30)
        .map(Vec::as_slice)
        .collect();

    for iter in 0..600_usize {
        let buf = if !all_slices.is_empty() && iter % 3 == 0 {
            mutate_buf(&mut rng, all_slices[iter % all_slices.len()], 2048)
        } else {
            let n = usize::try_from(rng.below(128)).unwrap();
            (0..n)
                .map(|_| u8::try_from(rng.below(256)).unwrap())
                .collect()
        };
        let _ = read_block(&mut Src(&buf));
        let _ = decode_slice(&buf);
        let _ = check_container(&buf, &[0]);
        let _ = CompressionMap::parse(&buf);
        let _ = SliceHeader::parse(&buf);
    }
}
