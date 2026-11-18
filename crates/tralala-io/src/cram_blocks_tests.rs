//! Differential tests: our rANS 4x8, rANS Nx16 and `tok3` decoders against `noodles`.

use std::io::Result;
use std::path::{Path, PathBuf};

use crate::cram::cram_io::SeekBuf;

/// rANS Nx16 flag bytes (`tok3` as 0x100, rANS 4x8 as 0x300 + order) of the blocks in `src`.
fn codec_flags(src: &[u8], seen: &mut std::collections::BTreeSet<u16>) -> Result<()> {
    let mut src = super::Src(src);
    while !src.0.is_empty() {
        let b = super::read_block(&mut src)?;
        match b.method {
            4 => seen.extend(b.data.first().map(|&o| 0x300 + u16::from(o))),
            5 => seen.extend(b.data.first().map(|&f| u16::from(f))),
            8 => _ = seen.insert(0x100),
            m => _ = seen.insert(0x200 + u16::from(m)),
        }
    }
    Ok(())
}

/// Local `CRAM` sets (absent on other machines: the test then checks nothing).
fn local_crams() -> Vec<PathBuf> {
    let dir = std::env::var_os("HOME").map(|h| PathBuf::from(h).join("work/tmp/ws-5z/real"));
    let mut v: Vec<PathBuf> = dir
        .and_then(|d| std::fs::read_dir(d).ok())
        .into_iter()
        .flatten()
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.extension().is_some_and(|e| e == "cram"))
        .collect();
    v.sort();
    v
}

/// Every slice we decode equals `noodles`' decode; returns `(ours, fallback)` slice counts.
fn compare_file(path: &Path, seen: &mut std::collections::BTreeSet<u16>) -> Result<(usize, usize)> {
    let file = SeekBuf::open(path).map_err(std::io::Error::other)?;
    let mut reader = noodles_cram::io::Reader::new(file);
    reader.read_header()?;
    let mut container = noodles_cram::io::reader::Container::default();
    let (mut ours, mut fallback) = (0, 0);
    loop {
        reader.get_mut().start_capture();
        let len = reader.read_container(&mut container)?;
        let raw = reader.get_mut().take_capture();
        if len == 0 {
            return Ok((ours, fallback));
        }
        let body = &raw[raw.len() - len..];
        let marks = container.header().landmarks();
        for (i, slice) in container.slices().enumerate() {
            let want = slice?.decode_blocks()?;
            let end = marks.get(i + 1).copied().unwrap_or(body.len());
            codec_flags(&body[marks[i]..end], seen)?;
            match super::decode_slice(&body[marks[i]..end])? {
                Some(got) => {
                    assert_eq!(got, want, "{} slice {i}", path.display());
                    ours += 1;
                }
                None => fallback += 1,
            }
        }
    }
}

#[test]
fn slice_blocks_are_byte_identical_to_noodles_on_local_crams() -> Result<()> {
    for path in local_crams() {
        let mut seen = std::collections::BTreeSet::new();
        let (ours, fallback) = compare_file(&path, &mut seen)?;
        // Seen with `--nocapture`: every 3.0 and 3.1 slice is ours.
        std::io::Write::write_all(
            &mut std::io::stderr(),
            format!(
                "{}: {ours} ours, {fallback} fallback, codecs {seen:x?}\n",
                path.display()
            )
            .as_bytes(),
        )?;
        assert!(ours > 0 && fallback == 0, "{}", path.display());
    }
    Ok(())
}

#[test]
fn committed_cram31_fixture_matches_noodles_and_exercises_order0_order1_and_tok3() -> Result<()> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/v31_small.cram");
    let mut seen = std::collections::BTreeSet::new();
    let (ours, fallback) = compare_file(&path, &mut seen)?;
    assert!(
        ours > 0 && fallback == 0,
        "{ours} ours, {fallback} fallback"
    );
    assert!(
        seen.iter().any(|&f| f < 0x100 && f & 1 == 0),
        "order 0: {seen:x?}"
    );
    assert!(
        seen.iter().any(|&f| f < 0x100 && f & 1 == 1),
        "order 1: {seen:x?}"
    );
    assert!(seen.contains(&0x100), "tok3: {seen:x?}");
    Ok(())
}

#[test]
fn committed_cram30_fixture_matches_noodles_with_rans4x8_order0_and_order1() -> Result<()> {
    // `samtools view -O cram,version=3.0 v31_small.cram`
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/v30_small.cram");
    let mut seen = std::collections::BTreeSet::new();
    let (ours, fallback) = compare_file(&path, &mut seen)?;
    assert!(
        ours > 0 && fallback == 0,
        "{ours} ours, {fallback} fallback"
    );
    assert!(seen.contains(&0x300), "order 0: {seen:x?}");
    assert!(seen.contains(&0x301), "order 1: {seen:x?}");
    Ok(())
}

/// A rANS 4x8 stream: order, both sizes, `body` and four states of `2^23`.
fn rans4x8(order: u8, ulen: u32, body: &[u8]) -> Vec<u8> {
    let comp = u32::try_from(body.len() + 16).unwrap_or(0);
    let mut v = vec![order];
    v.extend(comp.to_le_bytes());
    v.extend(ulen.to_le_bytes());
    v.extend(body);
    v.extend((1_u32 << 23).to_le_bytes().repeat(4));
    v
}

#[test]
fn hand_made_rans4x8_streams_decode() -> Result<()> {
    // Order 0, {A: 4096}: a state of 2^23 decodes A forever.
    let o0 = rans4x8(0, 10, &[b'A', 0x90, 0, 0]);
    assert_eq!(crate::rans4x8::decode(&o0, 10)?, vec![b'A'; 10]);
    // Order 1, contexts 0 and A, each {A: 4096}.
    let o1 = rans4x8(1, 10, &[0, b'A', 0x90, 0, 0, b'A', b'A', 0x90, 0, 0, 0]);
    assert_eq!(crate::rans4x8::decode(&o1, 10)?, vec![b'A'; 10]);
    // A 4095 total (older encoders) maps the last slot to the last symbol.
    let mut o0 = rans4x8(0, 4, &[b'A', 0x8f, 0xff, 0]);
    let n = o0.len() - 16;
    o0[n..].copy_from_slice(&((1_u32 << 23) + 0xfff).to_le_bytes().repeat(4));
    assert_eq!(crate::rans4x8::decode(&o0, 4)?, vec![b'A'; 4]);
    Ok(())
}

#[test]
fn crafted_rans4x8_input_is_an_error_not_a_panic() {
    let dec = |v: &[u8], n| crate::rans4x8::decode(v, n).is_err();
    let ok = rans4x8(0, 10, &[b'A', 0x90, 0, 0]);
    assert!(dec(&ok, 9), "header length must equal the block's");
    assert!(dec(&ok[..ok.len() - 1], 10), "truncated states");
    let mut order2 = ok.clone();
    order2[0] = 2;
    assert!(dec(&order2, 10), "unknown order");
    assert!(
        dec(&rans4x8(0, 4, &[b'A', 0x90, 1, 0]), 4),
        "total above 4096"
    );
    assert!(
        dec(&rans4x8(0, 4, &[b'A', 0x8f, 0xfe, 0]), 4),
        "total below 4095"
    );
    assert!(
        dec(&rans4x8(0, 4, &[b'A', 0x88, 0, b'A', 0x88, 0, 0]), 4),
        "duplicate symbol"
    );
    assert!(
        dec(&rans4x8(0, 4, &[b'A', 0xff, 0xff, 0]), 4),
        "frequency above 4096"
    );
    // Order 1 with no table for context A.
    assert!(
        dec(&rans4x8(1, 8, &[0, b'A', 0x90, 0, 0, 0]), 8),
        "missing context"
    );
    let mut huge = ok.clone();
    huge[5..9].copy_from_slice(&u32::MAX.to_le_bytes());
    assert!(dec(&huge, usize::MAX), "huge length");
    assert!(
        dec(&[0, 0xff, 0xff, 0xff, 0xff, 10, 0, 0, 0], 10),
        "compressed size past the end"
    );
    let b = super::Block {
        method: 4,
        content_type: 4,
        content_id: 0,
        ulen: 9,
        data: &ok,
    };
    assert!(super::decode_block(&b).is_err());
}

#[test]
fn hand_made_stripe_and_n32_streams_decode() -> Result<()> {
    // STRIPE (8), length 5, two lanes, each CAT | NoSize (0x30): "ace" and "bd".
    let stripe = [8, 5, 2, 4, 3, 0x30, b'a', b'c', b'e', 0x30, b'b', b'd'];
    assert_eq!(crate::rans_nx16::decode(&stripe, 0)?, b"abcde");
    // N32 order 0 (4 | NoSize), alphabet {A}, freq 4096: a state of 2^15 decodes A forever.
    let mut n32 = vec![0x14, b'A', 0, 0xa0, 0x00];
    for _ in 0..32 {
        n32.extend_from_slice(&0x8000_u32.to_le_bytes());
    }
    assert_eq!(crate::rans_nx16::decode(&n32, 40)?, vec![b'A'; 40]);
    Ok(())
}

#[test]
fn crafted_tables_and_length_mismatches_are_errors_not_panics() {
    // Order 0, alphabet {1, 2, 3}, freqs 2^31, 2^31, 4096 (a u32 sum wraps to 4096).
    let mut wrap = vec![0x10, 1, 2, 1, 0];
    wrap.extend([0x88, 0x80, 0x80, 0x80, 0x00]);
    wrap.extend([0x88, 0x80, 0x80, 0x80, 0x00]);
    wrap.extend([0xa0, 0x00]);
    wrap.extend([0; 16]);
    assert!(crate::rans_nx16::decode(&wrap, 4).is_err());
    // Order 0, alphabet {1}, freq 0: an empty model decodes nothing.
    let mut empty = vec![0x10, 1, 0, 0];
    empty.extend([0, 0x80, 0, 0].repeat(4));
    assert!(crate::rans_nx16::decode(&empty, 4).is_err());
    // tok3: the header length must equal the block's, and names cannot outnumber bytes.
    let mut tok = 4_u32.to_le_bytes().to_vec();
    tok.extend(u32::MAX.to_le_bytes());
    tok.push(0);
    assert!(crate::tok3::decode(&tok, 4).is_err());
    assert!(crate::tok3::decode(&tok, 5).is_err());
    // A block decoding to a length other than its header's is an error (noodles then decodes).
    let ace = [0x20, 3, b'a', b'c', b'e'];
    let b = super::Block {
        method: 5,
        content_type: 4,
        content_id: 0,
        ulen: 4,
        data: &ace,
    };
    assert!(super::decode_block(&b).is_err());
}
