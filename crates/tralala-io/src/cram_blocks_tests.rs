//! Differential tests: our rANS Nx16 and `tok3` decoders against `noodles`.

use std::io::Result;
use std::path::{Path, PathBuf};

use crate::cram::cram_io::SeekBuf;

/// rANS Nx16 flag bytes (and `tok3` as 0x100) of the blocks in slice `src`.
fn codec_flags(src: &[u8], seen: &mut std::collections::BTreeSet<u16>) -> Result<()> {
    let mut src = super::Src(src);
    while !src.0.is_empty() {
        let b = super::read_block(&mut src)?;
        match b.method {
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
        // Seen with `--nocapture`: CRAM 3.1 slices are ours, 3.0 ones fall back.
        std::io::Write::write_all(
            &mut std::io::stderr(),
            format!(
                "{}: {ours} ours, {fallback} fallback, codecs {seen:x?}\n",
                path.display()
            )
            .as_bytes(),
        )?;
        assert!(ours + fallback > 0, "{}", path.display());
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
