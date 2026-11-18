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
