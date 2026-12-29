//! Integration tests for `IndexedFasta` and concurrent `pread` slicing.

use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use rayon::prelude::*;
use tralala_io::IoError;
use tralala_io::fasta::IndexedFasta;

fn build_multi_contig_fasta(dir: &Path) -> Result<(PathBuf, Vec<u8>, Vec<u8>), IoError> {
    std::fs::create_dir_all(dir)?;
    let fa_path = dir.join("genome.with.dots.fa");
    let fai_path = dir.join("genome.with.dots.fa.fai");

    let mut chr18 = Vec::new();
    chr18.extend_from_slice(b"ACGTACGTACGTACGTACGT");
    chr18.extend_from_slice(
        b"cagcagcagcagcagcagcagcagcagcagCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGcagcagcagcagcagcagcagcagcagcag",
    );
    chr18.extend_from_slice(b"TGCAACGT");
    chr18.extend_from_slice(
        b"cggcggcggcggcggcggcggcggcggcggAGGcggcggcggcggcggcggcggcggcggcggcggcggcggcggcggcggcggcggcggcgg",
    );
    chr18.extend_from_slice(b"TTGCATGCATGCATGCATGC");

    let mut chr4 = Vec::new();
    chr4.extend_from_slice(b"ggccttaaggcc");
    chr4.extend_from_slice(&b"ctgtgctgtg".repeat(12));
    chr4.extend_from_slice(b"nnnacgtacgtnnn");

    let mut fa_file = File::create(&fa_path)?;
    fa_file.write_all(b">chr18\n")?;
    let chr18_offset = 7_u64;
    let mut cursor = chr18_offset;
    for line in chr18.chunks(50) {
        fa_file.write_all(line)?;
        fa_file.write_all(b"\r\n")?;
        cursor += (line.len() as u64) + 2;
    }
    fa_file.write_all(b">chr4\n")?;
    let chr4_offset = cursor + 6;
    for line in chr4.chunks(60) {
        fa_file.write_all(line)?;
        fa_file.write_all(b"\n")?;
    }

    let fai = format!(
        "chr18\t{}\t{chr18_offset}\t50\t52\nchr4\t{}\t{chr4_offset}\t60\t61\n",
        chr18.len(),
        chr4.len()
    );
    std::fs::write(&fai_path, fai)?;
    Ok((fa_path, chr18, chr4))
}

#[test]
fn concurrent_rayon_fetch_slice_normalizes_soft_masked_multiline_fasta() -> Result<(), IoError> {
    let dir = std::env::temp_dir().join(format!("tralala_fa_it1_{}", std::process::id()));
    let (fa_path, chr18, chr4) = build_multi_contig_fasta(&dir)?;
    let fasta = Arc::new(IndexedFasta::open(&fa_path)?);

    assert_eq!(fasta.contig_names(), &["chr18", "chr4"]);
    assert_eq!(fasta.contig_len("chr18"), Some(chr18.len() as u64));
    assert_eq!(fasta.contig_len("chr4"), Some(chr4.len() as u64));

    let expected_chr18: Vec<u8> = chr18
        .iter()
        .map(|&b| tralala_core::seq::normalize_base(b))
        .collect();
    let expected_chr4: Vec<u8> = chr4
        .iter()
        .map(|&b| tralala_core::seq::normalize_base(b))
        .collect();

    (0..200_usize).into_par_iter().for_each(|i| {
        let s = i % (expected_chr18.len() - 15);
        let e = (s + 37).min(expected_chr18.len());
        let got = fasta.fetch_slice("chr18", s as u64, e as u64).unwrap();
        assert_eq!(got, &expected_chr18[s..e]);

        let s4 = i % (expected_chr4.len() - 10);
        let e4 = (s4 + 29).min(expected_chr4.len());
        let got4 = fasta.fetch_slice("chr4", s4 as u64, e4 as u64).unwrap();
        assert_eq!(got4, &expected_chr4[s4..e4]);
    });

    let empty = fasta.fetch_slice("chr18", 50, 50)?;
    assert_eq!(empty, b"");
    let clamped = fasta.fetch_slice("chr4", (chr4.len() - 6) as u64, (chr4.len() + 200) as u64)?;
    assert_eq!(clamped, b"CGTNNN");
    assert!(fasta.fetch_slice("chr4", 30, 29).is_err());
    assert!(fasta.fetch_slice("chrUn", 0, 5).is_err());

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn stale_fai_offsets_and_lengths_running_into_headers_are_rejected() -> Result<(), IoError> {
    let dir = std::env::temp_dir().join(format!("tralala_fa_stale_{}", std::process::id()));
    std::fs::create_dir_all(&dir)?;
    let fa_path = dir.join("stale.fa");
    std::fs::write(
        &fa_path,
        b">chr1\nACGTACGTAC\nACGTACGTAC\n>chr2\nGGGGCCCC\n",
    )?;
    let fai_path = dir.join("stale.fa.fai");

    // chr1 offset shifted one line down: validated lazily on first query of chr1.
    std::fs::write(&fai_path, "chr1\t20\t17\t10\t11\nchr2\t8\t34\t8\t9\n")?;
    let fasta = IndexedFasta::open_with_fai(&fa_path, &fai_path)?;
    assert!(matches!(
        fasta.fetch_slice("chr1", 0, 1),
        Err(IoError::InvalidFasta(_))
    ));
    // Valid chr2 still succeeds when only chr1's offset is stale (lazy per-contig validation).
    assert_eq!(fasta.fetch_slice("chr2", 0, 8)?, b"GGGGCCCC");
    // chr1 offset in the middle of a sequence line.
    std::fs::write(&fai_path, "chr1\t20\t8\t10\t11\nchr2\t8\t34\t8\t9\n")?;
    let fasta = IndexedFasta::open_with_fai(&fa_path, &fai_path)?;
    assert!(matches!(
        fasta.fetch_slice("chr1", 0, 1),
        Err(IoError::InvalidFasta(_))
    ));

    // Valid offsets, but a stale chr1 length runs into the '>chr2' header line.
    std::fs::write(&fai_path, "chr1\t25\t6\t10\t11\nchr2\t8\t34\t8\t9\n")?;
    let fasta = IndexedFasta::open_with_fai(&fa_path, &fai_path)?;
    let res = fasta.fetch_slice("chr1", 0, 25);
    assert!(matches!(res, Err(IoError::InvalidFasta(_))), "{res:?}");
    assert_eq!(fasta.fetch_slice("chr1", 0, 12)?, b"ACGTACGTACAC");
    assert_eq!(fasta.fetch_slice("chr2", 0, 8)?, b"GGGGCCCC");
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}
