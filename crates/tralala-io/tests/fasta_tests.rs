//! Integration tests for `IndexedFasta`, concurrent `pread` slicing, and `scan_motif_sinks`.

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
fn scan_motif_sinks_discovers_pure_and_interrupted_tracts_across_contigs() -> Result<(), IoError> {
    let dir = std::env::temp_dir().join(format!("tralala_fa_it2_{}", std::process::id()));
    let (fa_path, _, _) = build_multi_contig_fasta(&dir)?;
    let fasta = IndexedFasta::open(&fa_path)?;

    let sinks =
        fasta.scan_motif_sinks(&[b"CTG".to_vec(), b"CGG".to_vec(), b"CACAG".to_vec()], 90)?;
    assert_eq!(sinks.len(), 3);

    assert_eq!(sinks[0].chrom, "chr18");
    assert_eq!(sinks[0].canonical_motif, b"AGC");
    assert_eq!((sinks[0].start0, sinks[0].end), (20, 110));
    assert_eq!(sinks[0].len_bp(), 90);
    assert!((sinks[0].purity - 1.0).abs() < 1e-9);

    assert_eq!(sinks[1].chrom, "chr18");
    assert_eq!(sinks[1].canonical_motif, b"CCG");
    assert_eq!((sinks[1].start0, sinks[1].end), (118, 211));
    assert!(sinks[1].purity >= 0.95);

    assert_eq!(sinks[2].chrom, "chr4");
    assert_eq!(sinks[2].canonical_motif, b"ACAGC");
    assert_eq!((sinks[2].start0, sinks[2].end), (12, 132));
    assert!((sinks[2].purity - 1.0).abs() < 1e-9);

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn scan_motif_sinks_handles_long_vntr_motifs_over_32bp() -> Result<(), IoError> {
    let dir = std::env::temp_dir().join(format!("tralala_fa_vntr_{}", std::process::id()));
    std::fs::create_dir_all(&dir)?;
    let fa_path = dir.join("vntr.fa");
    let fai_path = dir.join("vntr.fa.fai");

    let unit_40bp = b"ACGTACGTACGTTGCATGCATGCAACCCGGGTTTAAACGT";
    let mut seq = Vec::new();
    seq.extend_from_slice(b"TTTTTTTTTTGGGGGGGGGG"); // 20 bp flank
    for _ in 0..4 {
        seq.extend_from_slice(unit_40bp); // 160 bp 40-mer VNTR
    }
    seq.extend_from_slice(b"CCCCCCCCCCAAAAAAAAAA");

    let mut fa = File::create(&fa_path)?;
    fa.write_all(b">chr1\n")?;
    for line in seq.chunks(60) {
        fa.write_all(line)?;
        fa.write_all(b"\n")?;
    }
    std::fs::write(&fai_path, format!("chr1\t{}\t6\t60\t61\n", seq.len()))?;

    let fasta = IndexedFasta::open(&fa_path)?;
    let sinks = fasta.scan_motif_sinks(&[unit_40bp.to_vec()], 120)?;
    assert_eq!(sinks.len(), 1);
    assert_eq!((sinks[0].start0, sinks[0].end), (20, 180));
    assert!((sinks[0].purity - 1.0).abs() < 1e-9);

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}
