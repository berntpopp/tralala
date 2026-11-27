//! The `GC`-rich fragment fetch near sink tracts (ws-36, `harvest::frag_gc`).

use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use tralala_core::genotype::TechMode;
use tralala_core::genotype::tract_survival::SampleTractParams;
use tralala_io::IoError;
use tralala_io::bai::{BAI_DEPTH, BAI_MIN_SHIFT, BAI_PSEUDO_BIN, reg2bin};
use tralala_io::bam::{
    BamContig, BamRecord, CigarKind, CigarOp, encode_bam_header, encode_bam_record,
};
use tralala_io::bgzf::{BGZF_EOF_BLOCK, VirtualOffset, write_bgzf_block};
use tralala_io::fasta::IndexedFasta;
use tralala_io::harvest::SinkTract;
use tralala_io::harvest::frag_gc::sample_fragment_gc;

type TestResult = Result<(), Box<dyn std::error::Error>>;

/// 4 kb `AT`-rich contig with a 600 bp `GC` block at 1700 holding a `CCG` tract at 1990-2020.
fn contig() -> Vec<u8> {
    let mut seq = b"ACGTATTA".repeat(213)[..1_700].to_vec();
    seq.extend_from_slice(&b"GGCCGCGC".repeat(75));
    seq[1_990..2_020].copy_from_slice(&b"CCG".repeat(10));
    seq.extend(b"TAATACGT".repeat(213));
    seq
}

fn write_fasta(dir: &Path, seq: &[u8]) -> Result<PathBuf, IoError> {
    let path = dir.join("ref.fa");
    let mut fa = b">chr1\n".to_vec();
    fa.extend_from_slice(seq);
    fa.push(b'\n');
    std::fs::write(&path, fa)?;
    let n = seq.len();
    std::fs::write(
        dir.join("ref.fa.fai"),
        format!("chr1\t{n}\t6\t{n}\t{}\n", n + 1),
    )?;
    Ok(path)
}

/// One proper-pair leftmost mate per fragment `(start0, len, flag extra, mapq)`.
fn record((pos0, len, extra, mapq): (i32, i32, u16, u8)) -> Result<BamRecord, IoError> {
    Ok(BamRecord {
        ref_id: 0,
        pos0,
        mapq,
        flag: 0x1 | 0x2 | 0x20 | 0x40 | extra,
        next_ref_id: 0,
        next_pos0: pos0 + len - 20,
        tlen: len,
        qname: format!("f{pos0}_{len}_{extra}").into_bytes(),
        cigar: vec![CigarOp::new(CigarKind::Match, 20)?],
        seq: b"ACGT".repeat(5),
        qual: vec![30; 20],
        ..BamRecord::default()
    })
}

/// A coordinate-sorted single-contig `BAM` (`rg`: its `@RG` lines) with a one-chunk `BAI`.
fn write_bam(path: &Path, len: u64, recs: &[BamRecord], rg: &str) -> Result<(), IoError> {
    let contigs = [BamContig {
        name: "chr1".to_owned(),
        len,
    }];
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    let _ = writeln!(sam, "@SQ\tSN:chr1\tLN:{len}");
    sam.push_str(rg);
    let mut hdr = Vec::new();
    encode_bam_header(&mut hdr, &sam, &contigs)?;
    let mut raw = Vec::new();
    let beg = write_bgzf_block(&mut raw, &hdr)? as u64;
    for chunk in recs.chunks(200) {
        let mut b = Vec::new();
        for r in chunk {
            encode_bam_record(&mut b, r, &[])?;
        }
        write_bgzf_block(&mut raw, &b)?;
    }
    let end = raw.len() as u64;
    raw.extend_from_slice(&BGZF_EOF_BLOCK);
    std::fs::write(path, &raw)?;
    let (b, e) = (
        VirtualOffset::new(beg, 0).raw(),
        VirtualOffset::new(end, 0).raw(),
    );
    let mut bai = b"BAI\x01".to_vec();
    bai.extend_from_slice(&1_i32.to_le_bytes());
    bai.extend_from_slice(&2_i32.to_le_bytes());
    bai.extend_from_slice(&reg2bin(0, len, BAI_MIN_SHIFT, BAI_DEPTH).to_le_bytes());
    bai.extend_from_slice(&1_i32.to_le_bytes());
    bai.extend_from_slice(&b.to_le_bytes());
    bai.extend_from_slice(&e.to_le_bytes());
    bai.extend_from_slice(&BAI_PSEUDO_BIN.to_le_bytes());
    bai.extend_from_slice(&2_i32.to_le_bytes());
    bai.extend_from_slice(&b.to_le_bytes());
    bai.extend_from_slice(&e.to_le_bytes());
    bai.extend_from_slice(&(recs.len() as u64).to_le_bytes());
    bai.extend_from_slice(&0_u64.to_le_bytes());
    let tiles = (len >> 14) + 1;
    bai.extend_from_slice(&i32::try_from(tiles).unwrap_or(1).to_le_bytes());
    for _ in 0..tiles {
        bai.extend_from_slice(&b.to_le_bytes());
    }
    bai.extend_from_slice(&0_u64.to_le_bytes());
    std::fs::write(PathBuf::from(format!("{}.bai", path.display())), bai)?;
    Ok(())
}

/// A fragment at every third start of 250 and 350 bp, plus duplicates and low-`MAPQ` copies the
/// tally must skip: an unbiased library measures survival ~1 over the sink's window.
#[test]
fn unbiased_library_keeps_gc_rich_fragments() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_frag_gc_{}", std::process::id()));
    std::fs::create_dir_all(&dir)?;
    let seq = contig();
    let fa = write_fasta(&dir, &seq)?;
    let mut frags = Vec::new();
    for pos0 in (900_i32..3_000).step_by(3) {
        for len in [250, 350] {
            frags.push(record((pos0, len, 0, 60))?);
        }
        frags.push(record((pos0, 300, 0x400, 60))?);
        frags.push(record((pos0, 300, 0, 5))?);
    }
    let bam = dir.join("lib.bam");
    write_bam(&bam, seq.len() as u64, &frags, "")?;
    let fasta = IndexedFasta::open(&fa)?;
    let tract = |start0: u64| SinkTract {
        chrom: "chr1".to_owned(),
        start0,
        end: start0 + 30,
        motif: b"CCG".to_vec(),
        long_read: false,
    };
    // A tract past the contig's end (another assembly's coordinates) has no window, no error.
    let sinks = [tract(1_990), tract(574_175)];
    let p = SampleTractParams::default();
    let cfg = (&p, 1 << 20, 1 << 16);
    let got = sample_fragment_gc(
        (std::slice::from_ref(&bam), &fa),
        TechMode::Auto,
        &fasta,
        &sinks,
        cfg,
    );
    let _ = std::fs::remove_dir_all(&dir);
    let t = got?.ok_or("indexed BAM gives a tally")?;
    let fit = t.fit(&p);
    assert_eq!(t.windows, 1, "{fit:?}");
    assert!(fit.information > 20.0, "{fit:?}");
    let s = fit.top;
    let seen = fit;
    assert!((s - 1.0).abs() < 0.15, "unbiased library: {s} {seen:?}");
    Ok(())
}

/// A long-read input (its header's platform, unless `--tech` overrides it) has no tally: the
/// harvest routes no in-repeat pairs to its short-read sinks.
#[test]
fn long_read_input_has_no_tally() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_frag_gc_lr_{}", std::process::id()));
    std::fs::create_dir_all(&dir)?;
    let seq = contig();
    let fa = write_fasta(&dir, &seq)?;
    let frags: Vec<BamRecord> = (900_i32..3_000)
        .step_by(7)
        .map(|pos0| record((pos0, 300, 0, 60)))
        .collect::<Result<_, _>>()?;
    let bam = dir.join("ont.bam");
    write_bam(&bam, seq.len() as u64, &frags, "@RG\tID:a\tPL:ONT\n")?;
    let fasta = IndexedFasta::open(&fa)?;
    let sinks = [SinkTract {
        chrom: "chr1".to_owned(),
        start0: 1_990,
        end: 2_020,
        motif: b"CCG".to_vec(),
        long_read: false,
    }];
    let p = SampleTractParams::default();
    let cfg = (&p, 1 << 20, 1 << 16);
    let auto = sample_fragment_gc(
        (std::slice::from_ref(&bam), &fa),
        TechMode::Auto,
        &fasta,
        &sinks,
        cfg,
    );
    let forced = sample_fragment_gc(
        (std::slice::from_ref(&bam), &fa),
        TechMode::ShortRead,
        &fasta,
        &sinks,
        cfg,
    );
    let _ = std::fs::remove_dir_all(&dir);
    assert!(auto?.is_none());
    assert!(forced?.is_some_and(|t| t.windows == 1));
    Ok(())
}
