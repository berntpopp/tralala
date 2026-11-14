//! `samtools` binary interoperability (`.bam`, `.bai`, `.csi`, `.fai`) and streaming `FASTQ` tests.

use std::fs::File;
use std::io::Write;
use std::path::Path;
use std::process::Command;

use flate2::Compression;
use flate2::write::GzEncoder;
use tralala_io::IoError;
use tralala_io::bam::{
    BamContig, BamIndexedReader, BamRecord, CigarKind, CigarOp, encode_bam_header,
    encode_bam_record,
};
use tralala_io::bgzf::{DEFAULT_BGZF_WRITE_CHUNK, write_bgzf_stream};
use tralala_io::fasta::IndexedFasta;
use tralala_io::fastq::{FastqReader, KmerBaitFilter, PairedFastqReader};

fn has_samtools() -> bool {
    Command::new("samtools")
        .arg("--version")
        .output()
        .is_ok_and(|o| o.status.success())
}

fn append_chr4_anchor_and_mate(raw_bam: &mut Vec<u8>) -> Result<(), IoError> {
    let anchor = BamRecord {
        ref_id: 0,
        pos0: 100_000,
        mapq: 60,
        flag: 0x1 | 0x8 | 0x40,
        next_ref_id: 0,
        next_pos0: 100_000,
        tlen: 0,
        qname: b"LH001:42:FC1:1:2101:9000:8000".to_vec(),
        cigar: vec![CigarOp::new(CigarKind::Match, 150)?],
        seq: b"ACGTTG".repeat(25),
        qual: vec![36_u8; 150],
        ..BamRecord::default()
    };
    encode_bam_record(raw_bam, &anchor, b"RGZrg0\0")?;

    let placed_mate = BamRecord {
        ref_id: 0,
        pos0: 100_000,
        mapq: 0,
        flag: 0x1 | 0x4 | 0x80,
        next_ref_id: 0,
        next_pos0: 100_000,
        tlen: 0,
        qname: b"LH001:42:FC1:1:2101:9000:8000".to_vec(),
        cigar: Vec::new(),
        seq: b"CAGCAG".repeat(25),
        qual: vec![36_u8; 150],
        ..BamRecord::default()
    };
    encode_bam_record(raw_bam, &placed_mate, b"RGZrg0\0")
}

fn append_chr18_long_and_unplaced(raw_bam: &mut Vec<u8>) -> Result<(), IoError> {
    let mut long_cigar = Vec::with_capacity(70_000);
    for i in 0..70_000_u32 {
        long_cigar.push(CigarOp::new(
            CigarKind::Match,
            if i < 10_000 { 3 } else { 2 },
        )?);
    }
    let mut long_aux = Vec::new();
    long_aux.extend_from_slice(b"RGZrg0\0HPC\x01rqf");
    long_aux.extend_from_slice(&0.998_f32.to_le_bytes());
    long_aux.extend_from_slice(b"MMZC+m?,0,0;\0MLBC");
    long_aux.extend_from_slice(&2_u32.to_le_bytes());
    long_aux.extend_from_slice(&[255_u8, 0_u8]);

    let long_rec = BamRecord {
        ref_id: 1,
        pos0: 500_000,
        mapq: 60,
        flag: 0,
        next_ref_id: -1,
        next_pos0: -1,
        tlen: 0,
        qname: b"hifi_150kb_cg_overflow".to_vec(),
        cigar: long_cigar,
        seq: b"CGCGAATTCGCG".repeat(12_500),
        qual: vec![40_u8; 150_000],
        ..BamRecord::default()
    };
    encode_bam_record(raw_bam, &long_rec, &long_aux)?;

    for mate_flag in [0x40_u16, 0x80_u16] {
        let unp = BamRecord {
            ref_id: -1,
            pos0: -1,
            mapq: 0,
            flag: 0x1 | 0x4 | 0x8 | mate_flag,
            next_ref_id: -1,
            next_pos0: -1,
            tlen: 0,
            qname: b"unplaced_pair_tail".to_vec(),
            cigar: Vec::new(),
            seq: b"CAGCAG".repeat(25),
            qual: vec![34_u8; 150],
            ..BamRecord::default()
        };
        encode_bam_record(raw_bam, &unp, b"RGZrg0\0")?;
    }
    Ok(())
}

fn build_interop_bam(bam_path: &Path) -> Result<(), IoError> {
    let contigs = vec![
        BamContig {
            name: "chr4".to_owned(),
            len: 10_000_000,
        },
        BamContig {
            name: "chr18".to_owned(),
            len: 10_000_000,
        },
    ];
    let sam_hdr = concat!(
        "@HD\tVN:1.6\tSO:coordinate\n",
        "@SQ\tSN:chr4\tLN:10000000\n",
        "@SQ\tSN:chr18\tLN:10000000\n",
        "@RG\tID:rg0\tSM:HG002\n",
    );
    let mut raw_bam = Vec::new();
    encode_bam_header(&mut raw_bam, sam_hdr, &contigs)?;
    append_chr4_anchor_and_mate(&mut raw_bam)?;
    append_chr18_long_and_unplaced(&mut raw_bam)?;

    let mut file = File::create(bam_path)?;
    write_bgzf_stream(&mut file, &raw_bam, DEFAULT_BGZF_WRITE_CHUNK)
}

fn assert_indexed_queries(bam_path: &Path, idx_path: &Path) -> Result<(), IoError> {
    let mut reader = BamIndexedReader::open_with_index(bam_path, idx_path)?;
    assert_eq!(reader.header().sample_name(), Some("HG002"));

    let chr4_hits = reader.fetch_region("chr4", 100_000, 100_010)?;
    assert_eq!(chr4_hits.len(), 2);
    assert!(chr4_hits.iter().any(BamRecord::is_unmapped));

    let chr18_hits = reader.fetch_region("chr18", 550_000, 550_100)?;
    assert_eq!(chr18_hits.len(), 1);
    assert_eq!(chr18_hits[0].cigar.len(), 70_000);
    assert_eq!(chr18_hits[0].hp, Some(1));
    assert!((chr18_hits[0].rq.unwrap_or(0.0) - 0.998).abs() < 1e-6);
    assert!((chr18_hits[0].mean_cpg_methylation.unwrap_or(0.0) - 0.5).abs() < 1e-5);

    let unplaced = reader.fetch_unplaced()?;
    assert_eq!(unplaced.len(), 2);
    assert_eq!(unplaced[0].qname, b"unplaced_pair_tail");
    Ok(())
}

#[test]
fn samtools_bai_csi_and_faidx_interoperate_with_tralala_io() -> Result<(), IoError> {
    if !has_samtools() {
        return Ok(());
    }
    let dir = std::env::temp_dir().join(format!("tralala_samtools_it_{}", std::process::id()));
    std::fs::create_dir_all(&dir)?;

    let bam_path = dir.join("interop.bam");
    build_interop_bam(&bam_path)?;

    let view_out = Command::new("samtools")
        .args(["view", "-c"])
        .arg(&bam_path)
        .output()?;
    assert!(view_out.status.success());
    assert_eq!(String::from_utf8_lossy(&view_out.stdout).trim(), "5");

    let bai_path = dir.join("interop.bam.bai");
    let csi_path = dir.join("interop.bam.csi");
    assert!(
        Command::new("samtools")
            .arg("index")
            .arg(&bam_path)
            .arg(&bai_path)
            .status()?
            .success()
    );
    assert!(
        Command::new("samtools")
            .args(["index", "-c"])
            .arg(&bam_path)
            .arg(&csi_path)
            .status()?
            .success()
    );

    assert_indexed_queries(&bam_path, &bai_path)?;
    assert_indexed_queries(&bam_path, &csi_path)?;

    let fa_path = dir.join("mini.fa");
    std::fs::write(
        &fa_path,
        b">chr18\nacgtacgtacgtcagcagcagcagcagcagcagcagcagcagcagcagcag\nttgcatgcatgc\n",
    )?;
    assert!(
        Command::new("samtools")
            .arg("faidx")
            .arg(&fa_path)
            .status()?
            .success()
    );
    let fasta = IndexedFasta::open(&fa_path)?;
    assert_eq!(fasta.fetch_slice("chr18", 10, 21)?, b"GTCAGCAGCAG");

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn paired_and_single_fastq_disk_files_handle_multimember_gz_and_errors() -> Result<(), IoError> {
    let dir = std::env::temp_dir().join(format!("tralala_fq_it_{}", std::process::id()));
    std::fs::create_dir_all(&dir)?;
    let r1_path = dir.join("reads_R1.fq.gz");
    let r2_path = dir.join("reads_R2.fq.gz");

    let mut f1 = File::create(&r1_path)?;
    let mut f2 = File::create(&r2_path)?;
    for idx in 0..50_u32 {
        let mut g1 = GzEncoder::new(Vec::new(), Compression::fast());
        let mut g2 = GzEncoder::new(Vec::new(), Compression::fast());
        let (s1, s2) = if idx == 37 {
            (
                "ACGTACGTACGTACGTACGTACGTACGTAC",
                "cagcagcagcagcagcagcagcagcagcag",
            )
        } else {
            (
                "GGGGCCCCAAAATTTTGGGGCCCCAAAATT",
                "TTTTAAAACCCCGGGGTTTTAAAACCCCGG",
            )
        };
        write!(g1, "@pair_{idx}/1 comment\n{s1}\n+\n{}\n", "I".repeat(30))?;
        write!(g2, "@pair_{idx}/2 comment\n{s2}\n+\n{}\n", "I".repeat(30))?;
        f1.write_all(&g1.finish()?)?;
        f2.write_all(&g2.finish()?)?;
    }
    drop((f1, f2));

    let bait = KmerBaitFilter::from_sequences(15, &[b"CAGCAGCAGCAGCAGCAG"])?;
    assert!(bait.num_kmers() > 0);
    let mut paired = PairedFastqReader::open(&r1_path, &r2_path)?;
    let hits = paired.bait_pairs(|v1, v2| bait.matches(v1.seq) || bait.matches(v2.seq))?;
    assert_eq!(hits.len(), 1);
    assert_eq!(hits[0].0.qname, b"pair_37");
    assert_eq!(hits[0].1.seq, b"CAGCAGCAGCAGCAGCAGCAGCAGCAGCAG");

    let bad1 = dir.join("bad1.fq");
    let bad2 = dir.join("bad2.fq");
    std::fs::write(&bad1, b"@readA/1\nACGT\n+\nIIII\n")?;
    std::fs::write(&bad2, b"@readB/2\nACGT\n+\nIIII\n")?;
    let mut bad_paired = PairedFastqReader::open(&bad1, &bad2)?;
    assert!(bad_paired.next_pair().is_err());

    let single_hits = FastqReader::open(&r2_path)?.bait_records(|v| bait.matches(v.seq))?;
    assert_eq!(single_hits.len(), 1);
    assert_eq!(single_hits[0].qname, b"pair_37");

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn gzipped_fasta_is_rejected_and_imperfect_satellite_sink_scan_is_fast() -> Result<(), IoError> {
    let dir = std::env::temp_dir().join(format!("tralala_fa_gz_it_{}", std::process::id()));
    std::fs::create_dir_all(&dir)?;

    // 1) Gzipped/bgzipped FASTA starting with [0x1f, 0x8b] must fail cleanly in open_with_fai
    let gz_fa_path = dir.join("ref.fa.gz");
    let fai_path = dir.join("ref.fa.gz.fai");
    let mut gz = GzEncoder::new(Vec::new(), Compression::fast());
    gz.write_all(b">chr1\nACGTACGT\n")?;
    std::fs::write(&gz_fa_path, gz.finish()?)?;
    std::fs::write(&fai_path, b"chr1\t8\t6\t8\t9\n")?;

    let err = IndexedFasta::open_with_fai(&gz_fa_path, &fai_path)
        .expect_err("bgzipped/gzipped FASTA must be rejected");
    assert!(
        err.to_string()
            .contains("bgzipped/gzipped FASTA is not directly indexable without .gzi"),
        "unexpected error: {err}"
    );

    // 2) 62 kb imperfect satellite array (2,000 runs of 30 bp CAG + 1 bp T interruption)
    let sat_fa = dir.join("satellite.fa");
    let sat_fai = dir.join("satellite.fa.fai");
    let seq = "CAGCAGCAGCAGCAGCAGCAGCAGCAGCAGT".repeat(2_000);
    std::fs::write(&sat_fa, format!(">chrSat\n{seq}\n"))?;
    std::fs::write(
        &sat_fai,
        format!(
            "chrSat\t{}\t8\t{}\t{}\n",
            seq.len(),
            seq.len(),
            seq.len() + 1
        ),
    )?;

    let fasta = IndexedFasta::open_with_fai(&sat_fa, &sat_fai)?;
    let t0 = std::time::Instant::now();
    let sinks = fasta.scan_motif_sinks(&[b"AGC".to_vec(), b"AGCAGC".to_vec()], 60)?;
    let elapsed = t0.elapsed();
    assert_eq!(sinks.len(), 1);
    assert_eq!(sinks[0].canonical_motif, b"AGC");
    assert_eq!(sinks[0].start0, 0);
    assert_eq!(sinks[0].end, (seq.len() - 1) as u64);
    assert!(
        elapsed.as_millis() < 500,
        "expected linear lazy scan < 500ms, took {elapsed:?}"
    );

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}
