//! Shared fixture builders for the CLI integration tests.
#![allow(dead_code, reason = "each test binary uses a subset")]

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;

use tralala_core::rng::RngStream;
use tralala_io::IoError;
use tralala_io::bai::{BAI_DEPTH, BAI_MIN_SHIFT, BAI_PSEUDO_BIN, reg2bin};
use tralala_io::bam::{
    BamContig, BamRecord, CigarKind, CigarOp, encode_bam_header, encode_bam_record,
};
use tralala_io::bgzf::{BGZF_EOF_BLOCK, VirtualOffset, write_bgzf_block};

pub(crate) type TestResult = Result<(), Box<dyn std::error::Error>>;

pub(crate) fn make_flank(len: usize, seed: u64) -> Vec<u8> {
    let mut rng = RngStream::new(seed, "CLI_FLANK");
    let alphabet = *b"ACGT";
    (0..len)
        .map(|_| alphabet[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

pub(crate) fn write_ref_fasta(dir: &Path, contigs: &[(&str, &[u8])]) -> Result<PathBuf, IoError> {
    std::fs::create_dir_all(dir)?;
    let fa_path = dir.join("ref.fa");
    let mut fa = Vec::new();
    let mut fai = String::new();
    for &(name, seq) in contigs {
        fa.extend_from_slice(format!(">{name}\n").as_bytes());
        let off = fa.len() as u64;
        fa.extend_from_slice(seq);
        fa.push(b'\n');
        let n = seq.len() as u64;
        let _ = writeln!(fai, "{name}\t{n}\t{off}\t{n}\t{}", n + 1);
    }
    let mut fai_os = fa_path.as_os_str().to_os_string();
    fai_os.push(".fai");
    std::fs::write(&fa_path, fa)?;
    std::fs::write(PathBuf::from(fai_os), fai)?;
    Ok(fa_path)
}

pub(crate) fn write_single_contig_indexed_bam(
    bam_path: &Path,
    contig_name: &str,
    contig_len: u64,
    records: &[BamRecord],
) -> Result<(), IoError> {
    let contig = (contig_name, contig_len);
    write_sample_bam(bam_path, "BENCH_SAMPLE", contig, records)
}

/// An indexed `BAM` with one contig, whose `@RG SM` is `sample`.
pub(crate) fn write_sample_bam(
    bam_path: &Path,
    sample: &str,
    (contig_name, contig_len): (&str, u64),
    records: &[BamRecord],
) -> Result<(), IoError> {
    let contigs = vec![BamContig {
        name: contig_name.to_owned(),
        len: contig_len,
    }];
    let sam_hdr = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@RG\tID:1\tSM:{sample}\n@SQ\tSN:{contig_name}\tLN:{contig_len}\n"
    );
    let mut hdr_bytes = Vec::new();
    encode_bam_header(&mut hdr_bytes, &sam_hdr, &contigs)?;

    let mut sorted = records.to_vec();
    sorted.sort_by_key(|r| r.pos0);
    let mut rec_bytes = Vec::new();
    for r in &sorted {
        // `HP:C` from the record's `hp`, as a haplotagging tool writes it.
        let aux = r.hp.map(|h| vec![b'H', b'P', b'C', h]).unwrap_or_default();
        encode_bam_record(&mut rec_bytes, r, &aux)?;
    }

    let mut raw = Vec::new();
    let c0 = write_bgzf_block(&mut raw, &hdr_bytes)? as u64;
    let c1 = write_bgzf_block(&mut raw, &rec_bytes)? as u64;
    raw.extend_from_slice(&BGZF_EOF_BLOCK);
    std::fs::write(bam_path, &raw)?;
    write_single_contig_bai(bam_path, &sorted, c0, c0 + c1)
}

pub(crate) fn write_single_contig_bai(
    bam_path: &Path,
    sorted: &[BamRecord],
    off_beg: u64,
    off_end: u64,
) -> Result<(), IoError> {
    let beg = VirtualOffset::new(off_beg, 0);
    let end = VirtualOffset::new(off_end, 0);
    let min_p = u64::try_from(sorted.first().map_or(0, |r| r.pos0)).unwrap_or(0);
    let max_e = sorted
        .iter()
        .map(BamRecord::reference_end0)
        .max()
        .unwrap_or(150);
    let bin = reg2bin(min_p, max_e, BAI_MIN_SHIFT, BAI_DEPTH);

    let mut bai = Vec::new();
    bai.extend_from_slice(b"BAI\x01");
    bai.extend_from_slice(&1_i32.to_le_bytes());
    bai.extend_from_slice(&2_i32.to_le_bytes());
    bai.extend_from_slice(&bin.to_le_bytes());
    bai.extend_from_slice(&1_i32.to_le_bytes());
    bai.extend_from_slice(&beg.raw().to_le_bytes());
    bai.extend_from_slice(&end.raw().to_le_bytes());
    bai.extend_from_slice(&BAI_PSEUDO_BIN.to_le_bytes());
    bai.extend_from_slice(&2_i32.to_le_bytes());
    bai.extend_from_slice(&beg.raw().to_le_bytes());
    bai.extend_from_slice(&end.raw().to_le_bytes());
    bai.extend_from_slice(&(sorted.len() as u64).to_le_bytes());
    bai.extend_from_slice(&0_u64.to_le_bytes());
    let n_tiles = usize::try_from((max_e >> 14) + 1).unwrap_or(1);
    bai.extend_from_slice(&i32::try_from(n_tiles).unwrap_or(1).to_le_bytes());
    for _ in 0..n_tiles {
        bai.extend_from_slice(&beg.raw().to_le_bytes());
    }
    bai.extend_from_slice(&0_u64.to_le_bytes());

    let mut bai_os = bam_path.as_os_str().to_os_string();
    bai_os.push(".bai");
    std::fs::write(PathBuf::from(bai_os), &bai)?;
    Ok(())
}

pub(crate) fn append_bg_calibration_pairs(
    recs: &mut Vec<BamRecord>,
    chr4: &[u8],
    qname_prefix: &str,
) -> Result<(), IoError> {
    for i in 0..25_i32 {
        let p1 = 200 + i * 60;
        let p2 = p1 + 250;
        let p1_u = usize::try_from(p1).unwrap_or(0);
        let p2_u = usize::try_from(p2).unwrap_or(0);
        let qn = format!("{qname_prefix}:bg:{i}").into_bytes();
        recs.push(BamRecord {
            ref_id: 0,
            pos0: p1,
            mapq: 60,
            flag: 0x1 | 0x2 | 0x20 | 0x40,
            next_ref_id: 0,
            next_pos0: p2,
            tlen: 400,
            qname: qn.clone(),
            cigar: vec![CigarOp::new(CigarKind::Match, 150)?],
            seq: chr4[p1_u..p1_u + 150].to_vec(),
            qual: vec![36_u8; 150],
            ..BamRecord::default()
        });
        recs.push(BamRecord {
            ref_id: 0,
            pos0: p2,
            mapq: 60,
            flag: 0x1 | 0x2 | 0x10 | 0x80,
            next_ref_id: 0,
            next_pos0: p1,
            tlen: -400,
            qname: qn,
            cigar: vec![CigarOp::new(CigarKind::Match, 150)?],
            seq: chr4[p2_u..p2_u + 150].to_vec(),
            qual: vec![36_u8; 150],
            ..BamRecord::default()
        });
    }
    Ok(())
}

pub(crate) fn build_synthetic_chr4_and_reads(
    qname_prefix: &str,
) -> Result<(Vec<u8>, Vec<BamRecord>), IoError> {
    let f1 = make_flank(2_500, 10);
    let f2 = make_flank(4_000, 20);
    let f3 = make_flank(2_500, 30);
    let chr4 = [
        f1.as_slice(),
        &b"CAG".repeat(15),
        f2.as_slice(),
        &b"CTG".repeat(12),
        f3.as_slice(),
    ]
    .concat();

    let mut recs = Vec::new();
    append_bg_calibration_pairs(&mut recs, &chr4, qname_prefix)?;

    for (copy_tag, units) in [("h1", 15_usize), ("h2", 26_usize)] {
        let rep = b"CAG".repeat(units);
        let right_take = 150_usize.saturating_sub(30 + rep.len());
        let seq = [&f1[2_470..2_500], rep.as_slice(), &f2[..right_take]].concat();
        for k in 0..8 {
            recs.push(BamRecord {
                ref_id: 0,
                pos0: 2_470,
                mapq: 60,
                next_ref_id: -1,
                next_pos0: -1,
                qname: format!("{qname_prefix}:{copy_tag}:{k}").into_bytes(),
                cigar: vec![CigarOp::new(CigarKind::Match, 150)?],
                seq: seq.clone(),
                qual: vec![37_u8; 150],
                ..BamRecord::default()
            });
        }
    }

    for k in 0..14 {
        let rep = b"CTG".repeat(20);
        let seq = [&f2[3_970..4_000], rep.as_slice(), &f3[..60]].concat();
        recs.push(BamRecord {
            ref_id: 0,
            pos0: 6_515,
            mapq: 60,
            next_ref_id: -1,
            next_pos0: -1,
            qname: format!("{qname_prefix}:loc2:{k}").into_bytes(),
            cigar: vec![CigarOp::new(CigarKind::Match, 150)?],
            seq,
            qual: vec![37_u8; 150],
            ..BamRecord::default()
        });
    }
    Ok((chr4, recs))
}

pub(crate) fn run_cli_call_to_files(
    bin: &str,
    paths: (&Path, &Path, &Path),
    threads: &str,
    out_prefix: &Path,
) -> Result<(PathBuf, PathBuf, PathBuf), Box<dyn std::error::Error>> {
    run_cli_call_with(bin, paths, threads, out_prefix, (&[], None))
}

/// [`run_cli_call_to_files`] with extra `call` flags and an optional `SOURCE_DATE_EPOCH`.
pub(crate) fn run_cli_call_with(
    bin: &str,
    paths: (&Path, &Path, &Path),
    threads: &str,
    out_prefix: &Path,
    (extra, epoch): (&[&str], Option<&str>),
) -> Result<(PathBuf, PathBuf, PathBuf), Box<dyn std::error::Error>> {
    let (bam, fa, cat) = paths;
    let vcf = out_prefix.with_extension("vcf");
    let json = out_prefix.with_extension("json");
    let tsv = out_prefix.with_extension("tsv");
    let out = Command::new(bin)
        .args(["call", "-r"])
        .arg(bam)
        .arg("-f")
        .arg(fa)
        .arg("-c")
        .arg(cat)
        .args(["-t", threads, "-o"])
        .arg(&vcf)
        .arg("--json")
        .arg(&json)
        .arg("--tsv")
        .arg(&tsv)
        .args(extra)
        .env_remove("SOURCE_DATE_EPOCH")
        .envs(epoch.map(|e| ("SOURCE_DATE_EPOCH", e)))
        .output()?;
    assert!(
        out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(out.stderr, b"");
    Ok((vcf, json, tsv))
}

pub(crate) fn encode_unindexed_bam_bytes(
    contig_name: &str,
    contig_len: u64,
    records_in_stream_order: &[BamRecord],
) -> Result<Vec<u8>, IoError> {
    let contigs = vec![BamContig {
        name: contig_name.to_owned(),
        len: contig_len,
    }];
    let sam_hdr = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@RG\tID:1\tSM:STREAM_SAMPLE\n@SQ\tSN:{contig_name}\tLN:{contig_len}\n"
    );
    let mut hdr_bytes = Vec::new();
    encode_bam_header(&mut hdr_bytes, &sam_hdr, &contigs)?;
    let mut rec_bytes = Vec::new();
    for r in records_in_stream_order {
        encode_bam_record(&mut rec_bytes, r, &[])?;
    }
    let mut raw = Vec::new();
    let _ = write_bgzf_block(&mut raw, &hdr_bytes)?;
    let _ = write_bgzf_block(&mut raw, &rec_bytes)?;
    raw.extend_from_slice(&BGZF_EOF_BLOCK);
    Ok(raw)
}

pub(crate) fn build_expansion_stream_records(chr4: &[u8]) -> Result<Vec<BamRecord>, IoError> {
    let mut stream_recs = Vec::new();
    let irr_seq = b"CAG".repeat(50);
    for k in 0..8_i32 {
        stream_recs.push(BamRecord {
            ref_id: 0,
            pos0: 100 + k * 5,
            mapq: 0,
            flag: 0x1 | 0x40,
            next_ref_id: 0,
            next_pos0: 6_395,
            tlen: 0,
            qname: format!("pre_rescue:{k}").into_bytes(),
            cigar: vec![CigarOp::new(CigarKind::Match, 150)?],
            seq: irr_seq.clone(),
            qual: vec![37_u8; 150],
            ..BamRecord::default()
        });
    }
    append_bg_calibration_pairs(&mut stream_recs, chr4, "sbg")?;
    for k in 0..10 {
        stream_recs.push(BamRecord {
            ref_id: 0,
            pos0: 6_515,
            mapq: 60,
            next_ref_id: -1,
            next_pos0: -1,
            qname: format!("norm:{k}").into_bytes(),
            cigar: vec![CigarOp::new(CigarKind::Match, 150)?],
            seq: chr4[6_515..6_665].to_vec(),
            qual: vec![37_u8; 150],
            ..BamRecord::default()
        });
    }
    append_rescue_anchors_and_eof_mates(&mut stream_recs, chr4, &irr_seq)?;
    Ok(stream_recs)
}

pub(crate) fn append_rescue_anchors_and_eof_mates(
    stream_recs: &mut Vec<BamRecord>,
    chr4: &[u8],
    irr_seq: &[u8],
) -> Result<(), IoError> {
    for k in 0..8 {
        for (prefix, second_mate_unmapped) in [("pre_rescue", false), ("post_unplaced", true)] {
            stream_recs.push(BamRecord {
                ref_id: 0,
                pos0: 6_395,
                mapq: 60,
                flag: 0x1
                    | (if second_mate_unmapped {
                        0x8 | 0x40
                    } else {
                        0x80
                    }),
                next_ref_id: if second_mate_unmapped { -1 } else { 0 },
                next_pos0: if second_mate_unmapped { -1 } else { 100 },
                tlen: 0,
                qname: format!("{prefix}:{k}").into_bytes(),
                cigar: vec![CigarOp::new(CigarKind::Match, 150)?],
                seq: chr4[6_395..6_545].to_vec(),
                qual: vec![37_u8; 150],
                ..BamRecord::default()
            });
        }
    }
    for k in 0..8 {
        stream_recs.push(BamRecord {
            ref_id: -1,
            pos0: -1,
            mapq: 0,
            flag: 0x1 | 0x4 | 0x80,
            next_ref_id: 0,
            next_pos0: 6_395,
            tlen: 0,
            qname: format!("post_unplaced:{k}").into_bytes(),
            cigar: Vec::new(),
            seq: irr_seq.to_vec(),
            qual: vec![37_u8; 150],
            ..BamRecord::default()
        });
    }
    Ok(())
}

/// The `call --json` document without its run-specific `provenance` object.
pub(crate) fn json_body(bytes: &[u8]) -> Result<serde_json::Value, Box<dyn std::error::Error>> {
    let mut v: serde_json::Value = serde_json::from_slice(bytes)?;
    let prov = v.as_object_mut().and_then(|o| o.remove("provenance"));
    assert!(prov.is_some(), "call --json always writes provenance");
    Ok(v)
}

/// [`json_body`] of the file at `path`.
pub(crate) fn read_json_body(path: &Path) -> Result<serde_json::Value, Box<dyn std::error::Error>> {
    json_body(&std::fs::read(path)?)
}
