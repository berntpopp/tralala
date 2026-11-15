//! End-to-end binary integration tests for `tralala call`, `profile`, and `validate-catalog`.

use std::fmt::Write as _;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use tralala_core::rng::RngStream;
use tralala_io::IoError;
use tralala_io::bai::{BAI_DEPTH, BAI_MIN_SHIFT, BAI_PSEUDO_BIN, reg2bin};
use tralala_io::bam::{
    BamContig, BamRecord, CigarKind, CigarOp, encode_bam_header, encode_bam_record,
};
use tralala_io::bgzf::{BGZF_EOF_BLOCK, VirtualOffset, write_bgzf_block};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn make_flank(len: usize, seed: u64) -> Vec<u8> {
    let mut rng = RngStream::new(seed, "CLI_FLANK");
    let alphabet = *b"ACGT";
    (0..len)
        .map(|_| alphabet[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

fn write_ref_fasta(dir: &Path, contigs: &[(&str, &[u8])]) -> Result<PathBuf, IoError> {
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

fn write_single_contig_indexed_bam(
    bam_path: &Path,
    contig_name: &str,
    contig_len: u64,
    records: &[BamRecord],
) -> Result<(), IoError> {
    let contigs = vec![BamContig {
        name: contig_name.to_owned(),
        len: contig_len,
    }];
    let sam_hdr = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@RG\tID:1\tSM:BENCH_SAMPLE\n@SQ\tSN:{contig_name}\tLN:{contig_len}\n"
    );
    let mut hdr_bytes = Vec::new();
    encode_bam_header(&mut hdr_bytes, &sam_hdr, &contigs)?;

    let mut sorted = records.to_vec();
    sorted.sort_by_key(|r| r.pos0);
    let mut rec_bytes = Vec::new();
    for r in &sorted {
        encode_bam_record(&mut rec_bytes, r, &[])?;
    }

    let mut raw = Vec::new();
    let c0 = write_bgzf_block(&mut raw, &hdr_bytes)? as u64;
    let c1 = write_bgzf_block(&mut raw, &rec_bytes)? as u64;
    raw.extend_from_slice(&BGZF_EOF_BLOCK);
    std::fs::write(bam_path, &raw)?;
    write_single_contig_bai(bam_path, &sorted, c0, c0 + c1)
}

fn write_single_contig_bai(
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

fn append_bg_calibration_pairs(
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

fn build_synthetic_chr4_and_reads(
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

fn run_cli_call_to_files(
    bin: &str,
    paths: (&Path, &Path, &Path),
    threads: &str,
    out_prefix: &Path,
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
        .output()?;
    assert!(
        out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(out.stderr, b"");
    Ok((vcf, json, tsv))
}

#[test]
fn cli_call_threads_determinism_and_qname_blindness_and_subcommands() -> TestResult {
    let bin = env!("CARGO_BIN_EXE_tralala");
    let dir = std::env::temp_dir().join(format!("tralala_cli_it_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);

    let (chr4, recs_tll) = build_synthetic_chr4_and_reads("tll:1:truth_999")?;
    let (_, recs_rnd) = build_synthetic_chr4_and_reads("read_alpha")?;
    let fa_path = write_ref_fasta(&dir, &[("chr4", &chr4)])?;

    let bam_tll = dir.join("tll.bam");
    let bam_rnd = dir.join("rnd.bam");
    write_single_contig_indexed_bam(&bam_tll, "chr4", chr4.len() as u64, &recs_tll)?;
    write_single_contig_indexed_bam(&bam_rnd, "chr4", chr4.len() as u64, &recs_rnd)?;

    let cat_path = dir.join("loci.trgt.bed");
    std::fs::write(
        &cat_path,
        "chr4\t2500\t2545\tID=HTT_SYN;MOTIFS=CAG;STRUC=(CAG)n\n\
         chr4\t6545\t6581\tID=DM1_SYN;MOTIFS=CTG;STRUC=(CTG)n\n",
    )?;

    let (vcf_t1, json_t1, tsv_t1) =
        run_cli_call_to_files(bin, (&bam_tll, &fa_path, &cat_path), "1", &dir.join("t1"))?;
    let (vcf_t4, json_t4, tsv_t4) =
        run_cli_call_to_files(bin, (&bam_tll, &fa_path, &cat_path), "4", &dir.join("t4"))?;
    let (vcf_rnd, _, _) =
        run_cli_call_to_files(bin, (&bam_rnd, &fa_path, &cat_path), "2", &dir.join("rnd"))?;

    assert_eq!(std::fs::read(&vcf_t1)?, std::fs::read(&vcf_t4)?);
    assert_eq!(std::fs::read(&json_t1)?, std::fs::read(&json_t4)?);
    assert_eq!(std::fs::read(&tsv_t1)?, std::fs::read(&tsv_t4)?);

    let vcf_t1_str = std::fs::read_to_string(&vcf_t1)?;
    assert_eq!(vcf_t1_str, std::fs::read_to_string(&vcf_rnd)?);
    assert!(vcf_t1_str.contains("15/26:"));
    assert!(vcf_t1_str.contains("20/20:"));

    let prof_out = Command::new(bin)
        .args(["profile", "-r"])
        .arg(&bam_rnd)
        .output()?;
    assert!(prof_out.status.success());
    assert!(String::from_utf8_lossy(&prof_out.stdout).contains("#sample\tBENCH_SAMPLE"));

    let val_out = Command::new(bin)
        .args(["validate-catalog", "-c"])
        .arg(&cat_path)
        .arg("-f")
        .arg(&fa_path)
        .output()?;
    assert!(val_out.status.success());
    assert!(String::from_utf8_lossy(&val_out.stdout).contains("HTT_SYN\tchr4\t2500\t2545"));

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

fn write_chrx_pack_and_catalog(dir: &Path) -> Result<(PathBuf, PathBuf), IoError> {
    let dup_pack = dir.join("fmr1_pack.json");
    std::fs::write(
        &dup_pack,
        r#"{
          "schema": "tralala-locus-pack/1",
          "id": "FMR1_SYN",
          "chrom_class": "X",
          "identity": { "strand": "+" },
          "unit_orientation": "reference",
          "builds": { "hg38": { "chrom": "chrX", "start0": 2500, "end": 2545 } },
          "units": { "CAG": "CAG" },
          "segments": [
            {
              "id": "r1",
              "kind": "repeat",
              "chain": {
                "start": { "CAG": 1.0 },
                "transitions": { "CAG": { "CAG": 1.0 } }
              },
              "length": { "kind": "uniform", "min": 5, "max": 45 }
            }
          ]
        }"#,
    )?;
    let cat_path = dir.join("chrx.trgt.bed");
    std::fs::write(
        &cat_path,
        "chrX\t2500\t2545\tID=FMR1_SYN;MOTIFS=CAG;STRUC=(CAG)n\n",
    )?;
    Ok((dup_pack, cat_path))
}

fn assert_duplicate_catalog_ids_rejected(
    bin: &str,
    dir: &Path,
    bam_fa: (&Path, &Path),
    cat_path: &Path,
) -> TestResult {
    let dup_cat = dir.join("dup.trgt.bed");
    let line = std::fs::read_to_string(cat_path)?;
    std::fs::write(&dup_cat, format!("{line}{line}"))?;
    let out = Command::new(bin)
        .args(["call", "-r"])
        .arg(bam_fa.0)
        .arg("-f")
        .arg(bam_fa.1)
        .arg("-c")
        .arg(&dup_cat)
        .output()?;
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("duplicate locus ID 'FMR1_SYN'"));
    Ok(())
}

#[test]
fn cli_pack_override_duplicates_and_sex_auto_fallback_for_chr_x() -> TestResult {
    let bin = env!("CARGO_BIN_EXE_tralala");
    let dir = std::env::temp_dir().join(format!("tralala_cli_w2_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);

    let (chr_x, recs) = build_synthetic_chr4_and_reads("chrx_read")?;
    let fa_path = write_ref_fasta(&dir, &[("chrX", &chr_x)])?;
    let bam_path = dir.join("sparse_chrx.bam");
    write_single_contig_indexed_bam(&bam_path, "chrX", chr_x.len() as u64, &recs)?;
    let (dup_pack, cat_path) = write_chrx_pack_and_catalog(&dir)?;

    let dup_out = Command::new(bin)
        .args(["call", "-r"])
        .arg(&bam_path)
        .arg("-f")
        .arg(&fa_path)
        .arg("-p")
        .arg(&dup_pack)
        .arg("-c")
        .arg(&cat_path)
        .output()?;
    // A pack overrides the catalog line with its ID (#7): one record, no error.
    assert!(dup_out.status.success());
    let vcf = String::from_utf8_lossy(&dup_out.stdout);
    let rows = vcf.lines().filter(|l| l.contains("\tFMR1_SYN\t")).count();
    assert_eq!(rows, 1, "{vcf}");
    assert_duplicate_catalog_ids_rejected(bin, &dir, (&bam_path, &fa_path), &cat_path)?;

    let auto_out = Command::new(bin)
        .args(["call", "-r"])
        .arg(&bam_path)
        .arg("-f")
        .arg(&fa_path)
        .arg("-c")
        .arg(&cat_path)
        .output()?;
    assert!(auto_out.status.success());
    let auto_stderr = String::from_utf8_lossy(&auto_out.stderr);
    assert!(auto_stderr.contains(
        "tralala: note: --sex auto fell back to XX (insufficient whole-genome index counts); pass --sex XY if male"
    ));

    let xy_out = Command::new(bin)
        .args(["call", "-r"])
        .arg(&bam_path)
        .arg("-f")
        .arg(&fa_path)
        .arg("-c")
        .arg(&cat_path)
        .args(["--sex", "XY"])
        .output()?;
    assert!(xy_out.status.success());
    assert_eq!(xy_out.stderr, b"");

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

fn encode_unindexed_bam_bytes(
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

fn pipe_bam_to_cli(
    bin: &str,
    args: &[&str],
    bam_bytes: &[u8],
) -> Result<std::process::Output, IoError> {
    let mut child = Command::new(bin)
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()?;
    if let Some(mut sin) = child.stdin.take() {
        sin.write_all(bam_bytes)?;
    }
    Ok(child.wait_with_output()?)
}

fn append_rescue_anchors_and_eof_mates(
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

fn build_expansion_stream_records(chr4: &[u8]) -> Result<Vec<BamRecord>, IoError> {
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

#[test]
fn cli_stdin_stream_mate_rescue_and_contig_alias_resolution() -> TestResult {
    let bin = env!("CARGO_BIN_EXE_tralala");
    let dir = std::env::temp_dir().join(format!("tralala_cli_stdin_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);

    let f1 = make_flank(6_545, 41);
    let f2 = make_flank(2_500, 42);
    let chr4 = [f1.as_slice(), &b"CAG".repeat(12), f2.as_slice()].concat();
    // FASTA uses Ensembl contig name "4", BAM uses RefSeq "NC_000004.12", catalog uses UCSC "chr4"!
    let fa_path = write_ref_fasta(&dir, &[("4", &chr4)])?;
    let cat_path = dir.join("alias.trgt.bed");
    std::fs::write(
        &cat_path,
        "chr4\t6545\t6581\tID=ALIAS_CAG;MOTIFS=CAG;STRUC=(CAG)n\n",
    )?;

    let stream_recs = build_expansion_stream_records(&chr4)?;
    let bam_bytes = encode_unindexed_bam_bytes("NC_000004.12", chr4.len() as u64, &stream_recs)?;
    let json_path = dir.join("stream.json");

    let fa_s = fa_path.to_str().unwrap_or("");
    let cat_s = cat_path.to_str().unwrap_or("");
    let json_s = json_path.to_str().unwrap_or("");
    let call_out = pipe_bam_to_cli(
        bin,
        &["call", "-r", "-", "-f", fa_s, "-c", cat_s, "--json", json_s],
        &bam_bytes,
    )?;
    assert!(
        call_out.status.success(),
        "stdin call failed: {}",
        String::from_utf8_lossy(&call_out.stderr)
    );
    let vcf_s = String::from_utf8_lossy(&call_out.stdout);
    // VCF CHROM must match FASTA contig ("4") with symbolic anchor POS == start0 (6545)!
    assert!(vcf_s.contains("\n4\t6545\tALIAS_CAG\t"), "VCF:\n{vcf_s}");

    let json_s = std::fs::read_to_string(&json_path)?;
    // Both 8 pre-locus mates and 8 post-locus unplaced mates rescued as AnchoredIrr, 0 leaked to PairedIrr!
    assert!(
        json_s.contains("\"anchored_irr\": 16") || json_s.contains("\"anchored_irr\":16"),
        "expected 16 rescued anchored_irr mates in JSON:\n{json_s}"
    );
    assert!(
        json_s.contains("\"paired_irr\": 0") || json_s.contains("\"paired_irr\":0"),
        "rescued mates must not leak into PairedIrr:\n{json_s}"
    );

    let prof_out = pipe_bam_to_cli(bin, &["profile", "-r", "-"], &bam_bytes)?;
    assert!(prof_out.status.success());
    assert!(String::from_utf8_lossy(&prof_out.stdout).contains("#sample\tSTREAM_SAMPLE"));

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[cfg(feature = "cram")]
fn samtools(args: &[&std::ffi::OsStr]) -> TestResult {
    let out = Command::new("samtools").args(args).output()?;
    assert!(
        out.status.success(),
        "samtools: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    Ok(())
}

/// Converts `bam` to an indexed `CRAM` next to it, with `fa` as the reference.
#[cfg(feature = "cram")]
fn to_indexed_cram(bam: &Path, fa: &Path) -> Result<PathBuf, Box<dyn std::error::Error>> {
    let cram = bam.with_extension("cram");
    let (c, t, o) = ("-C".as_ref(), "-T".as_ref(), "-o".as_ref());
    samtools(&[
        "view".as_ref(),
        c,
        t,
        fa.as_os_str(),
        o,
        cram.as_os_str(),
        bam.as_os_str(),
    ])?;
    samtools(&["index".as_ref(), cram.as_os_str()])?;
    Ok(cram)
}

/// Design §4.7: an indexed `CRAM` and the `BAM` it came from give identical calls.
#[cfg(feature = "cram")]
#[test]
fn cli_call_cram_matches_bam() -> TestResult {
    if Command::new("samtools").arg("--version").output().is_err() {
        return Ok(());
    }
    let bin = env!("CARGO_BIN_EXE_tralala");
    let dir = std::env::temp_dir().join(format!("tralala_cli_cram_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let (chr4, recs) = build_synthetic_chr4_and_reads("cram")?;
    let fa = write_ref_fasta(&dir, &[("chr4", &chr4)])?;
    let bam = dir.join("x.bam");
    write_single_contig_indexed_bam(&bam, "chr4", chr4.len() as u64, &recs)?;
    let cram = to_indexed_cram(&bam, &fa)?;
    let cat = dir.join("loci.trgt.bed");
    std::fs::write(
        &cat,
        "chr4\t2500\t2545\tID=HTT_SYN;MOTIFS=CAG;STRUC=(CAG)n\n\
         chr4\t6545\t6581\tID=DM1_SYN;MOTIFS=CTG;STRUC=(CTG)n\n",
    )?;
    let (vcf_b, _, tsv_b) = run_cli_call_to_files(bin, (&bam, &fa, &cat), "2", &dir.join("b"))?;
    let (vcf_c, _, tsv_c) = run_cli_call_to_files(bin, (&cram, &fa, &cat), "2", &dir.join("c"))?;
    assert_eq!(
        std::fs::read_to_string(&vcf_b)?,
        std::fs::read_to_string(&vcf_c)?
    );
    assert_eq!(
        std::fs::read_to_string(&tsv_b)?,
        std::fs::read_to_string(&tsv_c)?
    );
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

/// Design §4.7, mate rescue + unplaced sweep: pre-locus mates and EOF unplaced mates are
/// rescued identically from `CRAM` and `BAM` (16 anchored IRRs).
#[cfg(feature = "cram")]
#[test]
fn cli_call_cram_matches_bam_with_mate_rescue() -> TestResult {
    if Command::new("samtools").arg("--version").output().is_err() {
        return Ok(());
    }
    let bin = env!("CARGO_BIN_EXE_tralala");
    let dir = std::env::temp_dir().join(format!("tralala_cli_cram_r_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let f1 = make_flank(6_545, 41);
    let f2 = make_flank(2_500, 42);
    let chr4 = [f1.as_slice(), &b"CAG".repeat(12), f2.as_slice()].concat();
    let fa = write_ref_fasta(&dir, &[("chr4", &chr4)])?;
    let cat = dir.join("r.trgt.bed");
    std::fs::write(
        &cat,
        "chr4\t6545\t6581\tID=RESCUE_CAG;MOTIFS=CAG;STRUC=(CAG)n\n",
    )?;
    let raw = dir.join("raw.bam");
    let recs = build_expansion_stream_records(&chr4)?;
    std::fs::write(
        &raw,
        encode_unindexed_bam_bytes("chr4", chr4.len() as u64, &recs)?,
    )?;
    let bam = dir.join("x.bam");
    samtools(&[
        "sort".as_ref(),
        "-o".as_ref(),
        bam.as_os_str(),
        raw.as_os_str(),
    ])?;
    samtools(&["index".as_ref(), bam.as_os_str()])?;
    let cram = to_indexed_cram(&bam, &fa)?;
    let (vcf_b, json_b, _) = run_cli_call_to_files(bin, (&bam, &fa, &cat), "1", &dir.join("b"))?;
    let (vcf_c, json_c, _) = run_cli_call_to_files(bin, (&cram, &fa, &cat), "1", &dir.join("c"))?;
    let json = std::fs::read_to_string(&json_b)?;
    assert!(
        json.contains("\"anchored_irr\": 16"),
        "BAM rescue not exercised:\n{json}"
    );
    assert_eq!(
        std::fs::read_to_string(&vcf_b)?,
        std::fs::read_to_string(&vcf_c)?
    );
    assert_eq!(json, std::fs::read_to_string(&json_c)?);
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}
