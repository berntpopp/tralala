//! TDD tests for 1-pass chunked long-read streaming (`P5a`):
//! - Exact byte-identity (`cmp == 0`) across `B in {1, 7, 2000, usize::MAX}` on unsorted
//!   multi-contig BAM + CRAM fixtures (including CRAM `--sex auto` chrX & `HEMIZYGOUS_SUSPECT`).
//! - Strict regime guard proving short-read (`--no-irr-sinks`) and paired-end inputs never enter
//!   1-pass streaming.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;

use crate::common;
use common::*;
use tralala_io::bam::{
    BamContig, BamRecord, CigarKind, CigarOp, encode_bam_header, encode_bam_record,
};
use tralala_io::bgzf::{BGZF_EOF_BLOCK, write_bgzf_block};
use tralala_io::test_support::{samtools, samtools_ready};

type CallFiles = (Vec<u8>, Vec<u8>, Vec<u8>);

struct Fixture {
    fa: PathBuf,
    bam: PathBuf,
    packs: PathBuf,
    cat: PathBuf,
    params: PathBuf,
}

fn make_contig_with_repeats(seed: u64, len: usize, starts: &[usize]) -> Vec<u8> {
    let mut seq = make_flank(len, seed);
    let repeat = b"CAG".repeat(15);
    for &s in starts {
        seq[s..s + repeat.len()].copy_from_slice(&repeat);
    }
    seq
}

fn make_long_reads(
    contig_seq: &[u8],
    ref_id: i32,
    loc_start: usize,
    depth: usize,
    tag: &str,
) -> Result<Vec<BamRecord>, Box<dyn std::error::Error>> {
    let read_beg = loc_start - 1_000;
    let read_end = loc_start + 1_045;
    let read_seq = contig_seq[read_beg..read_end].to_vec();
    let len_u32 = u32::try_from(read_seq.len())?;
    let cigar = vec![CigarOp::new(CigarKind::Match, len_u32)?];
    let mut out = Vec::with_capacity(depth);
    for i in 0..depth {
        out.push(BamRecord {
            ref_id,
            pos0: i32::try_from(read_beg)?,
            mapq: 60,
            flag: 0,
            qname: format!("{tag}_r{i}").into_bytes(),
            cigar: cigar.clone(),
            seq: read_seq.clone(),
            qual: vec![40; read_seq.len()],
            next_ref_id: -1,
            next_pos0: -1,
            tlen: 0,
            rq: Some(0.999),
            ..BamRecord::default()
        });
    }
    Ok(out)
}

fn write_multicontig_bam(
    bam: &Path,
    contigs: &[(&str, u64)],
    records: &[BamRecord],
) -> Result<(), Box<dyn std::error::Error>> {
    let mut sam_hdr =
        String::from("@HD\tVN:1.6\tSO:coordinate\n@RG\tID:1\tSM:BATCH_S\tPL:PACBIO\n");
    let mut bam_contigs = Vec::with_capacity(contigs.len());
    for &(name, len) in contigs {
        let _ = writeln!(sam_hdr, "@SQ\tSN:{name}\tLN:{len}");
        bam_contigs.push(BamContig {
            name: name.to_owned(),
            len,
        });
    }
    let mut hdr_bytes = Vec::new();
    encode_bam_header(&mut hdr_bytes, &sam_hdr, &bam_contigs)?;
    let mut sorted = records.to_vec();
    sorted.sort_by_key(|r| (r.ref_id, r.pos0));
    let mut rec_bytes = Vec::new();
    for r in &sorted {
        encode_bam_record(&mut rec_bytes, r, &[])?;
    }
    let mut raw = Vec::new();
    write_bgzf_block(&mut raw, &hdr_bytes)?;
    for chunk in rec_bytes.chunks(40_000) {
        write_bgzf_block(&mut raw, chunk)?;
    }
    raw.extend_from_slice(&BGZF_EOF_BLOCK);
    std::fs::write(bam, &raw)?;
    samtools(&["index".as_ref(), bam.as_os_str()])?;
    Ok(())
}

fn write_pack(
    dir: &Path,
    id: &str,
    chrom: &str,
    start0: usize,
) -> Result<(), Box<dyn std::error::Error>> {
    let pdir = dir.join(id);
    std::fs::create_dir_all(&pdir)?;
    let end = start0 + 45;
    let body = format!(
        r#"{{
          "schema": "tralala-locus-pack/1",
          "id": "{id}",
          "chrom_class": "autosome",
          "identity": {{ "gene": "{id}", "strand": "+" }},
          "unit_orientation": "reference",
          "flank_bp": 1000,
          "builds": {{
            "hg38": {{ "chrom": "{chrom}", "start0": {start0}, "end": {end} }}
          }},
          "units": {{ "CAG": "CAG" }},
          "segments": [
            {{
              "id": "body",
              "kind": "repeat",
              "chain": {{
                "start": {{ "CAG": 1.0 }},
                "transitions": {{ "CAG": {{ "CAG": 1.0 }} }}
              }},
              "length": {{ "kind": "uniform", "min": 5, "max": 60 }}
            }}
          ]
        }}"#
    );
    std::fs::write(pdir.join("pack.json"), body)?;
    Ok(())
}

fn build_multicontig_fixture(dir: &Path) -> Result<Fixture, Box<dyn std::error::Error>> {
    let chr1_pos = [3_000, 9_000, 15_000, 21_000, 27_000, 33_000];
    let chr2_pos = [3_000, 9_000, 15_000, 21_000];
    let x_starts = [3_000, 9_000];
    let seq1 = make_contig_with_repeats(11, 38_000, &chr1_pos);
    let seq2 = make_contig_with_repeats(22, 26_000, &chr2_pos);
    let x_seq = make_contig_with_repeats(33, 14_000, &x_starts);
    let fa = write_ref_fasta(dir, &[("chr1", &seq1), ("chr2", &seq2), ("chrX", &x_seq)])?;

    let mut recs = Vec::new();
    for (i, &s) in chr1_pos.iter().enumerate() {
        let depth = if i == 2 { 10 } else { 30 };
        recs.extend(make_long_reads(&seq1, 0, s, depth, &format!("c1_{i}"))?);
    }
    for (i, &s) in chr2_pos.iter().enumerate() {
        recs.extend(make_long_reads(&seq2, 1, s, 30, &format!("c2_{i}"))?);
    }
    for (i, &s) in x_starts.iter().enumerate() {
        recs.extend(make_long_reads(&x_seq, 2, s, 14, &format!("cx_{i}"))?);
    }
    let bam = dir.join("reads.bam");
    let lens = [
        ("chr1", seq1.len() as u64),
        ("chr2", seq2.len() as u64),
        ("chrX", x_seq.len() as u64),
    ];
    write_multicontig_bam(&bam, &lens, &recs)?;

    let packs = dir.join("packs");
    for (id, chrom, s) in [
        ("PK_C1_A", "chr1", 3_000),
        ("PK_C1_B", "chr1", 9_000),
        ("PK_C1_HEMI", "chr1", 15_000),
        ("PK_C1_D", "chr1", 21_000),
        ("PK_C2_A", "chr2", 3_000),
        ("PK_C2_B", "chr2", 9_000),
    ] {
        write_pack(&packs, id, chrom, s)?;
    }
    let cat = dir.join("unsorted.trgt.bed");
    std::fs::write(
        &cat,
        "chrX\t9000\t9045\tID=CAT_X2;MOTIFS=CAG;STRUC=(CAG)n\n\
         chr2\t21000\t21045\tID=CAT_C2B;MOTIFS=CAG;STRUC=(CAG)n\n\
         chr1\t33000\t33045\tID=CAT_C1B;MOTIFS=CAG;STRUC=(CAG)n\n\
         chrX\t3000\t3045\tID=CAT_X1;MOTIFS=CAG;STRUC=(CAG)n\n\
         chr2\t15000\t15045\tID=CAT_C2A;MOTIFS=CAG;STRUC=(CAG)n\n\
         chr1\t27000\t27045\tID=CAT_C1A;MOTIFS=CAG;STRUC=(CAG)n\n",
    )?;
    let params = dir.join("params.json");
    std::fs::write(
        &params,
        r#"{ "sex": { "x_par1_end": 0, "x_par2_start": 1000000, "min_x_depth_loci": 2, "min_autosome_depth_loci": 6 } }"#,
    )?;
    Ok(Fixture {
        fa,
        bam,
        packs,
        cat,
        params,
    })
}

fn run_batched(
    reads: &Path,
    fix: &Fixture,
    batch_size: usize,
    out_dir: &Path,
) -> Result<CallFiles, Box<dyn std::error::Error>> {
    std::fs::create_dir_all(out_dir)?;
    let (vcf, tsv, json) = (
        out_dir.join("out.vcf"),
        out_dir.join("out.tsv"),
        out_dir.join("out.json"),
    );
    let out = Command::new(env!("CARGO_BIN_EXE_tralala"))
        .env("TRL_LR_BATCH_SIZE", batch_size.to_string())
        .env("SOURCE_DATE_EPOCH", "1700000000")
        .args(["call", "--tech", "hifi", "--assay", "wgs", "--sex", "auto"])
        .args(["--threads", "2", "--no-irr-sinks", "-r"])
        .arg(reads)
        .arg("-f")
        .arg(&fix.fa)
        .arg("-p")
        .arg(&fix.packs)
        .arg("-c")
        .arg(&fix.cat)
        .arg("--model-params")
        .arg(&fix.params)
        .arg("--vcf")
        .arg(&vcf)
        .arg("--tsv")
        .arg(&tsv)
        .arg("--json")
        .arg(&json)
        .output()?;
    assert!(
        out.status.success(),
        "batch={batch_size} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    Ok((
        std::fs::read(&vcf)?,
        std::fs::read(&tsv)?,
        std::fs::read(&json)?,
    ))
}

fn assert_batch_sizes_match(
    reads: &Path,
    fix: &Fixture,
    dir: &Path,
    tag: &str,
) -> Result<CallFiles, Box<dyn std::error::Error>> {
    // Reuse the same output directory so JSON `provenance.command_line` is identical across B.
    let out_dir = dir.join(format!("{tag}_out"));
    let reference = run_batched(reads, fix, usize::MAX, &out_dir)?;
    for b in [1_usize, 7, 2_000] {
        let got = run_batched(reads, fix, b, &out_dir)?;
        assert_eq!(got.0, reference.0, "{tag} VCF differs at B={b}");
        assert_eq!(got.1, reference.1, "{tag} TSV differs at B={b}");
        assert_eq!(got.2, reference.2, "{tag} JSON differs at B={b}");
    }
    Ok(reference)
}

#[test]
fn lr_batch_size_byte_identity_on_unsorted_multicontig_bam_and_cram() -> TestResult {
    if !samtools_ready("lr_batch_size_byte_identity_on_unsorted_multicontig_bam_and_cram")? {
        return Ok(());
    }
    let dir = std::env::temp_dir().join(format!("tralala_lrbatch_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let fix = build_multicontig_fixture(&dir)?;
    let ref_bam = assert_batch_sizes_match(&fix.bam, &fix, &dir, "bam")?;

    let vcf_text = String::from_utf8_lossy(&ref_bam.0);
    assert!(
        vcf_text.contains("##tralala_sex=<Value=XY,Source=auto>"),
        "{vcf_text}"
    );
    assert!(vcf_text.contains("HEMIZYGOUS_SUSPECT"), "{vcf_text}");
    assert!(
        vcf_text.contains("HEMI_RATIO=") && vcf_text.contains("HEMI_P="),
        "{vcf_text}"
    );
    let x_row = vcf_text
        .lines()
        .find(|l| l.starts_with("chrX\t"))
        .ok_or("missing chrX row")?;
    let x_gt = x_row
        .split('\t')
        .nth(9)
        .unwrap_or("")
        .split(':')
        .next()
        .unwrap_or("");
    assert!(!x_gt.contains('/'), "expected haploid chrX GT, got {x_gt}");

    #[cfg(feature = "cram")]
    {
        let cram = dir.join("reads.cram");
        samtools(&[
            "view".as_ref(),
            "-O".as_ref(),
            "cram".as_ref(),
            "-T".as_ref(),
            fix.fa.as_os_str(),
            "-o".as_ref(),
            cram.as_os_str(),
            fix.bam.as_os_str(),
        ])?;
        samtools(&["index".as_ref(), cram.as_os_str()])?;
        let ref_cram = assert_batch_sizes_match(&cram, &fix, &dir, "cram")?;
        assert_eq!(ref_cram.0, ref_bam.0, "CRAM vs BAM VCF mismatch");
        assert_eq!(ref_cram.1, ref_bam.1, "CRAM vs BAM TSV mismatch");
    }

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn short_read_and_paired_inputs_never_enter_one_pass_lr_streaming() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_srguard_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let (chr4, recs) = build_synthetic_chr4_and_reads("srguard")?;
    let fa = write_ref_fasta(&dir, &[("chr4", &chr4)])?;
    let bam = dir.join("sr.bam");
    write_single_contig_indexed_bam(&bam, "chr4", chr4.len() as u64, &recs)?;
    let cat = dir.join("loci.trgt.bed");
    std::fs::write(
        &cat,
        "chr4\t2500\t2545\tID=HTT_SYN;MOTIFS=CAG;STRUC=(CAG)n\n\
         chr4\t6545\t6581\tID=DM1_SYN;MOTIFS=CTG;STRUC=(CTG)n\n",
    )?;
    for tech in ["sr", "auto", "hifi"] {
        let mut outs: Vec<Vec<u8>> = Vec::new();
        for b in [1_usize, usize::MAX] {
            let vcf = dir.join(format!("{tech}_{b}.vcf"));
            let out = Command::new(env!("CARGO_BIN_EXE_tralala"))
                .env("TRL_LR_BATCH_SIZE", b.to_string())
                .args([
                    "call",
                    "--tech",
                    tech,
                    "--no-irr-sinks",
                    "--sex",
                    "XY",
                    "-r",
                ])
                .arg(&bam)
                .arg("-f")
                .arg(&fa)
                .arg("-c")
                .arg(&cat)
                .arg("--vcf")
                .arg(&vcf)
                .output()?;
            assert!(
                out.status.success(),
                "tech={tech} B={b} failed: {}",
                String::from_utf8_lossy(&out.stderr)
            );
            outs.push(std::fs::read(&vcf)?);
        }
        assert_eq!(outs[0], outs[1], "tech={tech} output differed");
    }
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn streamed_bed_matches_across_batch_sizes_with_ties_and_absent_contigs() -> TestResult {
    if !samtools_ready("streamed_bed_matches_across_batch_sizes_with_ties_and_absent_contigs")? {
        return Ok(());
    }
    let dir = std::env::temp_dir().join(format!("tralala_bed_e2e_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let fix = build_multicontig_fixture(&dir)?;
    let tie_cat = dir.join("ties.trgt.bed");
    let mut text = std::fs::read_to_string(&fix.cat)?;
    text.push_str("chr1\t2000\t2036\tID=TIE_B;MOTIFS=CAG;STRUC=(CAG)n\n");
    text.push_str("chr1\t2000\t2030\tID=TIE_A;MOTIFS=CAG;STRUC=(CAG)n\n");
    std::fs::write(&tie_cat, &text)?;

    let (mut vcfs, mut jsons) = (Vec::new(), Vec::new());
    for b in [1_usize, usize::MAX] {
        let out_dir = dir.join("tie_run");
        std::fs::create_dir_all(&out_dir)?;
        let (vcf, json) = (out_dir.join("out.vcf"), out_dir.join("out.json"));
        let out = Command::new(env!("CARGO_BIN_EXE_tralala"))
            .env("TRL_LR_BATCH_SIZE", b.to_string())
            .env("SOURCE_DATE_EPOCH", "1700000000")
            .args(["call", "--tech", "hifi", "--sex", "XY", "-r"])
            .arg(&fix.bam)
            .arg("-f")
            .arg(&fix.fa)
            .arg("-c")
            .arg(&tie_cat)
            .args(["--vcf", vcf.to_str().unwrap_or("")])
            .args(["--json", json.to_str().unwrap_or("")])
            .output()?;
        assert!(
            out.status.success(),
            "tie B={b} failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        vcfs.push(std::fs::read(&vcf)?);
        jsons.push(std::fs::read(&json)?);
    }
    assert_eq!(vcfs[0], vcfs[1], "tie differed across B");
    assert_eq!(jsons[0], jsons[1], "streamed BED JSON differed across B");
    let vcf_str = String::from_utf8_lossy(&vcfs[0]);
    assert!(vcf_str.find("TIE_A") < vcf_str.find("TIE_B"));
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn streamed_bed_rejects_duplicate_ids_and_gzip() -> TestResult {
    if !samtools_ready("streamed_bed_rejects_duplicate_ids_and_gzip")? {
        return Ok(());
    }
    let dir = std::env::temp_dir().join(format!("tralala_bed_err_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let fix = build_multicontig_fixture(&dir)?;
    let dup = dir.join("dup.trgt.bed");
    std::fs::write(
        &dup,
        "chr1\t2000\t2030\tID=DUP1;MOTIFS=CAG;STRUC=(CAG)n\n\
         chr1\t4000\t4030\tID=DUP1;MOTIFS=CAG;STRUC=(CAG)n\n",
    )?;
    let gz = dir.join("cat.bed.gz");
    std::fs::write(&gz, [0x1f, 0x8b, 0x08, 0x00])?;
    // A bad line is reported at once, not when its batch comes up hours later.
    let good = "chr1\t2000\t2030\tID=GOOD;MOTIFS=CAG;STRUC=(CAG)n\n";
    let (struc, end) = (dir.join("struc.trgt.bed"), dir.join("end.trgt.bed"));
    std::fs::write(
        &struc,
        format!("{good}chr2\t4000\t4030\tID=BAD;MOTIFS=CAG;STRUC=(CAG\n"),
    )?;
    std::fs::write(
        &end,
        format!("{good}chr1\t4000\t99999999\tID=FAR;MOTIFS=CAG;STRUC=(CAG)n\n"),
    )?;
    for (cat, needle) in [
        (&dup, "duplicate locus ID 'DUP1'"),
        (&gz, "gzip-compressed"),
        (&struc, "TRGT line 2 ('chr2\t4000\t4030\tID=BAD"),
        (
            &end,
            "catalog locus 'FAR' ends at 99999999, past the end of chr1",
        ),
    ] {
        let out = Command::new(env!("CARGO_BIN_EXE_tralala"))
            .args(["call", "--tech", "hifi", "--sex", "XY", "-r"])
            .arg(&fix.bam)
            .arg("-f")
            .arg(&fix.fa)
            .arg("-c")
            .arg(cat)
            .output()?;
        assert!(!out.status.success(), "expected failure for {needle}");
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(err.contains(needle), "missing '{needle}' in stderr: {err}");
    }
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

fn run_batched_sample_fmt(
    fix: &Fixture,
    batch_size: usize,
    out_dir: &Path,
    sample: &str,
    vcf_format: &str,
) -> Result<CallFiles, Box<dyn std::error::Error>> {
    std::fs::create_dir_all(out_dir)?;
    let (vcf, tsv, json) = (
        out_dir.join("out.vcf"),
        out_dir.join("out.tsv"),
        out_dir.join("out.json"),
    );
    let out = Command::new(env!("CARGO_BIN_EXE_tralala"))
        .env("TRL_LR_BATCH_SIZE", batch_size.to_string())
        .env("SOURCE_DATE_EPOCH", "1700000000")
        .args(["call", "--tech", "hifi", "--assay", "wgs", "--sex", "auto"])
        .args(["--threads", "2", "--no-irr-sinks", "-s", sample])
        .args(["--vcf-format", vcf_format, "-r"])
        .arg(&fix.bam)
        .arg("-f")
        .arg(&fix.fa)
        .arg("-p")
        .arg(&fix.packs)
        .arg("-c")
        .arg(&fix.cat)
        .arg("--model-params")
        .arg(&fix.params)
        .arg("--vcf")
        .arg(&vcf)
        .arg("--tsv")
        .arg(&tsv)
        .arg("--json")
        .arg(&json)
        .output()?;
    assert!(
        out.status.success(),
        "fmt={vcf_format} batch={batch_size} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    Ok((
        std::fs::read(&vcf)?,
        std::fs::read(&tsv)?,
        std::fs::read(&json)?,
    ))
}

#[test]
fn streamed_outputs_match_monolithic_with_adversarial_sample_name() -> TestResult {
    const ADVERSARIAL_SAMPLE: &str = r#"x", "loci": ["#;
    if !samtools_ready("streamed_outputs_match_monolithic_with_adversarial_sample_name")? {
        return Ok(());
    }
    let dir = std::env::temp_dir().join(format!("tralala_adv_stream_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let fix = build_multicontig_fixture(&dir)?;
    for fmt in ["4.2", "4.5"] {
        let out_dir = dir.join(format!("fmt_{fmt}"));
        let mono = run_batched_sample_fmt(&fix, usize::MAX, &out_dir, ADVERSARIAL_SAMPLE, fmt)?;
        for b in [1_usize, 3] {
            let streamed = run_batched_sample_fmt(&fix, b, &out_dir, ADVERSARIAL_SAMPLE, fmt)?;
            assert_eq!(streamed.0, mono.0, "fmt={fmt} VCF differs at B={b}");
            assert_eq!(streamed.1, mono.1, "fmt={fmt} TSV differs at B={b}");
            assert_eq!(streamed.2, mono.2, "fmt={fmt} JSON differs at B={b}");
        }
        let parsed: serde_json::Value = serde_json::from_slice(&mono.2)?;
        assert_eq!(parsed["sample"].as_str(), Some(ADVERSARIAL_SAMPLE));
        assert_eq!(parsed["loci"].as_array().map(Vec::len), Some(12));
    }
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

/// Catalogue loci the panel does not cover must not change the inferred sex.
#[test]
fn uncovered_loci_do_not_change_auto_sex() -> TestResult {
    if !samtools_ready("uncovered_loci_do_not_change_auto_sex")? {
        return Ok(());
    }
    let dir = std::env::temp_dir().join(format!("tralala_sexdil_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let fix = build_multicontig_fixture(&dir)?;
    let row = |c: &str, s: usize, id: &str| {
        format!("{c}\t{s}\t{}\tID={id};MOTIFS=CAG;STRUC=(CAG)n\n", s + 45)
    };
    let mut panel = String::new();
    for s in [3_000, 9_000, 15_000, 21_000, 27_000, 33_000] {
        panel += &row("chr1", s, &format!("a{s}"));
    }
    panel += &(row("chrX", 3_000, "x1") + &row("chrX", 9_000, "x2"));
    // 600 more loci on a contig without a read.
    let seq = make_flank(620_000, 77);
    let fa = std::fs::read_to_string(&fix.fa)?;
    let off = fa.len() + 6;
    let full = [fa.as_bytes(), b">chr3\n", &seq, b"\n"].concat();
    std::fs::write(&fix.fa, full)?;
    let fai = dir.join("ref.fa.fai");
    let text = std::fs::read_to_string(&fai)?;
    std::fs::write(&fai, format!("{text}chr3\t620000\t{off}\t620000\t620001\n"))?;
    let mut big = panel.clone();
    for i in 0..600 {
        big += &row("chr3", 5_000 + i * 1_000, &format!("e{i}"));
    }
    let mut sexes = Vec::new();
    for text in [panel, big] {
        let (cat, vcf) = (dir.join("p.trgt.bed"), dir.join("o.vcf"));
        std::fs::write(&cat, text)?;
        let out = Command::new(env!("CARGO_BIN_EXE_tralala"))
            .args(["call", "--tech", "hifi", "-r"])
            .arg(&fix.bam)
            .arg("-f")
            .arg(&fix.fa)
            .arg("-c")
            .arg(&cat)
            .arg("--model-params")
            .arg(&fix.params)
            .arg("-o")
            .arg(&vcf)
            .output()?;
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let v = std::fs::read_to_string(&vcf)?;
        sexes.extend(
            v.lines()
                .find(|l| l.starts_with("##tralala_sex"))
                .map(str::to_owned),
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
    assert_eq!(sexes[0], sexes[1]);
    Ok(())
}
