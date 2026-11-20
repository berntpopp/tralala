//! CRAM input parity tests (design §4.7, `cram` feature).
#![cfg(feature = "cram")]

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;

mod common;
use common::*;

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
fn to_indexed_cram(bam: &Path, fa: &Path) -> Result<PathBuf, Box<dyn std::error::Error>> {
    to_indexed_cram_fmt(bam, fa, "cram")
}

/// [`to_indexed_cram`] with an explicit `samtools -O` format (e.g. `cram,version=3.1`).
fn to_indexed_cram_fmt(
    bam: &Path,
    fa: &Path,
    fmt: &str,
) -> Result<PathBuf, Box<dyn std::error::Error>> {
    let cram = bam.with_extension("cram");
    let (t, o) = ("-T".as_ref(), "-o".as_ref());
    samtools(&[
        "view".as_ref(),
        "-O".as_ref(),
        fmt.as_ref(),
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
    assert_eq!(
        json_body(json.as_bytes())?,
        json_body(&std::fs::read(&json_c)?)?
    );
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

/// Regression (WS-5F): CRAM 3.1 read names as striped rANS-Nx16 decode through noodles frames
/// of ~2.1 MiB in the fat-LTO release build, past rayon's 2 MiB default worker stack.
/// Overflows under `cargo nextest run --release` if the CLI pool loses its stack size.
#[test]
fn cli_call_cram31_striped_names_fit_worker_stack() -> TestResult {
    if Command::new("samtools").arg("--version").output().is_err() {
        return Ok(());
    }
    let bin = env!("CARGO_BIN_EXE_tralala");
    let dir = std::env::temp_dir().join(format!("tralala_cli_cram31_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let (chr4, _) = build_synthetic_chr4_and_reads("cram31")?;
    let fa = write_ref_fasta(&dir, &[("chr4", &chr4)])?;
    // ~1000 reads in one slice: enough read-name bytes for samtools to stripe them.
    let mut sam = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr4\tLN:{}\n",
        chr4.len()
    );
    let qual = "?".repeat(150);
    for p in (0..chr4.len() - 150).step_by(9) {
        let seq = String::from_utf8_lossy(&chr4[p..p + 150]);
        let pos1 = p + 1;
        writeln!(
            sam,
            "tile:{p}\t0\tchr4\t{pos1}\t60\t150M\t*\t0\t0\t{seq}\t{qual}"
        )?;
    }
    let sam_path = dir.join("x.sam");
    std::fs::write(&sam_path, sam)?;
    let cram = to_indexed_cram_fmt(&sam_path, &fa, "cram,version=3.1")?;
    let cat = dir.join("loci.trgt.bed");
    std::fs::write(
        &cat,
        "chr4\t2500\t2545\tID=HTT_SYN;MOTIFS=CAG;STRUC=(CAG)n\n",
    )?;
    let (vcf, _, _) = run_cli_call_to_files(bin, (&cram, &fa, &cat), "2", &dir.join("c"))?;
    assert!(std::fs::read_to_string(&vcf)?.contains("HTT_SYN"));
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}
