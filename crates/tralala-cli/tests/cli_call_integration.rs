//! End-to-end binary integration tests for `tralala call`, `profile`, and `validate-catalog`.

use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use tralala_io::IoError;

use crate::common;
use common::*;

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
    assert_eq!(read_json_body(&json_t1)?, read_json_body(&json_t4)?);
    assert_eq!(std::fs::read(&tsv_t1)?, std::fs::read(&tsv_t4)?);
    assert_dash_reports_go_to_stdout(bin, (&bam_tll, &fa_path, &cat_path), &dir, &json_t1)?;

    let vcf_t1_str = std::fs::read_to_string(&vcf_t1)?;
    assert_eq!(vcf_t1_str, std::fs::read_to_string(&vcf_rnd)?);
    assert!(vcf_t1_str.contains("15/26:"));
    assert!(vcf_t1_str.contains("20/20:"));
    // A synthetic chr4-only reference matches no bundled build: no default sinks, and the VCF says so.
    assert!(vcf_t1_str.contains("\n##tralala_sinks=none:unknown-build\n"));
    let both = Command::new(bin)
        .args(["call", "-r"])
        .arg(&bam_tll)
        .arg("-f")
        .arg(&fa_path)
        .arg("-c")
        .arg(&cat_path)
        .args(["--irr-sinks", "x.bed", "--no-irr-sinks"])
        .output()?;
    assert!(!both.status.success());
    assert!(String::from_utf8_lossy(&both.stderr).contains("--no-irr-sinks"));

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

/// `--json -` / `--tsv -` stream to stdout (never a file named `-`); only one stream may use it.
fn assert_dash_reports_go_to_stdout(
    bin: &str,
    paths: (&Path, &Path, &Path),
    dir: &Path,
    want_json: &Path,
) -> TestResult {
    let (bam, fa, cat) = paths;
    let call = |extra: &[&str]| {
        Command::new(bin)
            .current_dir(dir)
            .args(["call", "-r"])
            .arg(bam)
            .arg("-f")
            .arg(fa)
            .arg("-c")
            .arg(cat)
            .args(extra)
            .output()
    };
    let out = call(&["-o", "dash.vcf", "--json", "-"])?;
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(
        json_body(&out.stdout)?,
        json_body(&std::fs::read(want_json)?)?
    );
    let out = call(&["-o", "dash.vcf", "--tsv", "-"])?;
    assert!(out.status.success());
    assert!(String::from_utf8_lossy(&out.stdout).starts_with("sample\tlocus\t"));
    assert!(!dir.join("-").exists());
    let out = call(&["--json", "-"])?;
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("stdout"));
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
        "tralala: note: --sex auto fell back to XX (insufficient whole-genome index counts and locus depth); pass --sex XY if male"
    ));
    let auto_vcf = String::from_utf8_lossy(&auto_out.stdout);
    assert!(auto_vcf.contains("\n##tralala_sex=<Value=XX,Source=fallback>\n"));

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
    let xy_vcf = String::from_utf8_lossy(&xy_out.stdout);
    assert!(
        xy_vcf.contains(
            "\n##tralala_sinks=none:unknown-build\n##tralala_sex=<Value=XY,Source=user>\n"
        )
    );

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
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

/// Without an index `call` runs the single pass and says what it leaves out; a damaged index
/// stops it; stdin, which can have none, says nothing.
#[test]
fn cli_notes_a_missing_index_and_refuses_a_damaged_one() -> TestResult {
    let bin = env!("CARGO_BIN_EXE_tralala");
    let dir = std::env::temp_dir().join(format!("tralala_cli_index_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let chr4 = [
        make_flank(6_545, 41),
        b"CAG".repeat(12),
        make_flank(2_500, 42),
    ]
    .concat();
    let fa_path = write_ref_fasta(&dir, &[("chr4", &chr4)])?;
    let (cat_path, bam_path) = (dir.join("cat.trgt.bed"), dir.join("reads.bam"));
    std::fs::write(
        &cat_path,
        "chr4\t6545\t6581\tID=A;MOTIFS=CAG;STRUC=(CAG)n\n",
    )?;
    let recs = build_expansion_stream_records(&chr4)?;
    let bam_bytes = encode_unindexed_bam_bytes("chr4", chr4.len() as u64, &recs)?;
    std::fs::write(&bam_path, &bam_bytes)?;
    let text = |p: &Path| p.to_str().unwrap_or("").to_owned();
    let (bam_s, fa_s, cat_s) = (text(&bam_path), text(&fa_path), text(&cat_path));
    let call = ["call", "-r", &bam_s, "-f", &fa_s, "-c", &cat_s];
    let profile = ["profile", "-r", &bam_s];

    for args in [&call[..], &profile] {
        let out = Command::new(bin).args(args).output()?;
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "{stderr}");
        assert_eq!(stderr.matches("has no .bai or .csi index").count(), 1);
        assert!(stderr.starts_with("tralala: note: "), "{stderr}");
    }
    let piped = ["call", "-r", "-", "-f", &fa_s, "-c", &cat_s, "--sex", "XX"];
    let out = pipe_bam_to_cli(bin, &piped, &bam_bytes)?;
    assert!(out.status.success());
    assert_eq!(String::from_utf8_lossy(&out.stderr), "");

    // A sound index of another file, here one without contigs.
    std::fs::write(dir.join("reads.bam.bai"), b"BAI\x01\0\0\0\0")?;
    let out = Command::new(bin).args(call).output()?;
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{stderr}");
    assert!(stderr.contains("lists 0 contigs, the BAM 1"), "{stderr}");

    std::fs::write(dir.join("reads.bam.bai"), b"BAI\x01\x05")?;
    for args in [&call[..], &profile] {
        let out = Command::new(bin).args(args).output()?;
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success());
        assert!(stderr.contains("reads.bam.bai' is damaged"), "{stderr}");
        assert!(stderr.contains("samtools index"), "{stderr}");
    }
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}
