//! `tralala call -r a.bam -r b.bam`: several indexed inputs of one sample, pooled (#77).

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use tralala_io::bam::BamRecord;

use crate::common;
use common::*;

struct Fixture {
    dir: PathBuf,
    fa: PathBuf,
    cat: PathBuf,
}

/// `full.bam` holds every read; `a.bam` and `b.bam` split them by template; `c.bam` names a
/// chr4 one base longer (another reference).
fn fixture(tag: &str) -> Result<Fixture, Box<dyn std::error::Error>> {
    let dir = std::env::temp_dir().join(format!("tralala_multi_{tag}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let (chr4, recs) = build_synthetic_chr4_and_reads("pool")?;
    let fa = write_ref_fasta(&dir, &[("chr4", &chr4)])?;
    let len = chr4.len() as u64;
    let odd = |r: &BamRecord| r.qname.iter().map(|&b| u32::from(b)).sum::<u32>() % 2 == 1;
    let (a, b): (Vec<BamRecord>, Vec<BamRecord>) = recs.iter().cloned().partition(|r| odd(r));
    assert!(!a.is_empty() && !b.is_empty());
    write_single_contig_indexed_bam(&dir.join("full.bam"), "chr4", len, &recs)?;
    write_single_contig_indexed_bam(&dir.join("a.bam"), "chr4", len, &a)?;
    write_single_contig_indexed_bam(&dir.join("b.bam"), "chr4", len, &b)?;
    write_single_contig_indexed_bam(&dir.join("c.bam"), "chr4", len + 1, &b)?;
    let cat = dir.join("loci.trgt.bed");
    std::fs::write(
        &cat,
        "chr4\t2500\t2545\tID=HTT_SYN;MOTIFS=CAG;STRUC=(CAG)n\n\
         chr4\t6545\t6581\tID=DM1_SYN;MOTIFS=CTG;STRUC=(CTG)n\n",
    )?;
    Ok(Fixture { dir, fa, cat })
}

/// Runs `call` on `reads` (each one `-r`), writing `<out>.vcf` and `<out>.tsv`.
fn call(fx: &Fixture, reads: &[&str], out: &str) -> std::io::Result<Output> {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_tralala"));
    cmd.arg("call");
    for r in reads {
        cmd.arg("-r").arg(fx.dir.join(r));
    }
    cmd.arg("-f")
        .arg(&fx.fa)
        .arg("-c")
        .arg(&fx.cat)
        .arg("-o")
        .arg(fx.dir.join(format!("{out}.vcf")))
        .arg("--tsv")
        .arg(fx.dir.join(format!("{out}.tsv")))
        .env_remove("SOURCE_DATE_EPOCH")
        .output()
}

fn read(dir: &Path, name: &str) -> std::io::Result<String> {
    std::fs::read_to_string(dir.join(name))
}

/// The `VCF` without its `##tralala_inputs=` line.
fn without_inputs_line(vcf: &str) -> String {
    vcf.lines()
        .filter(|l| !l.starts_with("##tralala_inputs="))
        .flat_map(|l| [l, "\n"])
        .collect()
}

fn assert_ok(out: &Output) {
    assert!(
        out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out.stderr)
    );
}

#[test]
fn split_inputs_call_as_one_bam_in_any_order() -> TestResult {
    let fx = fixture("split")?;
    let full = call(&fx, &["full.bam"], "full")?;
    assert_ok(&full);
    assert_eq!(full.stderr, b"");
    let ab = call(&fx, &["a.bam", "b.bam"], "ab")?;
    assert_ok(&ab);
    assert_eq!(String::from_utf8_lossy(&ab.stderr), "");
    assert_ok(&call(&fx, &["b.bam", "a.bam"], "ba")?);

    let (vcf_full, vcf_ab) = (read(&fx.dir, "full.vcf")?, read(&fx.dir, "ab.vcf")?);
    // One input keeps today's header; pooled inputs are listed, sorted.
    assert!(!vcf_full.contains("##tralala_inputs="));
    assert!(vcf_ab.contains("\n##tralala_inputs=<a.bam,b.bam>\n"));
    assert!(vcf_full.contains("15/26:"));
    assert_eq!(without_inputs_line(&vcf_ab), vcf_full);
    assert_eq!(read(&fx.dir, "ab.tsv")?, read(&fx.dir, "full.tsv")?);
    // Input order changes nothing (the sample name is the same SM here).
    assert_eq!(read(&fx.dir, "ba.vcf")?, vcf_ab);
    assert_eq!(read(&fx.dir, "ba.tsv")?, read(&fx.dir, "ab.tsv")?);
    let _ = std::fs::remove_dir_all(&fx.dir);
    Ok(())
}

#[test]
fn the_same_bam_twice_counts_once_and_warns() -> TestResult {
    let fx = fixture("twice")?;
    assert_ok(&call(&fx, &["full.bam"], "once")?);
    let twice = call(&fx, &["full.bam", "full.bam"], "twice")?;
    assert_ok(&twice);
    let err = String::from_utf8_lossy(&twice.stderr);
    assert!(
        err.contains("warning") && err.contains("duplicate"),
        "{err}"
    );
    let vcf_twice = read(&fx.dir, "twice.vcf")?;
    assert_eq!(without_inputs_line(&vcf_twice), read(&fx.dir, "once.vcf")?);
    assert_eq!(read(&fx.dir, "twice.tsv")?, read(&fx.dir, "once.tsv")?);
    let _ = std::fs::remove_dir_all(&fx.dir);
    Ok(())
}

#[test]
fn mismatched_references_and_stdin_with_more_inputs_are_errors() -> TestResult {
    let fx = fixture("bad")?;
    let mismatch = call(&fx, &["full.bam", "c.bam"], "mismatch")?;
    assert!(!mismatch.status.success());
    let err = String::from_utf8_lossy(&mismatch.stderr);
    assert!(err.contains("reference contigs"), "{err}");

    let out = Command::new(env!("CARGO_BIN_EXE_tralala"))
        .args([
            "call", "-r", "-", "-r", "a.bam", "-f", "x.fa", "-c", "x.bed",
        ])
        .output()?;
    assert!(!out.status.success());
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains("stdin"), "{err}");
    let _ = std::fs::remove_dir_all(&fx.dir);
    Ok(())
}

#[cfg(feature = "cram")]
#[test]
fn split_cram_inputs_call_as_one_cram() -> TestResult {
    if !tralala_io::test_support::samtools_ready("pooled CRAM CLI test")? {
        return Ok(());
    }
    let fx = fixture("cram")?;
    for name in ["full", "a", "b"] {
        let bam = fx.dir.join(format!("{name}.bam"));
        let cram = fx.dir.join(format!("{name}.cram"));
        tralala_io::test_support::samtools(&[
            "view".as_ref(),
            "-C".as_ref(),
            "-T".as_ref(),
            fx.fa.as_os_str(),
            "-o".as_ref(),
            cram.as_os_str(),
            bam.as_os_str(),
        ])?;
        tralala_io::test_support::samtools(&["index".as_ref(), cram.as_os_str()])?;
    }
    let full = call(&fx, &["full.cram"], "full_cram")?;
    assert_ok(&full);
    let ab = call(&fx, &["a.cram", "b.cram"], "ab_cram")?;
    assert_ok(&ab);
    assert_eq!(
        without_inputs_line(&read(&fx.dir, "ab_cram.vcf")?),
        read(&fx.dir, "full_cram.vcf")?
    );
    assert_eq!(
        read(&fx.dir, "ab_cram.tsv")?,
        read(&fx.dir, "full_cram.tsv")?
    );
    let _ = std::fs::remove_dir_all(&fx.dir);
    Ok(())
}
