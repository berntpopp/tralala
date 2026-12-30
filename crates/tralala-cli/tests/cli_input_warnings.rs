//! `call`'s warnings about its inputs: a stale index, a missing end marker, several samples in
//! one header. Each is a line on `stderr`; the run goes on and the calls do not change.

use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{Duration, SystemTime};

use tralala_io::bam::{BamContig, encode_bam_header};
use tralala_io::bgzf::write_bgzf_stream;

use crate::common;
use common::*;

struct Fixture {
    dir: PathBuf,
    fa: PathBuf,
    cat: PathBuf,
    bam: PathBuf,
}

fn fixture(tag: &str) -> Result<Fixture, Box<dyn std::error::Error>> {
    let dir = std::env::temp_dir().join(format!("tralala_warn_{tag}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let (chr4, recs) = build_synthetic_chr4_and_reads("warn")?;
    let fa = write_ref_fasta(&dir, &[("chr4", &chr4)])?;
    let (bam, cat) = (dir.join("x.bam"), dir.join("loci.trgt.bed"));
    write_single_contig_indexed_bam(&bam, "chr4", chr4.len() as u64, &recs)?;
    std::fs::write(&cat, "chr4\t2500\t2545\tID=L;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    Ok(Fixture { dir, fa, cat, bam })
}

/// `(stderr, vcf)` of a successful `call` on `reads`.
fn call(
    fx: &Fixture,
    reads: &Path,
    extra: &[&str],
) -> Result<(String, String), Box<dyn std::error::Error>> {
    let vcf = fx.dir.join("o.vcf");
    let out = Command::new(env!("CARGO_BIN_EXE_tralala"))
        .args(["call", "-t", "1", "-r"])
        .arg(reads)
        .arg("-f")
        .arg(&fx.fa)
        .arg("-c")
        .arg(&fx.cat)
        .arg("-o")
        .arg(&vcf)
        .args(extra)
        .output()?;
    let err = String::from_utf8(out.stderr)?;
    assert!(out.status.success(), "{err}");
    let body = std::fs::read_to_string(&vcf)?;
    let calls = body.lines().filter(|l| !l.starts_with("##"));
    Ok((err, calls.collect::<Vec<_>>().join("\n")))
}

fn set_time(path: &Path, t: SystemTime) -> std::io::Result<()> {
    std::fs::File::options()
        .append(true)
        .open(path)?
        .set_modified(t)
}

#[test]
fn a_stale_index_and_a_missing_end_marker_warn_and_do_not_change_the_calls() -> TestResult {
    let fx = fixture("stale")?;
    let bai = fx.dir.join("x.bam.bai");
    let (quiet, want) = call(&fx, &fx.bam, &[])?;
    assert_eq!(quiet, "");
    let now = SystemTime::now();
    set_time(&fx.bam, now)?;
    set_time(&bai, now - Duration::from_secs(60))?;
    let (err, got) = call(&fx, &fx.bam, &[])?;
    assert_eq!(err.lines().count(), 1, "{err}");
    assert!(
        err.starts_with("tralala: warning: the index '") && err.contains("is older than"),
        "{err}"
    );
    assert_eq!(got, want);

    let bytes = std::fs::read(&fx.bam)?;
    std::fs::write(&fx.bam, &bytes[..bytes.len() - 28])?;
    set_time(&fx.bam, now)?;
    set_time(&bai, now)?;
    let (err, got) = call(&fx, &fx.bam, &[])?;
    assert_eq!(err.lines().count(), 1, "{err}");
    assert!(err.contains("no end-of-file marker"), "{err}");
    assert_eq!(got, want);
    std::fs::remove_dir_all(&fx.dir)?;
    Ok(())
}

#[test]
fn several_samples_in_one_header_warn_and_name_the_one_used() -> TestResult {
    let fx = fixture("sm")?;
    // An empty stream input: the header alone decides.
    let contigs = [BamContig {
        name: "chr4".to_owned(),
        len: 9_081,
    }];
    let text = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr4\tLN:9081\n@RG\tID:1\tSM:mother\n@RG\tID:2\tSM:child\n@RG\tID:3\tSM:mother\n";
    let (mut raw, mut header) = (Vec::new(), Vec::new());
    encode_bam_header(&mut header, text, &contigs)?;
    write_bgzf_stream(&mut raw, &header, 65_280)?;
    let bam = fx.dir.join("two.bam");
    std::fs::write(&bam, raw)?;
    let (err, vcf) = call(&fx, &bam, &[])?;
    assert!(
        err.contains("names 2 samples (@RG SM: mother, child)")
            && err.contains("one sample, 'mother'"),
        "{err}"
    );
    assert!(
        vcf.lines().next().is_some_and(|l| l.ends_with("\tmother")),
        "{vcf}"
    );
    let (err, _) = call(&fx, &bam, &["--sample", "S1"])?;
    assert!(err.contains("one sample, 'S1'"), "{err}");
    std::fs::remove_dir_all(&fx.dir)?;
    Ok(())
}

/// An index of another file, or a file without reads: every locus is `NoReads`, which looks like
/// a result.
#[test]
fn no_read_at_any_locus_warns() -> Result<(), Box<dyn std::error::Error>> {
    let fx = fixture("noreads")?;
    let hint = "no read at any of the 1 loci";
    let (err, _) = call(&fx, &fx.bam, &[])?;
    assert!(!err.contains(hint), "{err}");
    let empty = fx.dir.join("empty.bam");
    write_single_contig_indexed_bam(&empty, "chr4", 9_081, &[])?;
    let (err, calls) = call(&fx, &empty, &[])?;
    assert!(calls.contains("NoReads"), "{calls}");
    assert!(err.contains(hint), "{err}");
    std::fs::remove_dir_all(&fx.dir)?;
    Ok(())
}
