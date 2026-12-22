//! Outputs of `call` and what stops a run before it starts: nothing is overwritten, nothing half
//! written is left, and `report` reads what `call` writes.

use std::ffi::{OsStr, OsString};
use std::os::unix::fs::symlink;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

mod common;
use common::*;

type R<T> = Result<T, Box<dyn std::error::Error>>;

/// A scratch directory with a small `BAM`, reference and catalogue, removed on drop.
struct Run {
    dir: PathBuf,
    bam: PathBuf,
    fa: PathBuf,
    cat: PathBuf,
}

impl Drop for Run {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

impl Run {
    fn new(tag: &str) -> R<Self> {
        let dir = std::env::temp_dir().join(format!("tralala_out_{tag}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let (chr4, recs) = build_synthetic_chr4_and_reads("read_alpha")?;
        let fa = write_ref_fasta(&dir, &[("chr4", &chr4)])?;
        let bam = dir.join("s.bam");
        write_single_contig_indexed_bam(&bam, "chr4", chr4.len() as u64, &recs)?;
        let cat = dir.join("loci.trgt.bed");
        std::fs::write(
            &cat,
            "chr4\t2500\t2545\tID=HTT_SYN;MOTIFS=CAG;STRUC=(CAG)n\n",
        )?;
        Ok(Self { dir, bam, fa, cat })
    }

    /// `call` on the fixture with `extra` arguments.
    fn call(&self, extra: &[&dyn AsRef<OsStr>]) -> R<Output> {
        self.call_reads(&self.bam, extra, Stdio::null())
    }

    fn call_reads(&self, reads: &Path, extra: &[&dyn AsRef<OsStr>], stdin: Stdio) -> R<Output> {
        let out = Command::new(env!("CARGO_BIN_EXE_tralala"))
            .args(["call", "-r"])
            .arg(reads)
            .arg("-f")
            .arg(&self.fa)
            .arg("-c")
            .arg(&self.cat)
            .args(extra)
            .stdin(stdin)
            .output()?;
        Ok(out)
    }

    /// The stderr of a [`Self::call`] that must fail.
    fn fails(&self, extra: &[&dyn AsRef<OsStr>]) -> R<String> {
        let out = self.call(extra)?;
        assert!(!out.status.success(), "the run was accepted");
        Ok(String::from_utf8(out.stderr)?)
    }

    /// `(stdout, stderr)` of a [`Self::call`] that must succeed.
    fn succeeds(&self, extra: &[&dyn AsRef<OsStr>]) -> R<(String, String)> {
        texts(self.call(extra)?)
    }

    fn path(&self, name: &str) -> PathBuf {
        self.dir.join(name)
    }

    /// The files of the directory, by name.
    fn names(&self) -> R<Vec<OsString>> {
        let mut v = Vec::new();
        for e in std::fs::read_dir(&self.dir)? {
            v.push(e?.file_name());
        }
        v.sort();
        Ok(v)
    }
}

/// `(stdout, stderr)` of a successful command.
fn texts(out: Output) -> R<(String, String)> {
    let (stdout, stderr) = (
        String::from_utf8(out.stdout)?,
        String::from_utf8(out.stderr)?,
    );
    assert!(out.status.success(), "{stderr}");
    Ok((stdout, stderr))
}

fn json_of(path: &Path) -> R<serde_json::Value> {
    Ok(serde_json::from_slice(&std::fs::read(path)?)?)
}

#[test]
fn an_output_never_overwrites_an_input_or_another_output() -> TestResult {
    let run = Run::new("clash")?;
    let before = std::fs::read(&run.bam)?;
    let link = run.path("link.vcf");
    symlink(&run.bam, &link)?;
    let err = run.fails(&[&"-o", &link])?;
    assert!(err.contains("--reads input"), "{err}");
    assert_eq!(std::fs::read(&run.bam)?, before);

    let same = run.path("x.out");
    let err = run.fails(&[&"-o", &same, &"--json", &same])?;
    assert!(err.contains("both write"), "{err}");
    assert!(!same.exists());

    let vcf = run.path("a.vcf");
    let err = run.fails(&[&"-o", &vcf, &"--tsv", &run.path("no/a.tsv")])?;
    assert!(err.contains("failed creating TSV"), "{err}");
    assert!(!vcf.exists(), "stopped before the run");
    Ok(())
}

#[test]
fn a_failed_run_leaves_the_previous_outputs_and_no_temporary_file() -> TestResult {
    let run = Run::new("fail")?;
    let vcf = run.path("a.vcf");
    std::fs::write(&vcf, "previous")?;
    let names = run.names()?;
    // The JSON device is full: the VCF was complete, but is not put in place without it.
    run.fails(&[&"-o", &vcf, &"--json", &"/dev/full"])?;
    assert_eq!(std::fs::read_to_string(&vcf)?, "previous");
    assert_eq!(run.names()?, names);
    // Devices and stdout keep working.
    let (vcf_text, _) = run.succeeds(&[&"-o", &"/dev/stdout", &"--json", &"/dev/null"])?;
    assert!(vcf_text.starts_with("##fileformat=VCF"));
    run.succeeds(&[&"-o", &vcf])?;
    assert_eq!(std::fs::read_to_string(&vcf)?, vcf_text);
    Ok(())
}

/// Reads from a pipe can be read once: the provenance must not open them again.
#[test]
fn json_works_with_reads_from_a_pipe() -> TestResult {
    let run = Run::new("pipe")?;
    let json = run.path("p.json");
    let mut cat = Command::new("cat")
        .arg(&run.bam)
        .stdout(Stdio::piped())
        .spawn()?;
    let stdin = Stdio::from(cat.stdout.take().ok_or("no pipe")?);
    let vcf = run.path("p.vcf");
    let extra: [&dyn AsRef<OsStr>; 5] = [&"-o", &vcf, &"--json", &json, &"--hash-inputs"];
    let out = run.call_reads(Path::new("/dev/stdin"), &extra, stdin)?;
    cat.wait()?;
    texts(out)?;
    let reads = &json_of(&json)?["provenance"]["inputs"][0];
    assert_eq!(reads["path"], "/dev/stdin");
    assert!(reads.get("header_sha256").is_none(), "{reads}");
    Ok(())
}

#[test]
fn loci_on_contigs_the_reads_do_not_have_are_noted() -> TestResult {
    let run = Run::new("contig")?;
    std::fs::write(
        &run.cat,
        "chr4\t2500\t2545\tID=A;MOTIFS=CAG;STRUC=(CAG)n\nchr9\t100\t130\tID=B;MOTIFS=CAG;STRUC=(CAG)n\n",
    )?;
    let fa = std::fs::read(&run.fa)?;
    let chr4 = fa.split(|b| *b == b'\n').nth(1).ok_or("no sequence")?;
    let chr9 = [make_flank(100, 1), b"CAG".repeat(10), make_flank(400, 2)].concat();
    write_ref_fasta(&run.dir, &[("chr4", chr4), ("chr9", &chr9)])?;
    let (_, err) = run.succeeds(&[&"-o", &run.path("a.vcf")])?;
    assert!(
        err.contains("1 of 2 loci lie on contigs") && err.contains("chr9"),
        "{err}"
    );
    assert_eq!(err.matches("lie on contigs").count(), 1, "{err}");
    Ok(())
}

/// The `JSON` of `call` with a read type and a sample name that needs quoting.
fn call_with_json(run: &Run) -> R<PathBuf> {
    let (vcf, json) = (run.path("a.vcf"), run.path("a.json"));
    run.succeeds(&[
        &"-o",
        &vcf,
        &"--json",
        &json,
        &"--read-evidence",
        &"--tech",
        &"sr",
        &"-s",
        &"Sample 7",
    ])?;
    Ok(json)
}

#[test]
fn json_records_the_settings_the_schema_and_the_vcf_filter() -> TestResult {
    let run = Run::new("json")?;
    let doc = json_of(&call_with_json(&run)?)?;
    assert_eq!(doc["schema"], "tralala-call/1");
    let vcf = std::fs::read_to_string(run.path("a.vcf"))?;
    let row = vcf.lines().rfind(|l| !l.starts_with('#')).ok_or("no row")?;
    assert_eq!(doc["loci"][0]["filter"].as_str(), row.split('\t').nth(6));
    let prov = &doc["provenance"];
    assert_eq!(
        (&prov["tech"], &prov["tech_source"], &prov["assay"]),
        (&"sr".into(), &"user".into(), &"auto".into())
    );
    assert!(prov.get("build").is_none(), "no pack, no build: {prov}");
    let cmd = prov["command_line"].as_str().ok_or("no command line")?;
    assert!(cmd.contains("-s 'Sample 7'"), "{cmd}");
    Ok(())
}

/// The whole path a user takes: `call --json`, then `report` on it.
#[test]
fn report_reads_what_call_writes() -> TestResult {
    let run = Run::new("report")?;
    let json = call_with_json(&run)?;
    let packs = concat!(env!("CARGO_MANIFEST_DIR"), "/../../packs");
    let report = |out: &Path, extra: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_tralala"))
            .args(["report", "-p", packs, "--json"])
            .args([json.as_path(), Path::new("-o"), out])
            .args(extra)
            .output()
    };
    let html = run.path("a.html");
    let (_, err) = texts(report(&html, &[])?)?;
    assert_eq!(err, "");
    let page = std::fs::read_to_string(&html)?;
    for want in ["HTT_SYN", "Illumina-type short reads", "build not recorded"] {
        assert!(page.contains(want), "{want}");
    }
    for wrong in ["Filters not recorded", "disease-associated"] {
        assert!(!page.contains(wrong), "{wrong}");
    }

    let (page, _) = texts(report(Path::new("-"), &["--redact"])?)?;
    let dir = run.dir.to_string_lossy();
    assert!(!page.contains("BENCH_SAMPLE") && !page.contains(&*dir));
    // The page may not replace its own input.
    let out = report(&json, &[])?;
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("overwritten"));
    Ok(())
}
