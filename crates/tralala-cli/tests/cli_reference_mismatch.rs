//! Pack loci whose reference sequence is not the pack's repeat, on a reference of the right build:
//! what the outputs and the review page say, and when the run stops.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use crate::common;
use common::*;

type R<T> = Result<T, Box<dyn std::error::Error>>;

/// Start of the fixture's `CAG` tract, and of sequence without a repeat.
const TRACT0: u64 = 2500;
const ELSEWHERE0: u64 = 1200;

/// A directory with reads, a reference whose chr1 has hg38's length, and packs; removed on drop.
struct Run {
    dir: PathBuf,
    fa: PathBuf,
}

impl Drop for Run {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

impl Run {
    fn new(tag: &str) -> R<Self> {
        let dir = std::env::temp_dir().join(format!("tralala_refseq_{tag}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let (chr4, recs) = build_synthetic_chr4_and_reads("read_alpha")?;
        let chr1 = b"ACGT".repeat(250);
        let fa = write_ref_fasta(&dir, &[("chr1", &chr1), ("chr4", &chr4)])?;
        let fai = fa.with_extension("fa.fai");
        let text = std::fs::read_to_string(&fai)?.replacen("\t1000\t", "\t248956422\t", 1);
        std::fs::write(&fai, text)?;
        write_single_contig_indexed_bam(&dir.join("r.bam"), "chr4", chr4.len() as u64, &recs)?;
        std::fs::create_dir_all(dir.join("packs"))?;
        Ok(Self { dir, fa })
    }

    /// The shipped `HD_HTT` pack as `id`, its hg38 tract moved to `start0`.
    fn pack(&self, id: &str, start0: u64) -> TestResult {
        let shipped = concat!(env!("CARGO_MANIFEST_DIR"), "/../../packs/HD_HTT/pack.json");
        let mut p: serde_json::Value = serde_json::from_slice(&std::fs::read(shipped)?)?;
        p["id"] = id.into();
        p["builds"]["hg38"]["start0"] = start0.into();
        p["builds"]["hg38"]["end"] = (start0 + 45).into();
        std::fs::write(
            self.dir.join(format!("packs/{id}.json")),
            serde_json::to_vec(&p)?,
        )?;
        Ok(())
    }

    fn command(&self, args: &[&str]) -> R<Output> {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_tralala"));
        Ok(cmd.args(args).current_dir(&self.dir).output()?)
    }

    fn call(&self) -> R<Output> {
        let fa = self.fa.to_string_lossy();
        self.command(&[
            "call", "-r", "r.bam", "-f", &fa, "-p", "packs", "-o", "c.vcf", "--json", "c.json",
            "--tsv", "c.tsv",
        ])
    }
}

fn text_of(path: &Path) -> R<String> {
    Ok(std::fs::read_to_string(path)?)
}

#[test]
fn one_odd_locus_is_recorded_in_every_output_and_on_the_page() -> TestResult {
    let run = Run::new("one")?;
    run.pack("GOOD", TRACT0)?;
    run.pack("ODD", ELSEWHERE0)?;
    let out = run.call()?;
    let err = String::from_utf8(out.stderr)?;
    assert!(
        out.status.success() && err.contains("1 of 2 pack loci"),
        "{err}"
    );
    let doc: serde_json::Value = serde_json::from_str(&text_of(&run.dir.join("c.json"))?)?;
    let odd = &doc["provenance"]["reference_mismatch"];
    assert_eq!(*odd, serde_json::json!(["ODD"]));
    let vcf = text_of(&run.dir.join("c.vcf"))?;
    assert!(
        vcf.contains("\n##tralala_reference_mismatch=<Loci=\"ODD\">\n"),
        "{vcf}"
    );
    let out = run.command(&["report", "--json", "c.json", "-p", "packs", "-o", "c.html"])?;
    let err = String::from_utf8(out.stderr)?;
    assert!(out.status.success() && err.contains("(ODD)"), "{err}");
    let page = text_of(&run.dir.join("c.html"))?;
    assert!(page.contains("does not hold the pack") && page.contains("(ODD)"));

    // Nothing is added to a run without such a locus.
    std::fs::remove_file(run.dir.join("packs/ODD.json"))?;
    assert!(run.call()?.status.success());
    for name in ["c.vcf", "c.json"] {
        assert!(!text_of(&run.dir.join(name))?.contains("reference_mismatch"));
    }
    Ok(())
}

#[test]
fn a_run_in_which_no_checked_locus_fits_stops() -> TestResult {
    let run = Run::new("all")?;
    for (i, id) in ["A", "B", "C"].into_iter().enumerate() {
        run.pack(id, ELSEWHERE0 + 60 * u64::try_from(i)?)?;
    }
    let fa = run.fa.to_string_lossy().into_owned();
    let validate = run.command(&["validate-catalog", "-p", "packs", "-f", &fa])?;
    for out in [run.call()?, validate] {
        let err = String::from_utf8(out.stderr)?;
        assert!(!out.status.success(), "{err}");
        assert!(err.contains("none of the 3 pack loci"), "{err}");
    }
    assert!(!run.dir.join("c.vcf").exists());
    Ok(())
}

/// The line of locus `id` in a `VCF` or `TSV`.
fn row_of(text: &str, id: &str) -> Result<String, String> {
    let row = text.lines().find(|l| !l.starts_with('#') && l.contains(id));
    row.map(str::to_owned).ok_or_else(|| format!("no {id}"))
}

#[test]
fn the_record_at_an_odd_locus_has_a_filter_and_no_status() -> TestResult {
    let run = Run::new("record")?;
    run.pack("GOOD", TRACT0)?;
    assert!(run.call()?.status.success());
    let read = |name: &str| text_of(&run.dir.join(name));
    let alone = row_of(&read("c.vcf")?, "GOOD")?;
    assert!(!read("c.vcf")?.contains("ReferenceMismatch"));
    assert!(!read("c.tsv")?.contains("REFERENCE_MISMATCH"));

    run.pack("ODD", ELSEWHERE0)?;
    assert!(run.call()?.status.success());
    let vcf = read("c.vcf")?;
    assert_eq!(row_of(&vcf, "GOOD")?, alone);
    let odd = row_of(&vcf, "ODD")?;
    let filter = odd.split('\t').nth(6).ok_or("no FILTER")?;
    assert!(filter.split(';').any(|f| f == "ReferenceMismatch"), "{odd}");
    assert!(odd.contains("STR_ZYG=inconclusive"), "{odd}");
    let odd = row_of(&read("c.tsv")?, "ODD")?;
    assert!(odd.contains("REFERENCE_MISMATCH"), "{odd}");
    let doc: serde_json::Value = serde_json::from_str(&read("c.json")?)?;
    let loci = doc["loci"].as_array().ok_or("no loci")?;
    let odd = (loci.iter().find(|l| l["locus_id"] == "ODD")).ok_or("no ODD")?;
    assert_eq!(odd["filter"].as_str(), Some(filter));
    assert_eq!(odd["str_zyg"], "inconclusive");
    Ok(())
}
