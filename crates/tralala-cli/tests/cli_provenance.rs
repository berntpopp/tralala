//! `call --json` provenance: deterministic under `SOURCE_DATE_EPOCH`, opt-in full read digests,
//! and `VCF`/`TSV` untouched by either.

use std::path::Path;

use serde_json::Value;

use crate::common;
use common::*;

fn input<'a>(prov: &'a Value, role: &str) -> &'a Value {
    let inputs = prov["inputs"].as_array().map_or(&[][..], Vec::as_slice);
    inputs
        .iter()
        .find(|i| i["role"] == role)
        .unwrap_or(&Value::Null)
}

fn provenance(json: &Path) -> Result<Value, Box<dyn std::error::Error>> {
    let v: Value = serde_json::from_slice(&std::fs::read(json)?)?;
    Ok(v["provenance"].clone())
}

/// The harvested reads' length statistics are recorded.
fn assert_read_stats(stats: &Value) {
    assert!(
        stats["read_length_median"].as_u64().is_some_and(|n| n > 0),
        "{stats}"
    );
    assert!(stats["read_length_mean"].as_f64().is_some_and(|m| m > 0.0));
}

/// Stdout of `git <args>` in this checkout; `None` outside one.
fn git(args: &[&str]) -> Option<String> {
    let out = std::process::Command::new("git")
        .args(args)
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .output()
        .ok()?;
    let text = String::from_utf8_lossy(&out.stdout).trim().to_owned();
    out.status.success().then_some(text)
}

/// `git_commit` is the checkout's `HEAD` when tests run inside one (`build.rs`), with `-dirty`
/// when the crates' sources or manifests differ from it.
fn assert_git_commit(pa: &Value) {
    let sources = [
        ":(top,glob)crates/*/src/**",
        ":(top,glob)crates/*/Cargo.toml",
        ":(top,glob)crates/*/build.rs",
        ":(top)Cargo.toml",
        ":(top)Cargo.lock",
    ];
    let status = ["status", "--porcelain", "--untracked-files=no", "--"];
    let changed = git(&[&status[..], &sources[..]].concat()).is_some_and(|s| !s.is_empty());
    if let Some(head) = git(&["rev-parse", "--short", "HEAD"]) {
        let want = if changed {
            format!("{head}-dirty")
        } else {
            head
        };
        assert_eq!(
            pa["git_commit"],
            want.as_str(),
            "build.rs embeds the commit"
        );
    }
}

/// The `SOURCE_DATE_EPOCH` run `pa` (and the wall-clock run `pc`) of the `BAM` at `bam`.
fn assert_run_record(pa: &Value, pc: &Value, bam: &Path) -> TestResult {
    assert_eq!(pa["run_start"], "2023-11-14T22:13:20Z");
    assert_eq!(pa["run_end"], "2023-11-14T22:13:20Z");
    assert_eq!(pa["time_source"], "SOURCE_DATE_EPOCH");
    assert!(pc.get("time_source").is_none());
    assert_eq!(pa["tralala_version"], env!("CARGO_PKG_VERSION"));
    assert_git_commit(pa);
    assert_eq!(
        (&pa["sample"], &pa["read_group_sm"]),
        (&"BENCH_SAMPLE".into(), &"BENCH_SAMPLE".into())
    );
    let cmd = pa["command_line"].as_str().unwrap_or_default();
    assert!(
        cmd.starts_with("tralala call -r ") && cmd.contains(" -t 1 "),
        "{cmd}"
    );

    assert_read_stats(&pa["reads"]);
    let reads = input(pa, "reads");
    assert_eq!(reads["size_bytes"], std::fs::metadata(bam)?.len());
    assert!(reads["mtime"].as_str().is_some_and(|m| m.ends_with('Z')));
    assert_eq!(reads["header_sha256"].as_str().map(str::len), Some(64));
    assert!(reads.get("sha256").is_none(), "full read digest is opt-in");
    for role in ["reads_index", "reference_fai", "catalog"] {
        assert_eq!(
            input(pa, role)["sha256"].as_str().map(str::len),
            Some(64),
            "{role}"
        );
    }
    Ok(())
}

#[test]
fn provenance_is_deterministic_and_hash_inputs_changes_only_the_json() -> TestResult {
    let bin = env!("CARGO_BIN_EXE_tralala");
    let dir = std::env::temp_dir().join(format!("tralala_cli_prov_{}", std::process::id()));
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
    let paths = (bam.as_path(), fa.as_path(), cat.as_path());
    let epoch = Some("1700000000");
    let a = run_cli_call_with(bin, paths, "1", &dir.join("a"), (&[], epoch))?;
    let b = run_cli_call_with(bin, paths, "3", &dir.join("b"), (&["--hash-inputs"], epoch))?;
    let c = run_cli_call_with(bin, paths, "1", &dir.join("c"), (&[], None))?;

    for (x, y) in [(&a, &b), (&a, &c)] {
        assert_eq!(std::fs::read(&x.0)?, std::fs::read(&y.0)?, "VCF");
        assert_eq!(std::fs::read(&x.2)?, std::fs::read(&y.2)?, "TSV");
        assert_eq!(
            json_body(&std::fs::read(&x.1)?)?,
            json_body(&std::fs::read(&y.1)?)?
        );
    }

    let (pa, mut pb, pc) = (provenance(&a.1)?, provenance(&b.1)?, provenance(&c.1)?);
    assert_run_record(&pa, &pc, &bam)?;
    let reads = input(&pa, "reads");

    // --hash-inputs adds only the full read digest; the rest is thread-count invariant.
    let full = input(&pb, "reads")["sha256"].as_str().map(str::to_owned);
    assert_eq!(full.as_deref().map(str::len), Some(64));
    assert_ne!(full.as_deref(), reads["header_sha256"].as_str());
    if let Some(o) = pb.as_object_mut() {
        o.insert("command_line".into(), pa["command_line"].clone());
    }
    if let Some(r) = pb["inputs"][0].as_object_mut() {
        r.remove("sha256");
    }
    assert_eq!(pa, pb);
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}
