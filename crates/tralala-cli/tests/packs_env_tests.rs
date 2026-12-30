//! Guarded `$TRALALA_PACKS` fallback tests for `call`, `validate-catalog`, `sinks`, and `report`.

use std::path::{Path, PathBuf};
use std::process::Command;

use serde_json::Value;

use crate::common;
use common::{
    TestResult, build_synthetic_chr4_and_reads, write_ref_fasta, write_single_contig_indexed_bam,
};

type Res<T> = Result<T, Box<dyn std::error::Error>>;

struct PackProvenance {
    packs: Vec<(String, String)>,
    digest: Option<String>,
}

struct Fixture {
    dir: PathBuf,
    bam: PathBuf,
    fa: PathBuf,
    env_packs: PathBuf,
    explicit_packs: PathBuf,
    catalog: PathBuf,
}

impl Fixture {
    fn new(tag: &str) -> Res<Self> {
        let dir =
            std::env::temp_dir().join(format!("tralala_packs_env_{tag}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let (chr4, recs) = build_synthetic_chr4_and_reads("packs_env")?;
        let fa = write_ref_fasta(&dir, &[("chr4", &chr4)])?;
        let bam = dir.join("s.bam");
        write_single_contig_indexed_bam(&bam, "chr4", chr4.len() as u64, &recs)?;

        let env_packs = dir.join("env_packs");
        write_moved_pack(&env_packs, "ENV_PACK", 2_500, 2_545)?;
        let explicit_packs = dir.join("explicit_packs");
        write_moved_pack(&explicit_packs, "EXPLICIT_PACK", 2_500, 2_545)?;

        let catalog = dir.join("custom.trgt.bed");
        std::fs::write(
            &catalog,
            "chr4\t6545\t6581\tID=CAT_ONLY;MOTIFS=CTG;STRUC=(CTG)n\n",
        )?;

        Ok(Self {
            dir,
            bam,
            fa,
            env_packs,
            explicit_packs,
            catalog,
        })
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

/// Copies a shipped autosomal `CAG` pack to `dir/<id>/pack.json`, moved to `chr4:[start, end)`.
fn write_moved_pack(dir: &Path, id: &str, start: usize, end: usize) -> TestResult {
    let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../packs/DRPLA_ATN1/pack.json");
    let mut json: Value = serde_json::from_str(&std::fs::read_to_string(src)?)?;
    json["id"] = id.into();
    json["builds"] = serde_json::json!({
        "hg38": { "chrom": "chr4", "start0": start, "end": end }
    });
    let pack_dir = dir.join(id);
    std::fs::create_dir_all(&pack_dir)?;
    std::fs::write(pack_dir.join("pack.json"), json.to_string())?;
    Ok(())
}

fn locus_ids(json_path: &Path) -> Res<Vec<String>> {
    let v: Value = serde_json::from_slice(&std::fs::read(json_path)?)?;
    let ids = v["loci"]
        .as_array()
        .ok_or("missing loci array")?
        .iter()
        .filter_map(|l| l["locus_id"].as_str().map(str::to_owned))
        .collect();
    Ok(ids)
}

fn pack_inputs(json_path: &Path) -> Res<PackProvenance> {
    let v: Value = serde_json::from_slice(&std::fs::read(json_path)?)?;
    let prov = &v["provenance"];
    let packs = prov["inputs"]
        .as_array()
        .ok_or("missing provenance.inputs")?
        .iter()
        .filter(|i| i["role"] == "pack")
        .map(|i| {
            (
                i["id"].as_str().unwrap_or_default().to_owned(),
                i["sha256"].as_str().unwrap_or_default().to_owned(),
            )
        })
        .collect();
    let digest = prov["packs_sha256"].as_str().map(str::to_owned);
    Ok(PackProvenance { packs, digest })
}

#[test]
fn tralala_packs_env_activates_when_packs_and_catalog_omitted_and_records_provenance() -> TestResult
{
    let bin = env!("CARGO_BIN_EXE_tralala");
    let fx = Fixture::new("activate")?;
    let (vcf, json, html) = (
        fx.dir.join("out.vcf"),
        fx.dir.join("out.json"),
        fx.dir.join("out.html"),
    );

    let call = Command::new(bin)
        .args(["call", "-r"])
        .arg(&fx.bam)
        .arg("-f")
        .arg(&fx.fa)
        .args(["--no-irr-sinks", "-o"])
        .arg(&vcf)
        .arg("--json")
        .arg(&json)
        .env("TRALALA_PACKS", &fx.env_packs)
        .output()?;
    assert!(
        call.status.success(),
        "call stderr: {}",
        String::from_utf8_lossy(&call.stderr)
    );
    assert_eq!(locus_ids(&json)?, vec!["ENV_PACK"]);

    let prov = pack_inputs(&json)?;
    assert_eq!(prov.packs.len(), 1, "expected 1 pack in provenance.inputs");
    assert_eq!(prov.packs[0].0, "ENV_PACK");
    assert_eq!(
        prov.packs[0].1.len(),
        64,
        "pack sha256 must be 64 hex chars"
    );
    assert_eq!(prov.digest.as_deref().map(str::len), Some(64));

    let rep = Command::new(bin)
        .args(["report", "--json"])
        .arg(&json)
        .arg("-o")
        .arg(&html)
        .env("TRALALA_PACKS", &fx.env_packs)
        .output()?;
    assert!(
        rep.status.success(),
        "{}",
        String::from_utf8_lossy(&rep.stderr)
    );
    assert!(std::fs::read_to_string(&html)?.contains("ENV_PACK"));
    Ok(())
}

#[test]
fn tralala_packs_env_activates_for_validate_catalog_and_sinks() -> TestResult {
    let bin = env!("CARGO_BIN_EXE_tralala");
    let fx = Fixture::new("val_sinks")?;

    let val = Command::new(bin)
        .arg("validate-catalog")
        .env("TRALALA_PACKS", &fx.env_packs)
        .output()?;
    assert!(
        val.status.success(),
        "{}",
        String::from_utf8_lossy(&val.stderr)
    );
    assert!(String::from_utf8_lossy(&val.stdout).contains("ENV_PACK"));

    let sinks = Command::new(bin)
        .args(["sinks", "-f"])
        .arg(&fx.fa)
        .env("TRALALA_PACKS", &fx.env_packs)
        .output()?;
    assert!(
        sinks.status.success(),
        "{}",
        String::from_utf8_lossy(&sinks.stderr)
    );
    Ok(())
}

#[test]
fn catalog_flag_suppresses_tralala_packs_env() -> TestResult {
    let bin = env!("CARGO_BIN_EXE_tralala");
    let fx = Fixture::new("catalog_guard")?;
    let (vcf, json) = (fx.dir.join("cat.vcf"), fx.dir.join("cat.json"));

    let call = Command::new(bin)
        .args(["call", "-r"])
        .arg(&fx.bam)
        .arg("-f")
        .arg(&fx.fa)
        .arg("-c")
        .arg(&fx.catalog)
        .args(["--no-irr-sinks", "-o"])
        .arg(&vcf)
        .arg("--json")
        .arg(&json)
        .env("TRALALA_PACKS", &fx.env_packs)
        .output()?;
    assert!(
        call.status.success(),
        "{}",
        String::from_utf8_lossy(&call.stderr)
    );
    assert_eq!(locus_ids(&json)?, vec!["CAT_ONLY"]);

    let prov = pack_inputs(&json)?;
    assert!(
        prov.packs.is_empty(),
        "expected 0 packs when -c is set: {:?}",
        prov.packs
    );
    assert!(
        prov.digest.is_none(),
        "expected no packs_sha256 when -c is set"
    );

    let val = Command::new(bin)
        .args(["validate-catalog", "-c"])
        .arg(&fx.catalog)
        .env("TRALALA_PACKS", &fx.env_packs)
        .output()?;
    assert!(
        val.status.success(),
        "{}",
        String::from_utf8_lossy(&val.stderr)
    );
    let val_out = String::from_utf8_lossy(&val.stdout);
    assert!(val_out.contains("CAT_ONLY") && !val_out.contains("ENV_PACK"));
    Ok(())
}

#[test]
fn sinks_all_motifs_suppresses_tralala_packs_env() -> TestResult {
    let bin = env!("CARGO_BIN_EXE_tralala");
    let fx = Fixture::new("sinks_guard")?;
    let sinks = Command::new(bin)
        .args(["sinks", "-f"])
        .arg(&fx.fa)
        .args(["--all-motifs-up-to", "1"])
        .env("TRALALA_PACKS", fx.dir.join("does-not-exist"))
        .output()?;
    assert!(
        sinks.status.success(),
        "{}",
        String::from_utf8_lossy(&sinks.stderr)
    );
    Ok(())
}

#[test]
fn explicit_packs_flag_overrides_tralala_packs_env() -> TestResult {
    let bin = env!("CARGO_BIN_EXE_tralala");
    let fx = Fixture::new("override")?;
    let (vcf, json, html) = (
        fx.dir.join("exp.vcf"),
        fx.dir.join("exp.json"),
        fx.dir.join("exp.html"),
    );

    let call = Command::new(bin)
        .args(["call", "-r"])
        .arg(&fx.bam)
        .arg("-f")
        .arg(&fx.fa)
        .arg("-p")
        .arg(&fx.explicit_packs)
        .args(["--no-irr-sinks", "-o"])
        .arg(&vcf)
        .arg("--json")
        .arg(&json)
        .env("TRALALA_PACKS", &fx.env_packs)
        .output()?;
    assert!(
        call.status.success(),
        "{}",
        String::from_utf8_lossy(&call.stderr)
    );
    assert_eq!(locus_ids(&json)?, vec!["EXPLICIT_PACK"]);

    let prov = pack_inputs(&json)?;
    assert_eq!(prov.packs.len(), 1);
    assert_eq!(prov.packs[0].0, "EXPLICIT_PACK");

    let rep = Command::new(bin)
        .args(["report", "--json"])
        .arg(&json)
        .arg("-p")
        .arg(&fx.explicit_packs)
        .arg("-o")
        .arg(&html)
        .env("TRALALA_PACKS", fx.dir.join("does-not-exist"))
        .output()?;
    assert!(
        rep.status.success(),
        "{}",
        String::from_utf8_lossy(&rep.stderr)
    );
    assert!(std::fs::read_to_string(&html)?.contains("EXPLICIT_PACK"));
    Ok(())
}

#[test]
fn unset_or_empty_tralala_packs_requires_explicit_source() -> TestResult {
    let bin = env!("CARGO_BIN_EXE_tralala");
    let fx = Fixture::new("empty")?;

    for env_val in [None, Some("")] {
        let run = |args: &[&str]| {
            let mut cmd = Command::new(bin);
            cmd.args(args).env_remove("TRALALA_PACKS");
            if let Some(v) = env_val {
                cmd.env("TRALALA_PACKS", v);
            }
            cmd.output()
        };
        let call = run(&[
            "call",
            "-r",
            fx.bam.to_str().ok_or("utf8")?,
            "-f",
            fx.fa.to_str().ok_or("utf8")?,
        ])?;
        assert!(!call.status.success());
        assert!(String::from_utf8_lossy(&call.stderr).contains("missing locus definitions"));

        let val = run(&["validate-catalog"])?;
        assert!(!val.status.success());

        let rep = run(&["report", "--json", "a.json", "-o", "a.html"])?;
        assert!(!rep.status.success());
        assert!(String::from_utf8_lossy(&rep.stderr).contains("missing required --packs"));
    }
    Ok(())
}

/// Copies (or hard-links) the compiled `tralala` binary into `<prefix>/bin/tralala`.
fn stage_prefix_bin(prefix: &Path) -> Res<PathBuf> {
    let bin_dir = prefix.join("bin");
    std::fs::create_dir_all(&bin_dir)?;
    let dst = bin_dir.join(if cfg!(windows) {
        "tralala.exe"
    } else {
        "tralala"
    });
    let src = Path::new(env!("CARGO_BIN_EXE_tralala"));
    if std::fs::hard_link(src, &dst).is_err() {
        std::fs::copy(src, &dst)?;
    }
    Ok(dst)
}

/// Runs `<bin> call` on `fx` writing `<tag>.vcf` and `<tag>.json`, returning the JSON path.
fn call_with_env_packs(
    bin: &Path,
    fx: &Fixture,
    tag: &str,
    env_packs: Option<&Path>,
) -> Res<PathBuf> {
    let (vcf, json) = (
        fx.dir.join(format!("{tag}.vcf")),
        fx.dir.join(format!("{tag}.json")),
    );
    let mut cmd = Command::new(bin);
    cmd.args(["call", "-r"])
        .arg(&fx.bam)
        .arg("-f")
        .arg(&fx.fa)
        .args(["--no-irr-sinks", "-o"])
        .arg(&vcf)
        .arg("--json")
        .arg(&json)
        .env_remove("TRALALA_PACKS");
    if let Some(p) = env_packs {
        cmd.env("TRALALA_PACKS", p);
    }
    let out = cmd.output()?;
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    Ok(json)
}

#[test]
fn exe_relative_share_packs_autodiscovery_and_precedence() -> TestResult {
    let fx = Fixture::new("share_packs")?;
    let prefix = fx.dir.join("prefix");
    let bin = stage_prefix_bin(&prefix)?;
    let share_packs = prefix.join("share").join("tralala").join("packs");
    write_moved_pack(&share_packs, "SHARE_PACK", 2_500, 2_545)?;

    let json = call_with_env_packs(&bin, &fx, "share", None)?;
    assert_eq!(locus_ids(&json)?, vec!["SHARE_PACK"]);
    let prov = pack_inputs(&json)?;
    assert_eq!(prov.packs.len(), 1);
    assert_eq!(prov.packs[0].0, "SHARE_PACK");

    let val = Command::new(&bin)
        .arg("validate-catalog")
        .env_remove("TRALALA_PACKS")
        .output()?;
    assert!(
        val.status.success(),
        "{}",
        String::from_utf8_lossy(&val.stderr)
    );
    assert!(String::from_utf8_lossy(&val.stdout).contains("SHARE_PACK"));

    let html = fx.dir.join("share.html");
    let rep = Command::new(&bin)
        .args(["report", "--json"])
        .arg(&json)
        .arg("-o")
        .arg(&html)
        .env_remove("TRALALA_PACKS")
        .output()?;
    assert!(
        rep.status.success(),
        "{}",
        String::from_utf8_lossy(&rep.stderr)
    );
    assert!(std::fs::read_to_string(&html)?.contains("SHARE_PACK"));

    let env_json = call_with_env_packs(&bin, &fx, "env_over_share", Some(&fx.env_packs))?;
    assert_eq!(locus_ids(&env_json)?, vec!["ENV_PACK"]);
    Ok(())
}

#[test]
fn catalog_flag_suppresses_exe_relative_share_packs() -> TestResult {
    let fx = Fixture::new("share_cat_guard")?;
    let prefix = fx.dir.join("prefix");
    let bin = stage_prefix_bin(&prefix)?;
    let share_packs = prefix.join("share").join("tralala").join("packs");
    write_moved_pack(&share_packs, "SHARE_PACK", 2_500, 2_545)?;

    let (vcf, json) = (fx.dir.join("cat.vcf"), fx.dir.join("cat.json"));
    let call = Command::new(&bin)
        .args(["call", "-r"])
        .arg(&fx.bam)
        .arg("-f")
        .arg(&fx.fa)
        .arg("-c")
        .arg(&fx.catalog)
        .args(["--no-irr-sinks", "-o"])
        .arg(&vcf)
        .arg("--json")
        .arg(&json)
        .env_remove("TRALALA_PACKS")
        .output()?;
    assert!(
        call.status.success(),
        "{}",
        String::from_utf8_lossy(&call.stderr)
    );
    assert_eq!(locus_ids(&json)?, vec!["CAT_ONLY"]);
    let prov = pack_inputs(&json)?;
    assert!(
        prov.packs.is_empty(),
        "expected 0 bundled packs: {:?}",
        prov.packs
    );
    assert!(
        prov.digest.is_none(),
        "expected no packs_sha256 when -c is set"
    );

    let val = Command::new(&bin)
        .args(["validate-catalog", "-c"])
        .arg(&fx.catalog)
        .env_remove("TRALALA_PACKS")
        .output()?;
    assert!(
        val.status.success(),
        "{}",
        String::from_utf8_lossy(&val.stderr)
    );
    let val_out = String::from_utf8_lossy(&val.stdout);
    assert!(val_out.contains("CAT_ONLY") && !val_out.contains("SHARE_PACK"));
    Ok(())
}
