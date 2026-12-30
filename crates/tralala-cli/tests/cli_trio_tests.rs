//! Integration tests for `tralala trio` CLI.

use std::fs;
use std::path::PathBuf;
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};

type Res<T> = Result<T, Box<dyn std::error::Error>>;

static NEXT_ID: AtomicU64 = AtomicU64::new(0);

fn temp_dir(tag: &str) -> Res<PathBuf> {
    let id = NEXT_ID.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!(
        "tralala-cli-trio-{tag}-{}-{id}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir)?;
    Ok(dir)
}

fn tralala_bin() -> &'static str {
    env!("CARGO_BIN_EXE_tralala")
}

fn sample_json(sample: &str, sex_val: &str, sex_src: &str, loci_json: &str) -> String {
    format!(
        r#"{{
  "schema": "tralala-call/1",
  "version": "0.9.0",
  "sample": "{sample}",
  "sex": {{"value": "{sex_val}", "source": "{sex_src}"}},
  "contigs": [["chr1", 248956422], ["chr4", 190214555], ["chr9", 138394717], ["chrX", 156040895], ["chrY", 57227415]],
  "loci": [{loci_json}]
}}"#
    )
}

fn locus_json(
    id_chr_pos: (&str, &str, u64),
    alleles: &str,
    flags: &str,
    vmut: Option<&str>,
) -> String {
    let (id, chrom, pos) = id_chr_pos;
    let rm = vmut.unwrap_or(r#"{"status":"not_evaluated","calls":[]}"#);
    format!(
        r#"{{
    "locus_id": "{id}", "chrom": "{chrom}", "pos_1based": {pos}, "end_1based": {},
    "motifs": ["CAG"], "ploidy": 2, "gq": 99, "filter": "PASS",
    "alleles": [{alleles}], "pack_gene": null, "str_band": [], "str_zyg": "unaffected",
    "str_flags": [{flags}], "biallelic_ridge": false, "both_alleles_ge": null,
    "capture_lower_bound": false, "low_support": false, "repeat_mut": {rm}
  }}"#,
        pos + 60
    )
}

fn al(repcn: u32, lo: u32, hi: u32) -> String {
    format!(
        r#"{{"repcn":{repcn},"ci_lo":{lo},"ci_hi":{hi},"allele_bp":{},"branch_id":"default"}}"#,
        repcn * 3
    )
}

fn pair(a: (u32, u32, u32), b: (u32, u32, u32)) -> String {
    format!("{},{}", al(a.0, a.1, a.2), al(b.0, b.1, b.2))
}

fn e2e_member_loci(role: &str) -> String {
    let dup_c = Some(
        r#"{"status":"detected","calls":[{"canonical_name":"X:59dupC","catalog_id":"dupC","tier":"catalog","is_pathogenic":true}]}"#,
    );
    let no_mut = Some(r#"{"status":"not_detected","calls":[]}"#);
    let (htt, c9, c9_fl, fmr1, vmut) = match role {
        "P" => (
            pair((18, 17, 19), (42, 41, 43)),
            pair((20, 19, 21), (250, 240, 260)),
            "",
            al(30, 29, 31),
            dup_c,
        ),
        "M" => (
            pair((18, 17, 19), (20, 19, 21)),
            pair((20, 19, 21), (80, 70, 90)),
            r#""LOWER_BOUND_SIZE""#,
            pair((30, 29, 31), (80, 78, 82)),
            dup_c,
        ),
        _ => (
            pair((22, 21, 23), (42, 41, 43)),
            pair((20, 19, 21), (25, 24, 26)),
            "",
            al(22, 21, 23),
            no_mut,
        ),
    };
    [
        locus_json(("HTT", "chr4", 3_074_877), &htt, "", None),
        locus_json(("C9", "chr9", 27_573_529), &c9, c9_fl, None),
        locus_json(("FXS_FMR1", "chrX", 147_912_051), &fmr1, "", None),
        locus_json(
            ("MUC1_VNTR", "chr1", 155_188_487),
            &pair((40, 38, 42), (45, 43, 47)),
            "",
            vmut,
        ),
    ]
    .join(",")
}

fn write_e2e_inputs(dir: &std::path::Path) -> Res<(PathBuf, PathBuf, PathBuf, PathBuf)> {
    let (p_path, m_path, f_path, pack) = (
        dir.join("proband.json"),
        dir.join("mother.json"),
        dir.join("father.json"),
        dir.join("htt.pack.json"),
    );
    fs::write(&pack, r#"{"id":"HTT","identity":{"gene":"HTT_PACK"}}"#)?;
    fs::write(
        &p_path,
        sample_json("PRO", "XY", "user", &e2e_member_loci("P")),
    )?;
    fs::write(
        &m_path,
        sample_json("MOT", "XX", "user", &e2e_member_loci("M")),
    )?;
    fs::write(
        &f_path,
        sample_json("FAT", "XY", "user", &e2e_member_loci("F")),
    )?;
    Ok((p_path, m_path, f_path, pack))
}

#[test]
fn top_level_help_lists_trio_and_trio_help_exits_zero() -> Res<()> {
    let top = Command::new(tralala_bin()).arg("--help").output()?;
    assert!(top.status.success());
    let top_stdout = String::from_utf8(top.stdout)?;
    assert!(
        top_stdout
            .lines()
            .any(|line| line.trim_start().starts_with("trio")),
        "expected `tralala --help` to list `trio` subcommand, got:\n{top_stdout}"
    );

    let sub = Command::new(tralala_bin())
        .args(["trio", "--help"])
        .output()?;
    assert!(sub.status.success());
    let sub_stdout = String::from_utf8(sub.stdout)?;
    for flag in ["--proband", "--mother", "--father", "--packs", "--tsv"] {
        assert!(
            sub_stdout.contains(flag),
            "expected `tralala trio --help` to mention {flag}, got:\n{sub_stdout}"
        );
    }
    Ok(())
}

#[test]
fn trio_help_and_missing_arg_errors() -> Res<()> {
    let help = Command::new(tralala_bin())
        .args(["trio", "--help"])
        .output()?;
    assert!(help.status.success());
    let stdout = String::from_utf8(help.stdout)?;
    assert!(
        stdout.contains("--proband") && stdout.contains("--mother") && stdout.contains("--father")
    );
    assert!(stdout.contains("--tsv") && !stdout.contains("--html"));

    let bad = Command::new(tralala_bin())
        .args(["trio", "--proband", "p.json"])
        .output()?;
    assert!(!bad.status.success());
    assert!(String::from_utf8(bad.stderr)?.contains("--mother"));
    Ok(())
}

#[test]
fn trio_cli_end_to_end_guards_and_packs_metadata() -> Res<()> {
    let dir = temp_dir("e2e")?;
    let (p_path, m_path, f_path, pack) = write_e2e_inputs(&dir)?;
    let tsv_path = dir.join("trio.tsv");

    let out = Command::new(tralala_bin())
        .args(["trio", "--proband"])
        .arg(&p_path)
        .arg("--mother")
        .arg(&m_path)
        .arg("--father")
        .arg(&f_path)
        .arg("-p")
        .arg(&pack)
        .arg("--tsv")
        .arg(&tsv_path)
        .output()?;
    assert!(
        out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out.stderr)
    );

    let tsv = fs::read_to_string(&tsv_path)?;
    let rows: Vec<Vec<&str>> = tsv
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect();
    assert_eq!(rows.len(), 4);
    let get = |id: &str| {
        rows.iter()
            .find(|r| r[0] == id)
            .cloned()
            .unwrap_or_default()
    };

    assert_eq!((get("HTT")[4], get("HTT")[11]), ("HTT_PACK", "CONCORDANT"));
    assert_eq!(get("C9")[11], "UNRESOLVABLE_BOUND");
    assert!(get("C9")[8].contains("70-inf"));
    assert_eq!(
        (get("FXS_FMR1")[3], get("FXS_FMR1")[11], get("FXS_FMR1")[12]),
        ("chrX", "CONCORDANT", "maternal")
    );
    assert_eq!(get("MUC1_VNTR")[14], "MATERNAL_TRANSMISSION");

    let _ = fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn trio_cli_rejects_sex_fallback_on_x_locus() -> Res<()> {
    let dir = temp_dir("fallback")?;
    let (p_path, m_path, f_path) = (dir.join("p.json"), dir.join("m.json"), dir.join("f.json"));
    let lx = locus_json(
        ("FXS_FMR1", "chrX", 147_912_051),
        &pair((30, 29, 31), (32, 31, 33)),
        "",
        None,
    );
    fs::write(&p_path, sample_json("P", "XX", "user", &lx))?;
    fs::write(&m_path, sample_json("M", "XX", "user", &lx))?;
    fs::write(&f_path, sample_json("F", "XX", "fallback", &lx))?;

    let out = Command::new(tralala_bin())
        .args(["trio", "--proband"])
        .arg(&p_path)
        .arg("--mother")
        .arg(&m_path)
        .arg("--father")
        .arg(&f_path)
        .output()?;
    assert!(
        out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8(out.stdout)?;
    let row: Vec<&str> = stdout
        .lines()
        .nth(1)
        .unwrap_or_default()
        .split('\t')
        .collect();
    assert_eq!(row[11], "UNRESOLVABLE_SEX");
    assert!(row[15].contains("SEX_FALLBACK"));

    let _ = fs::remove_dir_all(&dir);
    Ok(())
}
