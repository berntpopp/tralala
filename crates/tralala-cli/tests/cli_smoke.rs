//! End-to-end binary smoke tests for `tralala`.

use std::process::Command;

#[test]
fn tralala_binary_version_and_error_exit_codes() {
    let bin = env!("CARGO_BIN_EXE_tralala");

    let ok_out = Command::new(bin).arg("version").output().unwrap();
    assert!(ok_out.status.success());
    assert_eq!(
        ok_out.stdout,
        concat!("tralala ", env!("CARGO_PKG_VERSION"), "\n").as_bytes()
    );

    let err_out = Command::new(bin).arg("bad-cmd").output().unwrap();
    assert!(!err_out.status.success());
    assert!(String::from_utf8_lossy(&err_out.stderr).contains("error:"));
}

#[test]
fn call_max_long_reads_flag_parses_and_rejects_garbage() {
    let bin = env!("CARGO_BIN_EXE_tralala");
    let help = Command::new(bin).args(["call", "--help"]).output().unwrap();
    assert!(String::from_utf8_lossy(&help.stdout).contains("--max-long-reads"));

    for bad in ["abc", "-5", "1.5", ""] {
        let out = Command::new(bin)
            .args(["call", "--max-long-reads", bad])
            .output()
            .unwrap();
        assert!(!out.status.success(), "accepted {bad:?}");
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(err.contains("invalid --max-long-reads"), "{bad:?}: {err}");
    }

    // A valid value parses; failure moves on to the missing-input check.
    for ok in ["0", "250"] {
        let out = Command::new(bin)
            .args(["call", "--max-long-reads", ok])
            .output()
            .unwrap();
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains("missing input reads"));
    }
}

#[test]
fn repeated_path_flags_are_rejected_instead_of_last_wins() {
    let bin = env!("CARGO_BIN_EXE_tralala");
    for args in [
        &["call", "-r", "a.bam", "--reads", "b.bam"][..],
        &["call", "-f", "a.fa", "-f", "b.fa"],
        &["call", "-p", "a", "--packs", "b"],
        &["call", "-c", "a.bed", "-c", "b.bed"],
        &["call", "--fastq", "a.fq", "--fastq", "b.fq"],
        &["validate-catalog", "-c", "a.bed", "--catalog", "b.bed"],
        &["profile", "-r", "a.bam", "-r", "b.bam"],
    ] {
        let out = Command::new(bin).args(args).output().unwrap();
        assert!(!out.status.success(), "accepted {args:?}");
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(err.contains("given more than once"), "{args:?}: {err}");
    }
}

#[test]
fn pack_dir_skips_packs_without_the_build_but_a_single_pack_file_errors() {
    let bin = env!("CARGO_BIN_EXE_tralala");
    let packs = concat!(env!("CARGO_MANIFEST_DIR"), "/../../packs");
    let out = Command::new(bin)
        .args(["validate-catalog", "-p", packs, "-b", "hg19"])
        .output()
        .unwrap();
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{err}");
    assert!(
        err.contains("skipping pack") && err.contains("NIID_NOTCH2NLC"),
        "{err}"
    );
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(stdout.contains("HD_HTT") && !stdout.contains("NIID_NOTCH2NLC"));

    let single = format!("{packs}/NIID_NOTCH2NLC/pack.json");
    let out = Command::new(bin)
        .args(["validate-catalog", "-p", &single, "-b", "hg19"])
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("lacks build 'hg19'"));
}

#[test]
fn read_evidence_without_json_is_rejected() {
    let bin = env!("CARGO_BIN_EXE_tralala");
    let base = [
        "call",
        "-r",
        "a.bam",
        "-f",
        "a.fa",
        "-p",
        "packs",
        "--read-evidence",
    ];
    let out = Command::new(bin).args(base).output().unwrap();
    assert!(!out.status.success());
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains("--read-evidence needs --json"), "{err}");
}
