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
        &["call", "-f", "a.fa", "-f", "b.fa"][..],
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

#[test]
fn errors_name_what_to_do() {
    let failing = |args: &[&str]| {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_tralala"));
        let out = cmd.args(args).output().unwrap();
        assert!(!out.status.success(), "accepted {args:?}");
        String::from_utf8_lossy(&out.stderr).into_owned()
    };
    let packs = concat!(env!("CARGO_MANIFEST_DIR"), "/../../packs");
    let err = failing(&["validate-catalog", "-p", packs, "-b", "hg20"]);
    assert!(
        err.contains("build 'hg20'") && err.contains("hg19, hg38, t2t"),
        "{err}"
    );
    assert!(!err.contains("skipping pack"), "one error, not 78 notes");
    let one = format!("{packs}/HD_HTT/pack.json");
    let err = failing(&["validate-catalog", "-p", &one, "-b", "hg20"]);
    assert!(err.contains("its builds: hg19, hg38, t2t"), "{err}");

    let dir = std::env::temp_dir().join(format!("tralala_smoke_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (gz, fa) = (dir.join("a.bed.gz"), dir.join("a.fa"));
    std::fs::write(&gz, [0x1f, 0x8b, 8, 0]).unwrap();
    std::fs::write(&fa, ">c\nACGT\n").unwrap();
    let (gz, fa) = (gz.to_str().unwrap(), fa.to_str().unwrap());
    let err = failing(&["validate-catalog", "-c", gz]);
    assert!(err.contains("gzip-compressed"), "{err}");
    let err = failing(&["validate-catalog", "-p", packs, "-f", fa]);
    assert!(err.contains("samtools faidx"), "{err}");
    std::fs::remove_dir_all(&dir).unwrap();
}

/// A motif of the reference's other strand is called on nothing: `validate-catalog` says so,
/// and leaves a `-` line alone whose motif is the reference's.
#[test]
fn a_motif_on_the_other_strand_is_warned_of() {
    let bin = env!("CARGO_BIN_EXE_tralala");
    let dir = std::env::temp_dir().join(format!("tralala_strand_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let seq = [b"T".repeat(1500), b"CAG".repeat(20), b"G".repeat(1500)].concat();
    let fa = dir.join("s.fa");
    std::fs::write(&fa, [b">chr1\n".as_slice(), &seq, b"\n"].concat()).unwrap();
    std::fs::write(dir.join("s.fa.fai"), "chr1\t3060\t6\t3060\t3061\n").unwrap();
    for (motif, warned) in [("CTG", true), ("CAG", false)] {
        let bed = dir.join(format!("{motif}.bed"));
        std::fs::write(&bed, format!("chr1\t1500\t1560\tHTT\t{motif}\t-\n")).unwrap();
        let out = Command::new(bin)
            .args(["validate-catalog", "-c"])
            .arg(&bed)
            .arg("-f")
            .arg(&fa)
            .output()
            .unwrap();
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "{err}");
        assert_eq!(
            err.contains("warning: locus 'HTT'"),
            warned,
            "{motif}: {err}"
        );
    }
    std::fs::remove_dir_all(&dir).unwrap();
}
