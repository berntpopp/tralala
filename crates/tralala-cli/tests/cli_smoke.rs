//! End-to-end binary smoke tests for `tralala`.

use std::process::Command;

#[test]
fn tralala_binary_version_and_error_exit_codes() {
    let bin = env!("CARGO_BIN_EXE_tralala");

    let ok_out = Command::new(bin).arg("version").output().unwrap();
    assert!(ok_out.status.success());
    assert_eq!(ok_out.stdout, b"tralala 0.1.0\n");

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
