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
