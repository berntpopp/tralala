//! Helpers of this workspace's tests (`test-support` feature): running `samtools`.

use std::ffi::OsStr;
use std::io::{Error, Result, Write as _};
use std::process::Command;

/// Set to `1` (CI does) to make a missing `samtools` fail the tests that need it.
pub const REQUIRE_SAMTOOLS: &str = "TRALALA_REQUIRE_SAMTOOLS";

/// Whether the test `name` can run `samtools`. Without the program the test is to be skipped:
/// `Ok(false)` after a line on `stderr`, which the test harness does not capture, or an error
/// when [`REQUIRE_SAMTOOLS`] is `1`.
pub fn samtools_ready(name: &str) -> Result<bool> {
    let found = Command::new("samtools")
        .arg("--version")
        .output()
        .is_ok_and(|o| o.status.success());
    let required = std::env::var_os(REQUIRE_SAMTOOLS).is_some_and(|v| v == "1");
    samtools_or_skip(name, found, required)
}

fn samtools_or_skip(name: &str, found: bool, required: bool) -> Result<bool> {
    if !found && required {
        return Err(Error::other(format!(
            "{name} needs samtools, which is not installed ({REQUIRE_SAMTOOLS}=1)"
        )));
    }
    if !found {
        writeln!(
            std::io::stderr(),
            "SKIPPED {name}: samtools is not installed"
        )?;
    }
    Ok(found)
}

/// Runs `samtools` with `args`; an error with its `stderr` when it fails.
pub fn samtools<S: AsRef<OsStr>>(args: &[S]) -> Result<()> {
    samtools_stdout(args).map(|_| ())
}

/// What `samtools` with `args` writes to `stdout`; an error as [`samtools`].
pub fn samtools_stdout<S: AsRef<OsStr>>(args: &[S]) -> Result<Vec<u8>> {
    let out = Command::new("samtools").args(args).output()?;
    if out.status.success() {
        return Ok(out.stdout);
    }
    Err(Error::other(format!(
        "samtools: {}",
        String::from_utf8_lossy(&out.stderr).trim()
    )))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_missing_samtools_skips_the_test_or_fails_it_when_required() -> Result<()> {
        assert!(samtools_or_skip("t", true, true)?);
        assert!(samtools_or_skip("t", true, false)?);
        assert!(!samtools_or_skip("t", false, false)?);
        let err = samtools_or_skip("t", false, true).map_err(|e| e.to_string());
        assert_eq!(
            err,
            Err("t needs samtools, which is not installed (TRALALA_REQUIRE_SAMTOOLS=1)".to_owned())
        );
        Ok(())
    }
}
