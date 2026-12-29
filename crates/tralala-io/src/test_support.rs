//! Helpers of this workspace's tests (`test-support` feature): running `samtools` and `bcftools`.

use std::ffi::OsStr;
use std::io::{Error, Result, Write as _};
use std::process::Command;

/// Set to `1` (CI does) to make a missing `samtools` fail the tests that need it.
pub const REQUIRE_SAMTOOLS: &str = "TRALALA_REQUIRE_SAMTOOLS";

/// Set to `1` (CI does) to make a missing `bcftools` fail the tests that need it.
pub const REQUIRE_BCFTOOLS: &str = "TRALALA_REQUIRE_BCFTOOLS";

/// Whether the test `name` can run `samtools`. Without the program the test is to be skipped:
/// `Ok(false)` after a line on `stderr`, which the test harness does not capture, or an error
/// when [`REQUIRE_SAMTOOLS`] is `1`.
pub fn samtools_ready(name: &str) -> Result<bool> {
    tool_ready(name, "samtools", REQUIRE_SAMTOOLS)
}

/// Whether the test `name` can run `bcftools`. Without the program the test is to be skipped:
/// `Ok(false)` after a line on `stderr`, which the test harness does not capture, or an error
/// when [`REQUIRE_BCFTOOLS`] is `1`.
pub fn bcftools_ready(name: &str) -> Result<bool> {
    tool_ready(name, "bcftools", REQUIRE_BCFTOOLS)
}

fn tool_ready(name: &str, program: &str, env_var: &str) -> Result<bool> {
    let found = Command::new(program)
        .arg("--version")
        .output()
        .is_ok_and(|o| o.status.success());
    let required = std::env::var_os(env_var).is_some_and(|v| v == "1");
    tool_or_skip(name, program, env_var, found, required)
}

fn tool_or_skip(
    name: &str,
    program: &str,
    env_var: &str,
    found: bool,
    required: bool,
) -> Result<bool> {
    if !found && required {
        return Err(Error::other(format!(
            "{name} needs {program}, which is not installed ({env_var}=1)"
        )));
    }
    if !found {
        writeln!(
            std::io::stderr(),
            "SKIPPED {name}: {program} is not installed"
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
    run_tool_stdout("samtools", args)
}

/// Runs `bcftools` with `args`; an error with its `stderr` when it fails.
pub fn bcftools<S: AsRef<OsStr>>(args: &[S]) -> Result<()> {
    bcftools_stdout(args).map(|_| ())
}

/// What `bcftools` with `args` writes to `stdout`; an error as [`bcftools`].
pub fn bcftools_stdout<S: AsRef<OsStr>>(args: &[S]) -> Result<Vec<u8>> {
    run_tool_stdout("bcftools", args)
}

fn run_tool_stdout<S: AsRef<OsStr>>(program: &str, args: &[S]) -> Result<Vec<u8>> {
    let out = Command::new(program).args(args).output()?;
    if out.status.success() {
        return Ok(out.stdout);
    }
    Err(Error::other(format!(
        "{program}: {}",
        String::from_utf8_lossy(&out.stderr).trim()
    )))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_missing_samtools_skips_the_test_or_fails_it_when_required() -> Result<()> {
        assert!(tool_or_skip("t", "samtools", REQUIRE_SAMTOOLS, true, true)?);
        assert!(tool_or_skip(
            "t",
            "samtools",
            REQUIRE_SAMTOOLS,
            true,
            false
        )?);
        assert!(!tool_or_skip(
            "t",
            "samtools",
            REQUIRE_SAMTOOLS,
            false,
            false
        )?);
        let err =
            tool_or_skip("t", "samtools", REQUIRE_SAMTOOLS, false, true).map_err(|e| e.to_string());
        assert_eq!(
            err,
            Err("t needs samtools, which is not installed (TRALALA_REQUIRE_SAMTOOLS=1)".to_owned())
        );
        Ok(())
    }

    #[test]
    fn a_missing_bcftools_skips_the_test_or_fails_it_when_required() -> Result<()> {
        assert!(tool_or_skip("t", "bcftools", REQUIRE_BCFTOOLS, true, true)?);
        assert!(tool_or_skip(
            "t",
            "bcftools",
            REQUIRE_BCFTOOLS,
            true,
            false
        )?);
        assert!(!tool_or_skip(
            "t",
            "bcftools",
            REQUIRE_BCFTOOLS,
            false,
            false
        )?);
        let err =
            tool_or_skip("t", "bcftools", REQUIRE_BCFTOOLS, false, true).map_err(|e| e.to_string());
        assert_eq!(
            err,
            Err("t needs bcftools, which is not installed (TRALALA_REQUIRE_BCFTOOLS=1)".to_owned())
        );
        Ok(())
    }
}
