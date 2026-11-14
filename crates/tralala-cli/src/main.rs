//! Command-line entry point for `tralala`.

pub mod cli;
pub mod run;

use std::ffi::OsString;
use std::io::{self, Write};
use std::process::ExitCode;

/// Parses and executes `args` (excluding `argv[0]`), writing default command output to `out`.
pub fn run_args<I, W>(args: I, out: &mut W) -> Result<(), String>
where
    I: IntoIterator<Item = OsString>,
    W: Write,
{
    let cmd = cli::parse_cli(args)?;
    run::execute_command(cmd, out)
}

fn main() -> ExitCode {
    let mut stdout = io::stdout().lock();
    if let Err(msg) = run_args(std::env::args_os().skip(1), &mut stdout) {
        let mut stderr = io::stderr().lock();
        let _ = writeln!(stderr, "error: {msg}");
        return ExitCode::FAILURE;
    }
    ExitCode::SUCCESS
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cli_version_subcommand_and_flag_emit_exact_version() {
        let mut buf = Vec::new();
        run_args([OsString::from("version")], &mut buf).unwrap();
        assert_eq!(String::from_utf8(buf).unwrap(), "tralala 0.1.0\n");

        let mut buf_flag = Vec::new();
        run_args([OsString::from("--version")], &mut buf_flag).unwrap();
        assert_eq!(String::from_utf8(buf_flag).unwrap(), "tralala 0.1.0\n");
    }

    #[test]
    fn cli_help_and_unknown_subcommand_behave_cleanly() {
        let mut buf = Vec::new();
        run_args([OsString::from("--help")], &mut buf).unwrap();
        let text = String::from_utf8(buf).unwrap();
        assert!(text.contains("USAGE:"));
        assert!(text.contains("call"));

        let mut call_help = Vec::new();
        run_args(
            [OsString::from("call"), OsString::from("--help")],
            &mut call_help,
        )
        .unwrap();
        assert!(String::from_utf8(call_help).unwrap().contains("--reads"));

        let mut err_buf = Vec::new();
        let res = run_args([OsString::from("nonexistent")], &mut err_buf);
        assert!(res.is_err());
    }
}
