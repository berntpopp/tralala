//! Command-line entry point for `tralala`.

use std::io::{self, Write};
use std::process::ExitCode;

fn run_args<I, W>(args: I, out: &mut W) -> Result<(), String>
where
    I: IntoIterator<Item = std::ffi::OsString>,
    W: Write,
{
    use lexopt::prelude::*;

    let mut parser = lexopt::Parser::from_args(args);
    match parser.next().map_err(|err| err.to_string())? {
        None | Some(Short('h') | Long("help")) => {
            writeln!(
                out,
                "tralala {}\n\nUSAGE:\n    tralala version\n    tralala --help",
                tralala_io::core_version()
            )
            .map_err(|err| err.to_string())?;
            Ok(())
        }
        Some(Short('V') | Long("version")) => {
            writeln!(out, "tralala {}", tralala_core::VERSION).map_err(|err| err.to_string())
        }
        Some(Value(cmd)) if cmd == "version" => {
            writeln!(out, "tralala {}", tralala_core::VERSION).map_err(|err| err.to_string())
        }
        Some(other) => Err(format!("unrecognized argument or subcommand: {other:?}")),
    }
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
    use std::ffi::OsString;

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

        let mut err_buf = Vec::new();
        let res = run_args([OsString::from("nonexistent")], &mut err_buf);
        assert!(res.is_err());
    }
}
