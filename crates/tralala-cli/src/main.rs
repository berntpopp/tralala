//! Command-line entry point for `tralala`.
#![forbid(unsafe_code)]

mod build_check;
mod catalog;
pub mod cli;
mod cli_help;
mod cli_trio;
mod cli_values;
mod emit;
mod headers;
mod input_notes;
mod inspect;
mod output;
mod provenance;
pub mod report;
pub mod run;
mod run_trio;
mod sinks;
mod timing;

use std::ffi::OsString;
use std::io::{self, Write};
use std::process::ExitCode;

/// Parses and executes `args` (excluding `argv[0]`), writing default command output to `out`.
pub fn run_args<I, W>(args: I, out: &mut W) -> Result<(), String>
where
    I: IntoIterator<Item = OsString>,
    W: Write,
{
    let given: Vec<OsString> = args.into_iter().collect();
    if given.first().is_some_and(|a| a == "trio") {
        return match cli_trio::parse_trio_args(given.into_iter().skip(1))? {
            cli_trio::TrioCliAction::Help(text) => {
                writeln!(out, "tralala {}\n\n{text}", tralala_core::VERSION)
                    .map_err(|e| e.to_string())
            }
            cli_trio::TrioCliAction::Run(trio_args) => run_trio::run(&trio_args, out),
        };
    }
    let mut cmd = cli::parse_cli(given.iter().cloned())?;
    if let cli::Command::Call(c) = &mut cmd {
        let words = given.iter().map(|a| a.to_string_lossy());
        c.command_line = provenance::shell_line(std::iter::once("tralala".into()).chain(words));
    }
    run::execute_command(cmd, out)
}

fn main() -> ExitCode {
    timing::init();
    timing::init_dbg();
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
        assert_eq!(
            String::from_utf8(buf).unwrap(),
            concat!("tralala ", env!("CARGO_PKG_VERSION"), "\n")
        );

        let mut buf_flag = Vec::new();
        run_args([OsString::from("--version")], &mut buf_flag).unwrap();
        assert_eq!(
            String::from_utf8(buf_flag).unwrap(),
            concat!("tralala ", env!("CARGO_PKG_VERSION"), "\n")
        );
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

    #[test]
    fn cli_profile_rejects_removed_noop_flags() {
        let mut prof_help = Vec::new();
        run_args(
            [OsString::from("profile"), OsString::from("--help")],
            &mut prof_help,
        )
        .unwrap();
        let help_str = String::from_utf8(prof_help).unwrap();
        assert!(help_str.contains("--reads"));
        assert!(!help_str.contains("--threads"));
        assert!(!help_str.contains("--reference"));

        let mut sink = Vec::new();
        let err_threads = run_args(
            [
                OsString::from("profile"),
                OsString::from("-r"),
                OsString::from("sample.bam"),
                OsString::from("--threads"),
                OsString::from("4"),
            ],
            &mut sink,
        );
        assert!(err_threads.is_err());

        let err_ref = run_args(
            [
                OsString::from("profile"),
                OsString::from("-r"),
                OsString::from("sample.bam"),
                OsString::from("-f"),
                OsString::from("ref.fa"),
            ],
            &mut sink,
        );
        assert!(err_ref.is_err());
    }
}
