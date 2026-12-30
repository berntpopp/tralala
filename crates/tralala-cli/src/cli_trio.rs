//! CLI argument parsing for `tralala trio`.

use std::ffi::OsString;
use std::path::PathBuf;

use crate::cli_values::{once_path, opt_stdout_path};

/// Parsed arguments for `tralala trio`.
#[derive(Debug, Clone)]
pub(crate) struct TrioArgs {
    /// Proband `tralala call --json` file (`--proband`).
    pub proband: PathBuf,
    /// Mother `tralala call --json` file (`--mother`).
    pub mother: PathBuf,
    /// Father `tralala call --json` file (`--father`).
    pub father: PathBuf,
    /// Optional locus pack file or directory (`-p` / `--packs`).
    pub packs: Option<PathBuf>,
    /// Output `TSV` path (`--tsv` / `-o`; `None` or `"-"` writes to `stdout`).
    pub tsv: Option<PathBuf>,
}

/// Outcome of parsing `tralala trio ...`.
#[derive(Debug, Clone)]
pub(crate) enum TrioCliAction {
    /// Print subcommand usage text.
    Help(&'static str),
    /// Execute pedigree analysis with validated arguments.
    Run(TrioArgs),
}

pub(crate) const TRIO_HELP: &str = "\
USAGE:
    tralala trio --proband <JSON> --mother <JSON> --father <JSON> [-p <PACKS>] [--tsv <TSV>]

Analyzes Mendelian consistency, lower-bound CIs, sex-chromosome inheritance,
parental mosaicism, motif-class transitions, and <VNTRMUT> transmission across
a proband/mother/father trio from `tralala call --json` outputs.

OPTIONS:
        --proband <JSON>     Proband `tralala call --json` file
        --mother <JSON>      Mother `tralala call --json` file
        --father <JSON>      Father `tralala call --json` file
    -p, --packs <PATH>       Optional locus pack directory or JSON file for gene metadata
        --tsv <FILE>         Output TSV path ('-' or omit for stdout)
    -o, --out <FILE>         Alias for --tsv
    -h, --help               Print help";

/// Parses `tralala trio` arguments (excluding the leading `"trio"` token).
pub(crate) fn parse_trio_args<I>(args: I) -> Result<TrioCliAction, String>
where
    I: IntoIterator<Item = OsString>,
{
    let mut parser = lexopt::Parser::from_args(args);
    parse_trio_parser(&mut parser)
}

pub(crate) fn parse_trio_parser(parser: &mut lexopt::Parser) -> Result<TrioCliAction, String> {
    use lexopt::prelude::*;
    let (mut proband, mut mother, mut father, mut packs, mut tsv) = (None, None, None, None, None);
    while let Some(arg) = parser.next().map_err(|e| e.to_string())? {
        match arg {
            Short('h') | Long("help") => return Ok(TrioCliAction::Help(TRIO_HELP)),
            Long("proband") => once_path(&mut proband, parser, "--proband")?,
            Long("mother") => once_path(&mut mother, parser, "--mother")?,
            Long("father") => once_path(&mut father, parser, "--father")?,
            Short('p') | Long("packs") => once_path(&mut packs, parser, "--packs")?,
            Long("tsv" | "out") | Short('o') => once_path(&mut tsv, parser, "--tsv")?,
            other => return Err(format!("unexpected option in 'trio': {other:?}")),
        }
    }
    Ok(TrioCliAction::Run(TrioArgs {
        proband: proband.ok_or("missing required --proband <JSON>")?,
        mother: mother.ok_or("missing required --mother <JSON>")?,
        father: father.ok_or("missing required --father <JSON>")?,
        packs,
        tsv: tsv.and_then(opt_stdout_path),
    }))
}
