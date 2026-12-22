//! `tralala report`: one self-contained, offline `HTML` review page from `call --json` and the locus packs.

#[cfg(test)]
mod clarity_tests;
#[cfg(test)]
mod filter_tests;
mod findings;
mod html;
mod input;
mod model;
#[cfg(test)]
mod notes_tests;
mod pile;
mod prov;
mod summary;
#[cfg(test)]
mod summary_tests;
mod svg;
#[cfg(test)]
mod tests;

use std::fs;
use std::io::{self, Write};
use std::path::PathBuf;

use crate::cli::Command;
use crate::cli_values::{next_path, next_str, set_once};
use crate::output::{prepare_single, write_single};

/// Parsed arguments for `tralala report`.
#[derive(Debug, Clone)]
pub struct ReportArgs {
    /// `tralala call --json` output (`--json`).
    pub json: PathBuf,
    /// Pack file, or directory holding `<locus_id>/pack.json` or `*.json` packs (`--packs`).
    pub packs: PathBuf,
    /// Output `HTML` path (`-o` / `--out`).
    pub out: PathBuf,
    /// Page title (`--title`; default: the sample name).
    pub title: Option<String>,
    /// Date shown in the header (`--date`; none by default) next to the call's run time.
    pub date: Option<String>,
    /// Pileup rows per allele (`--max-reads-per-allele`).
    pub max_reads: usize,
    /// Leaves out what can name a person or a path (`--redact`).
    pub redact: bool,
}

pub(crate) const REPORT_HELP: &str = "\
USAGE:
    tralala report --json <CALL_JSON> --packs <PATH> -o <HTML> [OPTIONS]

Renders one self-contained offline HTML review page from `tralala call --json` output.
Read plots need `call --read-evidence`.

OPTIONS:
        --json <FILE>                 `tralala call --json` output
    -p, --packs <PATH>                Locus packs of the call run: a directory or one pack file
    -o, --out <FILE>                  Output HTML file
        --title <TEXT>                Page title [default: the sample name]
        --date <TEXT>                 Date shown in the header [default: none]
        --max-reads-per-allele <N>    Pileup rows per allele [default: 16]
        --redact                      Leave out the reads' sample tag (SM), the command line and all directories;
                                      the sample name stays (set it with `call -s`)
    -h, --help                        Print help";

pub(crate) fn parse_report_subcommand(parser: &mut lexopt::Parser) -> Result<Command, String> {
    use lexopt::prelude::*;
    let (mut json, mut packs, mut out, mut title, mut date, mut max) =
        (None, None, None, None, None, None);
    let mut redact = false;
    while let Some(arg) = parser.next().map_err(|e| e.to_string())? {
        match arg {
            Short('h') | Long("help") => return Ok(Command::Help(REPORT_HELP)),
            Long("json") => set_once(&mut json, next_path(parser)?, "--json")?,
            Short('p') | Long("packs") => set_once(&mut packs, next_path(parser)?, "--packs")?,
            Short('o') | Long("out") => set_once(&mut out, next_path(parser)?, "--out")?,
            Long("title") => set_once(&mut title, next_str(parser)?, "--title")?,
            Long("date") => set_once(&mut date, next_str(parser)?, "--date")?,
            Long("max-reads-per-allele") => {
                let v = next_str(parser)?;
                let n = v.parse::<usize>().ok().filter(|&n| n > 0);
                set_once(
                    &mut max,
                    n.ok_or_else(|| format!("invalid --max-reads-per-allele: {v}"))?,
                    "--max-reads-per-allele",
                )?;
            }
            Long("redact") => redact = true,
            other => return Err(format!("unexpected option in 'report': {other:?}")),
        }
    }
    Ok(Command::Report(ReportArgs {
        json: json.ok_or("missing required --json <CALL_JSON>")?,
        packs: packs.ok_or("missing required --packs <PATH>")?,
        out: out.ok_or("missing required -o <HTML>")?,
        title,
        date,
        max_reads: max.unwrap_or(16),
        redact,
    }))
}

/// Applies `--redact`; says so when the sample name, which stays, is the reads' own tag.
fn redact(call: &mut model::CallJson) {
    let Some(p) = &mut call.provenance else {
        return;
    };
    if p.read_group_sm.as_ref() == Some(&call.sample) {
        let _ = writeln!(
            io::stderr().lock(),
            "tralala: warning: --redact keeps the sample name, and it is the reads' own sample tag (SM): call with -s <ALIAS> to change it"
        );
    }
    input::redact(p);
}

/// Reads the call `JSON` and packs, renders the page and writes it to `args.out`.
pub(crate) fn run_report<W: Write>(args: &ReportArgs, stdout_sink: &mut W) -> Result<(), String> {
    let out = (args.out.as_os_str() != "-").then_some(args.out.as_path());
    let out = prepare_single(
        ("--json or --packs", &[Some(&args.json), Some(&args.packs)]),
        out,
        "report",
    )?;
    let text = fs::read_to_string(&args.json)
        .map_err(|e| format!("failed reading '{}': {e}", args.json.display()))?;
    let mut call = input::parse_call(&text)
        .map_err(|e| format!("invalid call JSON '{}': {e}", args.json.display()))?;
    if args.redact {
        redact(&mut call);
    }
    let packs = model::load_packs(&args.packs, &call.loci)?;
    for note in input::notes(&call, &packs) {
        let _ = writeln!(io::stderr().lock(), "tralala: warning: {note}");
    }
    let stamp = html::Stamp {
        generated: crate::provenance::utc_iso(crate::provenance::clock()?.0),
        json_sha256: crate::provenance::sha256_hex(text.as_bytes()),
    };
    let page = html::render(&call, &packs, args, &stamp);
    write_single(out, stdout_sink, |w| {
        w.write_all(page.as_bytes()).map_err(|e| e.to_string())
    })
}
