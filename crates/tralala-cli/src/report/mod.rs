//! `tralala report`: one self-contained, offline `HTML` review page from `call --json` and the locus packs.

#[cfg(test)]
mod clarity_tests;
mod findings;
mod html;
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
use std::path::PathBuf;

use crate::cli::Command;
use crate::cli_values::{next_path, next_str, set_once};

/// Parsed arguments for `tralala report`.
#[derive(Debug, Clone)]
pub struct ReportArgs {
    /// `tralala call --json` output (`--json`).
    pub json: PathBuf,
    /// Pack directory holding `<locus_id>/pack.json` (`--packs`).
    pub packs: PathBuf,
    /// Output `HTML` path (`-o` / `--out`).
    pub out: PathBuf,
    /// Page title (`--title`; default: the sample name).
    pub title: Option<String>,
    /// Date shown in the header (`--date`; none by default) next to the call's run time.
    pub date: Option<String>,
    /// Pileup rows per allele (`--max-reads-per-allele`).
    pub max_reads: usize,
}

pub(crate) const REPORT_HELP: &str = "\
USAGE:
    tralala report --json <CALL_JSON> --packs <DIR> -o <HTML> [OPTIONS]

Renders one self-contained offline HTML review page from `tralala call --json` output.
Read plots need `call --read-evidence`.

OPTIONS:
        --json <FILE>                 `tralala call --json` output
    -p, --packs <DIR>                 Pack directory holding <locus_id>/pack.json
    -o, --out <FILE>                  Output HTML file
        --title <TEXT>                Page title [default: the sample name]
        --date <TEXT>                 Date shown in the header [default: none]
        --max-reads-per-allele <N>    Pileup rows per allele [default: 16]
    -h, --help                        Print help";

pub(crate) fn parse_report_subcommand(parser: &mut lexopt::Parser) -> Result<Command, String> {
    use lexopt::prelude::*;
    let (mut json, mut packs, mut out, mut title, mut date, mut max) =
        (None, None, None, None, None, None);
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
            other => return Err(format!("unexpected option in 'report': {other:?}")),
        }
    }
    Ok(Command::Report(ReportArgs {
        json: json.ok_or("missing required --json <CALL_JSON>")?,
        packs: packs.ok_or("missing required --packs <DIR>")?,
        out: out.ok_or("missing required -o <HTML>")?,
        title,
        date,
        max_reads: max.unwrap_or(16),
    }))
}

/// Reads the call `JSON` and packs, renders the page and writes it to `args.out`.
pub(crate) fn run_report(args: &ReportArgs) -> Result<(), String> {
    let text = fs::read_to_string(&args.json)
        .map_err(|e| format!("failed reading '{}': {e}", args.json.display()))?;
    let call: model::CallJson = serde_json::from_str(&text)
        .map_err(|e| format!("invalid call JSON '{}': {e}", args.json.display()))?;
    let packs = model::load_packs(&args.packs, &call.loci)?;
    let stamp = html::Stamp {
        generated: crate::provenance::utc_iso(crate::provenance::clock()?.0),
        json_sha256: crate::provenance::sha256_hex(text.as_bytes()),
    };
    let page = html::render(&call, &packs, args, &stamp);
    fs::write(&args.out, page).map_err(|e| format!("failed writing '{}': {e}", args.out.display()))
}
