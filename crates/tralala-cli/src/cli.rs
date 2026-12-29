//! Zero-`syn` `lexopt` command-line parser for `tralala` (`call`, `profile`, `validate-catalog`, `version`).

use std::collections::BTreeMap;
use std::ffi::OsString;
use std::path::PathBuf;

use tralala_core::catalog::Karyotype;
use tralala_core::genotype::{AssayMode, PcrMode, TechMode};
use tralala_core::vcf::VcfFormat;

use crate::cli_help::{CALL_HELP, PROFILE_HELP, SINKS_HELP, TOP_HELP, VALIDATE_HELP};
use crate::cli_values::{
    catalog_format, next_path, next_str, once, once_path, opt_stdout_path, parse_assay_mode,
    parse_build, parse_catalog_format, parse_max_long_reads, parse_max_per_motif, parse_motif_len,
    parse_pcr_mode, parse_positive, parse_sample, parse_sex_arg, parse_tech_mode, parse_threads,
    parse_vcf_format,
};

/// Catalog file format selector (`--catalog-format`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum CatalogFormat {
    /// Auto-detect `pack`, `ExpansionHunter` `JSON`, `TRGT` `BED`, or generic `BED`.
    #[default]
    Auto,
    /// `tralala-locus-pack/1` `JSON` file.
    Pack,
    /// `TRGT` 4-column `ID=...;MOTIFS=...;STRUC=...` catalog.
    Trgt,
    /// `ExpansionHunter` `JSON` variant catalog.
    Eh,
    /// Generic 4/5-column repeat `BED` catalog.
    Bed,
}

/// Sample sex option (`--sex`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SexArg {
    /// Auto-infer from `BAM` index contig read densities (`XX` fallback).
    #[default]
    Auto,
    /// Explicit karyotype (`XX`, `XY`, `X0`, `XXY`, `XYY`, `XXX`).
    Fixed(Karyotype),
}

/// Parsed arguments for `tralala call`.
#[derive(Debug, Clone)]
pub struct CallArgs {
    /// Input `BAM` path (`-r` / `--reads`; the first one given).
    pub bam: Option<PathBuf>,
    /// Further indexed `BAM`/`CRAM` inputs of the same sample (repeated `-r`), pooled.
    pub more_reads: Vec<PathBuf>,
    /// Input `FASTQ` `R1` or single/long-read path (`--fastq`).
    pub fastq: Option<PathBuf>,
    /// Optional paired `FASTQ` `R2` path (`--fastq2`).
    pub fastq2: Option<PathBuf>,
    /// Indexed reference `FASTA` path (`-f` / `--reference`).
    pub reference: PathBuf,
    /// Pack directory or `.json` file (`-p` / `--packs`).
    pub packs: Option<PathBuf>,
    /// External catalog file (`-c` / `--catalog`).
    pub catalog: Option<PathBuf>,
    /// Catalog parser format (`--catalog-format`).
    pub catalog_format: CatalogFormat,
    /// Reference genome build (`-b` / `--build`, default `"hg38"`).
    pub build: String,
    /// Sample sex / karyotype (`--sex`).
    pub sex: SexArg,
    /// Sequencing platform mode (`--tech`).
    pub tech: TechMode,
    /// Library assay mode (`--assay`).
    pub assay: AssayMode,
    /// Library `PCR` mode (`--pcr`).
    pub pcr: PcrMode,
    /// Optional sample name override (`-s` / `--sample`).
    pub sample: Option<String>,
    /// Output `VCF` path (`-o` / `--vcf`; `None` writes to `stdout`).
    pub vcf_out: Option<PathBuf>,
    /// Output `VCF` specification version (`--vcf-format`: `4.2` default, or `4.5` / `ga4gh`).
    pub vcf_format: VcfFormat,
    /// Optional structured `JSON` report path (`--json`; `-` writes to `stdout`).
    pub json_out: Option<PathBuf>,
    /// Optional summary `TSV` report path (`--tsv`; `-` writes to `stdout`).
    pub tsv_out: Option<PathBuf>,
    /// Worker thread count (`-t` / `--threads`).
    pub threads: usize,
    /// Per-locus long-read template cap (`--max-long-reads`; `0` = no cap).
    pub max_long_reads: Option<usize>,
    /// `JSON` overrides of the short-read model parameters (`--model-params`).
    pub model_params: Option<PathBuf>,
    /// Reference sink tracts to fetch for in-repeat pairs (`--irr-sinks`, from `tralala sinks`).
    pub irr_sinks: Option<PathBuf>,
    /// Disables reference sink fetching, bundled default included (`--no-irr-sinks`).
    pub no_irr_sinks: bool,
    /// Adds per-read evidence to the `JSON` report (`--read-evidence`).
    pub read_evidence: bool,
    /// Adds the full-file `SHA-256` of the reads to the `JSON` provenance (`--hash-inputs`).
    pub hash_inputs: bool,
    /// The invocation as given (`tralala call ...`), for the `JSON` provenance.
    pub command_line: String,
}

/// Parsed arguments for `tralala profile` (alias `calibrate`).
#[derive(Debug, Clone)]
pub struct ProfileArgs {
    /// Input `BAM` path (`-r` / `--reads`).
    pub bam: PathBuf,
    /// Optional output `TSV` path (`-o` / `--out`; `None` writes to `stdout`).
    pub out: Option<PathBuf>,
}

/// Parsed arguments for `tralala sinks`.
#[derive(Debug, Clone)]
pub struct SinksArgs {
    /// Indexed reference `FASTA` (`-f` / `--reference`).
    pub reference: PathBuf,
    /// Pack directory or `.json` file (`-p` / `--packs`).
    pub packs: Option<PathBuf>,
    /// External catalog file (`-c` / `--catalog`).
    pub catalog: Option<PathBuf>,
    /// Catalog parser format (`--catalog-format`).
    pub catalog_format: CatalogFormat,
    /// Reference genome build for packs (`-b` / `--build`).
    pub build: String,
    /// Shortest pure tract kept (`--min-bp`).
    pub min_bp: usize,
    /// Longest tracts kept per motif (`--max-per-motif <N>`).
    pub max_per_motif: usize,
    /// Per-motif overrides of `max_per_motif` (`--max-per-motif <MOTIF>=<N>`), canonical motif keys.
    pub motif_max: BTreeMap<Vec<u8>, usize>,
    /// Shortest degenerate long-read tract kept (`--long-min-bp`).
    pub long_min_bp: usize,
    /// Longest degenerate long-read tracts kept per motif (`--long-max-per-motif`).
    pub long_max_per_motif: usize,
    /// Longest mixed-unit tracts of the degenerate classes kept per label (`--mixed-max-per-motif`).
    pub mixed_max_per_motif: usize,
    /// Per-label overrides of `mixed_max_per_motif` (`--mixed-max-per-motif <MOTIF>=<N>`).
    pub mixed_motif_max: BTreeMap<Vec<u8>, usize>,
    /// Also every canonical motif of 1 to this many bp (`--all-motifs-up-to`).
    pub all_motifs_up_to: Option<usize>,
    /// Output `BED` path (`-o` / `--out`; `None` writes to `stdout`).
    pub out: Option<PathBuf>,
}

/// Parsed arguments for `tralala validate-catalog` (alias `catalog`).
#[derive(Debug, Clone)]
pub struct ValidateCatalogArgs {
    /// Pack directory or `.json` file (`-p` / `--packs`).
    pub packs: Option<PathBuf>,
    /// External catalog file (`-c` / `--catalog`).
    pub catalog: Option<PathBuf>,
    /// Catalog parser format (`--catalog-format`).
    pub catalog_format: CatalogFormat,
    /// Reference genome build (`-b` / `--build`, default `"hg38"`).
    pub build: String,
    /// Optional reference `FASTA` path (`-f` / `--reference`) for coordinate & gap validation.
    pub reference: Option<PathBuf>,
    /// Optional output summary path (`-o` / `--out`).
    pub out: Option<PathBuf>,
}

/// Top-level parsed CLI command.
#[derive(Debug, Clone)]
pub enum Command {
    /// Print top-level or subcommand usage text.
    Help(&'static str),
    /// Print `tralala <version>`.
    Version,
    /// Genotype tandem repeats from `BAM` or `FASTQ`.
    Call(Box<CallArgs>),
    /// Profile sample library insert/depth metrics and genome-wide `IRR`s.
    Profile(ProfileArgs),
    /// Validate and summarize locus packs or external catalogs.
    ValidateCatalog(ValidateCatalogArgs),
    /// List reference sink tracts of the catalogue motifs.
    Sinks(SinksArgs),
    /// Render an offline `HTML` review page from `call --json`.
    Report(crate::report::ReportArgs),
}

/// Parses an iterator of OS CLI arguments (excluding `argv[0]`) into a [`Command`].
pub fn parse_cli<I>(args: I) -> Result<Command, String>
where
    I: IntoIterator<Item = OsString>,
{
    use lexopt::prelude::*;

    let mut parser = lexopt::Parser::from_args(args);
    match parser.next().map_err(|e| e.to_string())? {
        None | Some(Short('h') | Long("help")) => Ok(Command::Help(TOP_HELP)),
        Some(Short('V') | Long("version")) => parse_version(&mut parser),
        Some(Value(sub)) => {
            let cmd = sub.to_string_lossy();
            match cmd.as_ref() {
                "version" => parse_version(&mut parser),
                "call" => parse_call_subcommand(&mut parser),
                "profile" | "calibrate" => parse_profile_subcommand(&mut parser),
                "sinks" => parse_sinks_subcommand(&mut parser),
                "report" => crate::report::parse_report_subcommand(&mut parser),
                "validate-catalog" | "catalog" => parse_validate_subcommand(&mut parser),
                _ => Err(format!("unrecognized argument or subcommand: {cmd}")),
            }
        }
        Some(other) => Err(format!("unrecognized argument or subcommand: {other:?}")),
    }
}

/// `version`, which takes nothing more.
fn parse_version(parser: &mut lexopt::Parser) -> Result<Command, String> {
    match parser.next().map_err(|e| e.to_string())? {
        None => Ok(Command::Version),
        Some(other) => Err(format!("unexpected argument after 'version': {other:?}")),
    }
}

#[derive(Default)]
struct RawCallBuilder {
    bam: Vec<PathBuf>,
    fastq: Option<PathBuf>,
    fastq2: Option<PathBuf>,
    reference: Option<PathBuf>,
    packs: Option<PathBuf>,
    catalog: Option<PathBuf>,
    catalog_format: Option<CatalogFormat>,
    build: Option<String>,
    sex: Option<SexArg>,
    tech: Option<TechMode>,
    assay: Option<AssayMode>,
    pcr: Option<PcrMode>,
    sample: Option<String>,
    vcf_out: Option<PathBuf>,
    vcf_format: Option<VcfFormat>,
    json_out: Option<PathBuf>,
    tsv_out: Option<PathBuf>,
    threads: Option<usize>,
    max_long_reads: Option<usize>,
    model_params: Option<PathBuf>,
    irr_sinks: Option<PathBuf>,
    no_irr_sinks: bool,
    read_evidence: bool,
    hash_inputs: bool,
}

fn parse_call_subcommand(parser: &mut lexopt::Parser) -> Result<Command, String> {
    use lexopt::prelude::*;
    let mut b = RawCallBuilder::default();

    while let Some(arg) = parser.next().map_err(|e| e.to_string())? {
        match arg {
            Short('h') | Long("help") => return Ok(Command::Help(CALL_HELP)),
            Short('r') | Long("reads") => b.bam.push(next_path(parser)?),
            Long("fastq") => once_path(&mut b.fastq, parser, "--fastq")?,
            Long("fastq2") => once_path(&mut b.fastq2, parser, "--fastq2")?,
            Short('f') | Long("reference") => once_path(&mut b.reference, parser, "--reference")?,
            Short('p') | Long("packs") => once_path(&mut b.packs, parser, "--packs")?,
            Short('c') | Long("catalog") => once_path(&mut b.catalog, parser, "--catalog")?,
            Long("catalog-format") => {
                let fmt = &mut b.catalog_format;
                once(fmt, parser, "--catalog-format", parse_catalog_format)?;
            }
            Short('b') | Long("build") => once(&mut b.build, parser, "--build", parse_build)?,
            Long("sex") => once(&mut b.sex, parser, "--sex", parse_sex_arg)?,
            Long("tech") => once(&mut b.tech, parser, "--tech", parse_tech_mode)?,
            Long("assay") => once(&mut b.assay, parser, "--assay", parse_assay_mode)?,
            Long("pcr") => once(&mut b.pcr, parser, "--pcr", parse_pcr_mode)?,
            Short('s') | Long("sample") => once(&mut b.sample, parser, "--sample", parse_sample)?,
            Short('o') | Long("vcf") => once_path(&mut b.vcf_out, parser, "--vcf")?,
            Long("vcf-format") => {
                once(&mut b.vcf_format, parser, "--vcf-format", parse_vcf_format)?;
            }
            Long("json") => once_path(&mut b.json_out, parser, "--json")?,
            Long("tsv") => once_path(&mut b.tsv_out, parser, "--tsv")?,
            Short('t') | Long("threads") => {
                once(&mut b.threads, parser, "--threads", parse_threads)?;
            }
            Long("max-long-reads") => {
                let n = &mut b.max_long_reads;
                once(n, parser, "--max-long-reads", parse_max_long_reads)?;
            }
            Long("model-params") => once_path(&mut b.model_params, parser, "--model-params")?,
            Long("irr-sinks") => once_path(&mut b.irr_sinks, parser, "--irr-sinks")?,
            Long("no-irr-sinks") => b.no_irr_sinks = true,
            Long("read-evidence") => b.read_evidence = true,
            Long("hash-inputs") => b.hash_inputs = true,
            other => return Err(format!("unexpected option in 'call': {other:?}")),
        }
    }
    finalize_call_args(b).map(|c| Command::Call(Box::new(c)))
}

/// At most one of the `VCF`, `--json` and `--tsv` outputs may go to stdout.
fn check_one_stdout_stream(b: &RawCallBuilder) -> Result<(), String> {
    let is_dash = |p: &Option<PathBuf>| p.as_ref().is_some_and(|p| p.as_os_str() == "-");
    let stdout_streams = usize::from(b.vcf_out.is_none() || is_dash(&b.vcf_out))
        + usize::from(is_dash(&b.json_out))
        + usize::from(is_dash(&b.tsv_out));
    if stdout_streams > 1 {
        Err(
            "only one of the VCF, --json and --tsv outputs can go to stdout ('-'); give -o <FILE> for the VCF"
                .to_owned(),
        )
    } else {
        Ok(())
    }
}

/// The options whose result is written only to the `--json` output need one.
fn check_json_options(b: &RawCallBuilder) -> Result<(), String> {
    let needs = |flag: &str, what: &str| {
        Err(format!(
            "{flag} needs --json <FILE>: the {what} written there"
        ))
    };
    match b.json_out {
        None if b.read_evidence => needs("--read-evidence", "evidence is"),
        None if b.hash_inputs => needs("--hash-inputs", "digests are"),
        _ => Ok(()),
    }
}

/// Sibling pack directory `<prefix>/share/tralala/packs` next to `<prefix>/bin/tralala`.
fn bundled_share_packs() -> Option<PathBuf> {
    let dir = std::env::current_exe()
        .ok()?
        .parent()?
        .parent()?
        .join("share")
        .join("tralala")
        .join("packs");
    dir.is_dir().then_some(dir)
}

/// Fallback pack path from `$TRALALA_PACKS` (non-empty) or `<exe>/../share/tralala/packs`.
pub(crate) fn env_packs() -> Option<PathBuf> {
    std::env::var_os("TRALALA_PACKS")
        .filter(|v| !v.is_empty())
        .map(PathBuf::from)
        .or_else(bundled_share_packs)
}

/// Resolves `--packs`, falling back to `$TRALALA_PACKS` or `<exe>/../share/tralala/packs`
/// only when no explicit source was given.
fn resolve_packs(packs: Option<PathBuf>, has_other_source: bool) -> Option<PathBuf> {
    packs.or_else(|| (!has_other_source).then(env_packs).flatten())
}

fn finalize_call_args(b: RawCallBuilder) -> Result<CallArgs, String> {
    if !b.bam.is_empty() && b.fastq.is_some() {
        return Err("cannot specify both --reads (<BAM>) and --fastq (<FASTQ>)".to_owned());
    }
    if b.bam.len() > 1 && b.bam.iter().any(|p| p.as_os_str() == "-") {
        return Err("stdin ('-') cannot be pooled with other --reads inputs".to_owned());
    }
    if b.bam.is_empty() && b.fastq.is_none() {
        return Err("missing input reads: provide --reads <BAM> or --fastq <FASTQ>".to_owned());
    }
    if b.irr_sinks.is_some() && b.no_irr_sinks {
        return Err("cannot specify both --irr-sinks and --no-irr-sinks".to_owned());
    }
    if b.fastq2.is_some() && b.fastq.is_none() {
        return Err("--fastq2 requires --fastq".to_owned());
    }
    check_json_options(&b)?;
    check_one_stdout_stream(&b)?;
    let format = catalog_format(b.catalog_format, b.catalog.is_some())?;
    let reference = b
        .reference
        .ok_or_else(|| "missing required --reference <FASTA>".to_owned())?;
    let packs = resolve_packs(b.packs, b.catalog.is_some());
    if packs.is_none() && b.catalog.is_none() {
        return Err(
            "missing locus definitions: provide --packs <PATH> or --catalog <FILE>".to_owned(),
        );
    }
    let mut reads = b.bam.into_iter();
    Ok(CallArgs {
        bam: reads.next(),
        more_reads: reads.collect(),
        fastq: b.fastq,
        fastq2: b.fastq2,
        reference,
        packs,
        catalog: b.catalog,
        catalog_format: format,
        build: b.build.unwrap_or_else(|| "hg38".to_owned()),
        sex: b.sex.unwrap_or_default(),
        tech: b.tech.unwrap_or_default(),
        assay: b.assay.unwrap_or_default(),
        pcr: b.pcr.unwrap_or_default(),
        sample: b.sample,
        vcf_out: b.vcf_out.and_then(opt_stdout_path),
        vcf_format: b.vcf_format.unwrap_or_default(),
        json_out: b.json_out,
        tsv_out: b.tsv_out,
        threads: b.threads.unwrap_or(1),
        max_long_reads: b.max_long_reads,
        model_params: b.model_params,
        irr_sinks: b.irr_sinks,
        no_irr_sinks: b.no_irr_sinks,
        read_evidence: b.read_evidence,
        hash_inputs: b.hash_inputs,
        command_line: String::new(),
    })
}

fn parse_profile_subcommand(parser: &mut lexopt::Parser) -> Result<Command, String> {
    use lexopt::prelude::*;
    let mut bam = None;
    let mut out = None;

    while let Some(arg) = parser.next().map_err(|e| e.to_string())? {
        match arg {
            Short('h') | Long("help") => return Ok(Command::Help(PROFILE_HELP)),
            Short('r') | Long("reads") => once_path(&mut bam, parser, "--reads")?,
            Short('o') | Long("out") => once_path(&mut out, parser, "--out")?,
            other => return Err(format!("unexpected option in 'profile': {other:?}")),
        }
    }
    let bam = bam.ok_or_else(|| "missing required --reads <BAM>".to_owned())?;
    let out = out.and_then(opt_stdout_path);
    Ok(Command::Profile(ProfileArgs { bam, out }))
}

/// `tralala sinks` defaults (the `--help` text's).
impl Default for SinksArgs {
    fn default() -> Self {
        Self {
            reference: PathBuf::new(),
            packs: None,
            catalog: None,
            catalog_format: CatalogFormat::Auto,
            build: "hg38".to_owned(),
            min_bp: 30,
            max_per_motif: 32,
            motif_max: BTreeMap::new(),
            long_min_bp: 150,
            long_max_per_motif: 8,
            mixed_max_per_motif: 32,
            mixed_motif_max: BTreeMap::new(),
            all_motifs_up_to: None,
            out: None,
        }
    }
}

fn parse_sinks_subcommand(parser: &mut lexopt::Parser) -> Result<Command, String> {
    use lexopt::prelude::*;
    let (mut a, mut reference) = (SinksArgs::default(), None);
    let (mut format, mut build, mut out) = (None, None, None);
    while let Some(arg) = parser.next().map_err(|e| e.to_string())? {
        match arg {
            Short('h') | Long("help") => return Ok(Command::Help(SINKS_HELP)),
            Short('f') | Long("reference") => once_path(&mut reference, parser, "--reference")?,
            Short('p') | Long("packs") => once_path(&mut a.packs, parser, "--packs")?,
            Short('c') | Long("catalog") => once_path(&mut a.catalog, parser, "--catalog")?,
            Long("catalog-format") => {
                once(
                    &mut format,
                    parser,
                    "--catalog-format",
                    parse_catalog_format,
                )?;
            }
            Short('b') | Long("build") => once(&mut build, parser, "--build", parse_build)?,
            Long("min-bp") => a.min_bp = parse_positive(&next_str(parser)?, "--min-bp")?,
            Long("max-per-motif") => {
                let v = next_str(parser)?;
                let (n, per) = (&mut a.max_per_motif, &mut a.motif_max);
                parse_max_per_motif(("--max-per-motif", &v), n, per)?;
            }
            Long("long-min-bp") => {
                a.long_min_bp = parse_positive(&next_str(parser)?, "--long-min-bp")?;
            }
            Long("long-max-per-motif") => {
                a.long_max_per_motif = parse_positive(&next_str(parser)?, "--long-max-per-motif")?;
            }
            Long("mixed-max-per-motif") => {
                let v = next_str(parser)?;
                let (n, per) = (&mut a.mixed_max_per_motif, &mut a.mixed_motif_max);
                parse_max_per_motif(("--mixed-max-per-motif", &v), n, per)?;
            }
            Long("all-motifs-up-to") => a.all_motifs_up_to = Some(parse_motif_len(parser)?),
            Short('o') | Long("out") => once_path(&mut out, parser, "--out")?,
            other => return Err(format!("unexpected option in 'sinks': {other:?}")),
        }
    }
    a.catalog_format = catalog_format(format, a.catalog.is_some())?;
    a.build = build.unwrap_or(a.build);
    a.out = out.and_then(opt_stdout_path);
    a.reference = reference.ok_or_else(|| "missing required --reference <FASTA>".to_owned())?;
    a.packs = resolve_packs(a.packs, a.catalog.is_some() || a.all_motifs_up_to.is_some());
    if a.packs.is_none() && a.catalog.is_none() && a.all_motifs_up_to.is_none() {
        return Err(
            "missing motifs: provide --packs <PATH>, --catalog <FILE> or --all-motifs-up-to <K>"
                .to_owned(),
        );
    }
    Ok(Command::Sinks(a))
}

fn parse_validate_subcommand(parser: &mut lexopt::Parser) -> Result<Command, String> {
    use lexopt::prelude::*;
    let mut packs = None;
    let mut catalog = None;
    let mut format = None;
    let mut build = None;
    let mut reference = None;
    let mut out = None;

    while let Some(arg) = parser.next().map_err(|e| e.to_string())? {
        match arg {
            Short('h') | Long("help") => return Ok(Command::Help(VALIDATE_HELP)),
            Short('p') | Long("packs") => once_path(&mut packs, parser, "--packs")?,
            Short('c') | Long("catalog") => once_path(&mut catalog, parser, "--catalog")?,
            Long("catalog-format") => {
                once(
                    &mut format,
                    parser,
                    "--catalog-format",
                    parse_catalog_format,
                )?;
            }
            Short('b') | Long("build") => once(&mut build, parser, "--build", parse_build)?,
            Short('f') | Long("reference") => once_path(&mut reference, parser, "--reference")?,
            Short('o') | Long("out") => once_path(&mut out, parser, "--out")?,
            other => {
                return Err(format!(
                    "unexpected option in 'validate-catalog': {other:?}"
                ));
            }
        }
    }
    let packs = resolve_packs(packs, catalog.is_some());
    if packs.is_none() && catalog.is_none() {
        return Err("provide --packs <PATH> or --catalog <FILE>".to_owned());
    }
    Ok(Command::ValidateCatalog(ValidateCatalogArgs {
        catalog_format: catalog_format(format, catalog.is_some())?,
        packs,
        catalog,
        build: build.unwrap_or_else(|| "hg38".to_owned()),
        reference,
        out: out.and_then(opt_stdout_path),
    }))
}
