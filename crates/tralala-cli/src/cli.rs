//! Zero-`syn` `lexopt` command-line parser for `tralala` (`call`, `profile`, `validate-catalog`, `version`).

use std::collections::BTreeMap;
use std::ffi::OsString;
use std::path::PathBuf;

use tralala_core::catalog::Karyotype;
use tralala_core::genotype::{AssayMode, PcrMode, TechMode};
use tralala_core::seq::canonical_motif;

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
    /// Output `VCFv4.2` path (`-o` / `--vcf`; `None` writes to `stdout`).
    pub vcf_out: Option<PathBuf>,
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

const TOP_HELP: &str = "\
USAGE:
    tralala <SUBCOMMAND> [OPTIONS]

SUBCOMMANDS:
    call               Genotype tandem repeats from BAM or FASTQ into VCFv4.2 / JSON / TSV
    profile            Profile library insert distribution and catalog-free IRR counts (alias: calibrate)
    validate-catalog   Validate locus packs or TRGT / ExpansionHunter / BED catalogs (alias: catalog)
    sinks              List reference tracts of catalogue motifs where in-repeat pairs misalign (for call --irr-sinks)
    report             Render an offline HTML review page from call --json output and the locus packs
    version            Print version information

OPTIONS:
    -h, --help         Print help information
    -V, --version      Print version information";

const CALL_HELP: &str = "\
USAGE:
    tralala call (-r <BAM> | --fastq <FQ> [--fastq2 <FQ2>]) -f <FASTA> (-p <PACKS> | -c <CATALOG>) [OPTIONS]

OPTIONS:
    -r, --reads <BAM>             Input BAM/CRAM (indexed, stream, or '-' for stdin); repeat to pool one sample's runs
        --fastq <FQ>              Input single-end / long-read or R1 FASTQ (.fq / .fq.gz)
        --fastq2 <FQ2>            Optional paired-end R2 FASTQ (.fq / .fq.gz)
    -f, --reference <FASTA>       Indexed reference FASTA (.fa + .fai)
    -p, --packs <PATH>            Locus pack JSON file or directory of packs
    -c, --catalog <FILE>          External repeat catalog (TRGT, ExpansionHunter JSON, or BED)
        --catalog-format <FMT>    auto | pack | trgt | eh | bed [default: auto]
    -b, --build <BUILD>           Genome build key for packs [default: hg38]
        --sex <KARYOTYPE>         auto | XX | XY | X0 | XXY | XYY | XXX | female | male [default: auto]
        --tech <MODE>             auto | sr | hifi | ont | clr [default: auto]
        --assay <MODE>            auto | wgs | amplicon | capture | cas9 [default: auto]
        --pcr <MODE>              auto | pcr_free | pcr [default: auto]
    -s, --sample <NAME>           Override VCF sample column name
    -o, --vcf <FILE>              Output VCFv4.2 file ('-' or omit for stdout)
        --json <FILE>             Write structured JSON diagnostic report ('-' for stdout)
        --tsv <FILE>              Write per-locus summary TSV table ('-' for stdout)
    -t, --threads <N>             Worker threads [default: 1]
        --max-long-reads <N>      Per-locus long-read cap, strided by read name; 0 = no cap [default: 500 WGS, 10000 amplicon/Cas9]
        --model-params <JSON>     Short-read model parameter overrides (JSON object; omitted keys keep defaults)
        --irr-sinks <BED>         Reference sink tracts from `tralala sinks`: fetch in-repeat pairs aligned there
                                  [default: bundled sinks of the build detected from chr1's length (hg38, hg19, T2T);
                                  used for indexed BAM/CRAM only; `long` (5th column) tracts by long reads only]
        --no-irr-sinks            Fetch no reference sink tracts, bundled default included
        --read-evidence           Add per-read evidence (kind, allele, units, flanks, motif segments) to --json
        --hash-inputs             Add the full-file SHA-256 of the reads to the --json provenance (reads them all)
    -h, --help                    Print help";

const PROFILE_HELP: &str = "\
USAGE:
    tralala profile -r <BAM> [-o <TSV>]

OPTIONS:
    -r, --reads <BAM>   Input BAM file ('-' for stdin)
    -o, --out <TSV>     Output TSV file ('-' or omit for stdout)
    -h, --help          Print help";

const VALIDATE_HELP: &str = "\
USAGE:
    tralala validate-catalog (-p <PACKS> | -c <CATALOG>) [-f <FASTA>] [-b <BUILD>] [-o <TSV>]";

/// Parses an iterator of OS CLI arguments (excluding `argv[0]`) into a [`Command`].
pub fn parse_cli<I>(args: I) -> Result<Command, String>
where
    I: IntoIterator<Item = OsString>,
{
    use lexopt::prelude::*;

    let mut parser = lexopt::Parser::from_args(args);
    match parser.next().map_err(|e| e.to_string())? {
        None | Some(Short('h') | Long("help")) => Ok(Command::Help(TOP_HELP)),
        Some(Short('V') | Long("version")) => Ok(Command::Version),
        Some(Value(sub)) => {
            let cmd = sub.to_string_lossy();
            match cmd.as_ref() {
                "version" => Ok(Command::Version),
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

#[derive(Default)]
struct RawCallBuilder {
    bam: Vec<PathBuf>,
    fastq: Option<PathBuf>,
    fastq2: Option<PathBuf>,
    reference: Option<PathBuf>,
    packs: Option<PathBuf>,
    catalog: Option<PathBuf>,
    catalog_format: CatalogFormat,
    build: Option<String>,
    sex: SexArg,
    tech: TechMode,
    assay: AssayMode,
    pcr: PcrMode,
    sample: Option<String>,
    vcf_out: Option<PathBuf>,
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
            Long("fastq") => set_once(&mut b.fastq, next_path(parser)?, "--fastq")?,
            Long("fastq2") => set_once(&mut b.fastq2, next_path(parser)?, "--fastq2")?,
            Short('f') | Long("reference") => {
                set_once(&mut b.reference, next_path(parser)?, "--reference")?;
            }
            Short('p') | Long("packs") => set_once(&mut b.packs, next_path(parser)?, "--packs")?,
            Short('c') | Long("catalog") => {
                set_once(&mut b.catalog, next_path(parser)?, "--catalog")?;
            }
            Long("catalog-format") => b.catalog_format = parse_catalog_format(&next_str(parser)?)?,
            Short('b') | Long("build") => b.build = Some(next_str(parser)?),
            Long("sex") => b.sex = parse_sex_arg(&next_str(parser)?)?,
            Long("tech") => b.tech = parse_tech_mode(&next_str(parser)?)?,
            Long("assay") => b.assay = parse_assay_mode(&next_str(parser)?)?,
            Long("pcr") => b.pcr = parse_pcr_mode(&next_str(parser)?)?,
            Short('s') | Long("sample") => b.sample = Some(next_str(parser)?),
            Short('o') | Long("vcf") => b.vcf_out = opt_stdout_path(next_path(parser)?),
            Long("json") => b.json_out = Some(next_path(parser)?),
            Long("tsv") => b.tsv_out = Some(next_path(parser)?),
            Short('t') | Long("threads") => b.threads = Some(parse_threads(&next_str(parser)?)?),
            Long("max-long-reads") => {
                b.max_long_reads = Some(parse_max_long_reads(&next_str(parser)?)?);
            }
            Long("model-params") => {
                set_once(&mut b.model_params, next_path(parser)?, "--model-params")?;
            }
            Long("irr-sinks") => set_once(&mut b.irr_sinks, next_path(parser)?, "--irr-sinks")?,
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
    let stdout_streams = usize::from(b.vcf_out.is_none())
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
    if b.read_evidence && b.json_out.is_none() {
        return Err(
            "--read-evidence needs --json <FILE>: the evidence is written there".to_owned(),
        );
    }
    check_one_stdout_stream(&b)?;
    let reference = b
        .reference
        .ok_or_else(|| "missing required --reference <FASTA>".to_owned())?;
    if b.packs.is_none() && b.catalog.is_none() {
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
        packs: b.packs,
        catalog: b.catalog,
        catalog_format: b.catalog_format,
        build: b.build.unwrap_or_else(|| "hg38".to_owned()),
        sex: b.sex,
        tech: b.tech,
        assay: b.assay,
        pcr: b.pcr,
        sample: b.sample,
        vcf_out: b.vcf_out,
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
            Short('r') | Long("reads") => set_once(&mut bam, next_path(parser)?, "--reads")?,
            Short('o') | Long("out") => out = opt_stdout_path(next_path(parser)?),
            other => return Err(format!("unexpected option in 'profile': {other:?}")),
        }
    }
    let bam = bam.ok_or_else(|| "missing required --reads <BAM>".to_owned())?;
    Ok(Command::Profile(ProfileArgs { bam, out }))
}

fn parse_positive(v: &str, flag: &str) -> Result<usize, String> {
    v.parse::<usize>()
        .ok()
        .filter(|&n| n > 0)
        .ok_or_else(|| format!("{flag} needs a positive integer"))
}

/// `--all-motifs-up-to`: 1 to 8 bp (8 already enumerates 65,536 words).
fn parse_motif_len(parser: &mut lexopt::Parser) -> Result<usize, String> {
    let k = parse_positive(&next_str(parser)?, "--all-motifs-up-to")?;
    (k <= 8)
        .then_some(k)
        .ok_or_else(|| "--all-motifs-up-to must be at most 8".to_owned())
}

const SINKS_HELP: &str = "\
USAGE:
    tralala sinks -f <FASTA> (-p <PACKS> | -c <CATALOG> | --all-motifs-up-to <K>) [--min-bp <N>]
                  [--max-per-motif <N>]... [--long-min-bp <N>] [--long-max-per-motif <N>]
                  [--mixed-max-per-motif <N>] [-o <BED>]

Lists the --max-per-motif longest pure reference tracts of each catalogue motif (default 32, each at
least --min-bp, default 30). bwa parks in-repeat read pairs of an expanded allele on the longest tracts of
the motif with MAPQ 0, even when none is a read long (hg38 CAG: TCF4's 72 bp tract takes 84 %). Pass
the BED to `tralala call --irr-sinks` to fetch them. --max-per-motif <MOTIF>=<N> (repeatable) sets
the cap of one motif (any rotation or strand), e.g. AGC=160.

Also lists, with a 5th column `long`, the --long-max-per-motif longest degenerate tracts dominated by
each motif (default 8, each at least --long-min-bp, default 150): minimap2 parks a short-flank amplicon
of an expanded allele there (hg38 DM2 CCTG: chr17:81809119-81809788). Only long-read harvests use them.

Then lists the --mixed-max-per-motif longest mixed-unit tracts (default 32 per label, each at least
--min-bp; <MOTIF>=<N> as for --max-per-motif) of each degenerate class: a locus whose units differ at one position (FOXL2 AGC CGC GGC TGC:
NGC). Each unit in phase matches the class (mismatched bases >= 20 bp apart), no unit fills 80 % of
it, and the row is labelled with its most frequent canonical unit. bwa scatters in-repeat pairs of a
mixed-codon (GCN)n allele over such tracts (hg38 FOXL2: chr17:28043078-28043122).

--all-motifs-up-to <K> adds every canonical motif of 1 to K bp (K <= 8; rotations and reverse
complements are one motif) to the catalogue's, so motifs outside the packs get sink tracts too.
";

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
    while let Some(arg) = parser.next().map_err(|e| e.to_string())? {
        match arg {
            Short('h') | Long("help") => return Ok(Command::Help(SINKS_HELP)),
            Short('f') | Long("reference") => {
                set_once(&mut reference, next_path(parser)?, "--reference")?;
            }
            Short('p') | Long("packs") => set_once(&mut a.packs, next_path(parser)?, "--packs")?,
            Short('c') | Long("catalog") => {
                set_once(&mut a.catalog, next_path(parser)?, "--catalog")?;
            }
            Long("catalog-format") => a.catalog_format = parse_catalog_format(&next_str(parser)?)?,
            Short('b') | Long("build") => a.build = next_str(parser)?,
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
            Short('o') | Long("out") => a.out = opt_stdout_path(next_path(parser)?),
            other => return Err(format!("unexpected option in 'sinks': {other:?}")),
        }
    }
    a.reference = reference.ok_or_else(|| "missing required --reference <FASTA>".to_owned())?;
    if a.packs.is_none() && a.catalog.is_none() && a.all_motifs_up_to.is_none() {
        return Err(
            "missing motifs: provide --packs <PATH>, --catalog <FILE> or --all-motifs-up-to <K>"
                .to_owned(),
        );
    }
    Ok(Command::Sinks(a))
}

/// `--max-per-motif <N>` sets the default cap; `<MOTIF>=<N>` (repeatable) overrides it for that
/// motif, in any rotation or strand.
fn parse_max_per_motif(
    (flag, v): (&str, &str),
    default: &mut usize,
    per: &mut BTreeMap<Vec<u8>, usize>,
) -> Result<(), String> {
    let Some((m, n)) = v.split_once('=') else {
        *default = parse_positive(v, flag)?;
        return Ok(());
    };
    if m.is_empty() || !m.bytes().all(|b| b"ACGTacgt".contains(&b)) {
        return Err(format!("{flag}: invalid motif '{m}'"));
    }
    let motif = canonical_motif(&m.to_ascii_uppercase().into_bytes());
    per.insert(motif, parse_positive(n, flag)?);
    Ok(())
}

fn parse_validate_subcommand(parser: &mut lexopt::Parser) -> Result<Command, String> {
    use lexopt::prelude::*;
    let mut packs = None;
    let mut catalog = None;
    let mut catalog_format = CatalogFormat::Auto;
    let mut build = "hg38".to_owned();
    let mut reference = None;
    let mut out = None;

    while let Some(arg) = parser.next().map_err(|e| e.to_string())? {
        match arg {
            Short('h') | Long("help") => return Ok(Command::Help(VALIDATE_HELP)),
            Short('p') | Long("packs") => set_once(&mut packs, next_path(parser)?, "--packs")?,
            Short('c') | Long("catalog") => {
                set_once(&mut catalog, next_path(parser)?, "--catalog")?;
            }
            Long("catalog-format") => catalog_format = parse_catalog_format(&next_str(parser)?)?,
            Short('b') | Long("build") => build = next_str(parser)?,
            Short('f') | Long("reference") => {
                set_once(&mut reference, next_path(parser)?, "--reference")?;
            }
            Short('o') | Long("out") => out = opt_stdout_path(next_path(parser)?),
            other => {
                return Err(format!(
                    "unexpected option in 'validate-catalog': {other:?}"
                ));
            }
        }
    }
    if packs.is_none() && catalog.is_none() {
        return Err("provide --packs <PATH> or --catalog <FILE>".to_owned());
    }
    Ok(Command::ValidateCatalog(ValidateCatalogArgs {
        packs,
        catalog,
        catalog_format,
        build,
        reference,
        out,
    }))
}

/// Stores `value` in `slot`, rejecting a repeated input/locus flag instead of silently
/// keeping the last value.
pub(crate) fn set_once<T>(slot: &mut Option<T>, value: T, flag: &str) -> Result<(), String> {
    if slot.is_some() {
        return Err(format!("{flag} given more than once"));
    }
    *slot = Some(value);
    Ok(())
}

pub(crate) fn next_path(parser: &mut lexopt::Parser) -> Result<PathBuf, String> {
    parser.value().map(PathBuf::from).map_err(|e| e.to_string())
}

pub(crate) fn next_str(parser: &mut lexopt::Parser) -> Result<String, String> {
    let os = parser.value().map_err(|e| e.to_string())?;
    os.into_string()
        .map_err(|raw| format!("invalid UTF-8 argument: {}", raw.to_string_lossy()))
}

fn opt_stdout_path(p: PathBuf) -> Option<PathBuf> {
    (p.as_os_str() != "-").then_some(p)
}

fn parse_threads(s: &str) -> Result<usize, String> {
    let n = s
        .parse::<usize>()
        .map_err(|_| format!("invalid --threads value '{s}'"))?;
    if n == 0 {
        return Err("--threads must be >= 1".to_owned());
    }
    Ok(n)
}

fn parse_max_long_reads(s: &str) -> Result<usize, String> {
    s.parse::<usize>()
        .map_err(|_| format!("invalid --max-long-reads value '{s}' (expected integer >= 0)"))
}

fn parse_catalog_format(s: &str) -> Result<CatalogFormat, String> {
    match s.to_ascii_lowercase().as_str() {
        "auto" => Ok(CatalogFormat::Auto),
        "pack" => Ok(CatalogFormat::Pack),
        "trgt" => Ok(CatalogFormat::Trgt),
        "eh" | "expansionhunter" => Ok(CatalogFormat::Eh),
        "bed" => Ok(CatalogFormat::Bed),
        _ => Err(format!("unknown --catalog-format '{s}'")),
    }
}

fn parse_sex_arg(s: &str) -> Result<SexArg, String> {
    match s.to_ascii_lowercase().as_str() {
        "auto" => Ok(SexArg::Auto),
        "xx" | "female" | "f" => Ok(SexArg::Fixed(Karyotype::Xx)),
        "xy" | "male" | "m" => Ok(SexArg::Fixed(Karyotype::Xy)),
        "x0" | "xo" => Ok(SexArg::Fixed(Karyotype::X0)),
        "xxy" => Ok(SexArg::Fixed(Karyotype::Xxy)),
        "xyy" => Ok(SexArg::Fixed(Karyotype::Xyy)),
        "xxx" => Ok(SexArg::Fixed(Karyotype::Xxx)),
        _ => Err(format!(
            "unknown --sex '{s}' (expected auto|XX|XY|X0|XXY|XYY|XXX)"
        )),
    }
}

fn parse_tech_mode(s: &str) -> Result<TechMode, String> {
    match s.to_ascii_lowercase().as_str() {
        "auto" => Ok(TechMode::Auto),
        "sr" | "short" | "illumina" => Ok(TechMode::ShortRead),
        "hifi" | "ccs" => Ok(TechMode::HiFi),
        "ont" | "nanopore" => Ok(TechMode::Ont),
        "clr" => Ok(TechMode::Clr),
        _ => Err(format!(
            "unknown --tech '{s}' (expected auto|sr|hifi|ont|clr)"
        )),
    }
}

fn parse_assay_mode(s: &str) -> Result<AssayMode, String> {
    match s.to_ascii_lowercase().as_str() {
        "auto" => Ok(AssayMode::Auto),
        "wgs" => Ok(AssayMode::Wgs),
        "amplicon" | "amp" => Ok(AssayMode::Amplicon),
        "capture" | "wes" => Ok(AssayMode::Capture),
        "cas9" | "puretarget" => Ok(AssayMode::Cas9),
        _ => Err(format!(
            "unknown --assay '{s}' (expected auto|wgs|amplicon|capture|cas9)"
        )),
    }
}

fn parse_pcr_mode(s: &str) -> Result<PcrMode, String> {
    match s.to_ascii_lowercase().as_str() {
        "auto" => Ok(PcrMode::Auto),
        "pcr_free" | "pcr-free" | "pcrfree" => Ok(PcrMode::PcrFree),
        "pcr" => Ok(PcrMode::Pcr),
        _ => Err(format!("unknown --pcr '{s}' (expected auto|pcr_free|pcr)")),
    }
}
