//! Parsers of single command-line values.

use std::collections::BTreeMap;
use std::path::PathBuf;

use tralala_core::catalog::Karyotype;
use tralala_core::genotype::{AssayMode, PcrMode, TechMode};
use tralala_core::seq::canonical_motif;
use tralala_core::vcf::VcfFormat;

use crate::cli::{CatalogFormat, SexArg};

/// Stores `value` in `slot`, rejecting a repeated option instead of silently keeping the last
/// value.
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

pub(crate) fn opt_stdout_path(p: PathBuf) -> Option<PathBuf> {
    (p.as_os_str() != "-").then_some(p)
}

pub(crate) fn parse_threads(s: &str) -> Result<usize, String> {
    let n = s
        .parse::<usize>()
        .map_err(|_| format!("invalid --threads value '{s}'"))?;
    if n == 0 {
        return Err("--threads must be >= 1".to_owned());
    }
    Ok(n)
}

pub(crate) fn parse_max_long_reads(s: &str) -> Result<usize, String> {
    s.parse::<usize>()
        .map_err(|_| format!("invalid --max-long-reads value '{s}' (expected integer >= 0)"))
}

pub(crate) fn parse_catalog_format(s: &str) -> Result<CatalogFormat, String> {
    match s.to_ascii_lowercase().as_str() {
        "auto" => Ok(CatalogFormat::Auto),
        "pack" => Ok(CatalogFormat::Pack),
        "trgt" => Ok(CatalogFormat::Trgt),
        "eh" | "expansionhunter" => Ok(CatalogFormat::Eh),
        "bed" => Ok(CatalogFormat::Bed),
        _ => Err(format!("unknown --catalog-format '{s}'")),
    }
}

pub(crate) fn parse_sex_arg(s: &str) -> Result<SexArg, String> {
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

pub(crate) fn parse_tech_mode(s: &str) -> Result<TechMode, String> {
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

pub(crate) fn parse_assay_mode(s: &str) -> Result<AssayMode, String> {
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

pub(crate) fn parse_pcr_mode(s: &str) -> Result<PcrMode, String> {
    match s.to_ascii_lowercase().as_str() {
        "auto" => Ok(PcrMode::Auto),
        "pcr_free" | "pcr-free" | "pcrfree" => Ok(PcrMode::PcrFree),
        "pcr" => Ok(PcrMode::Pcr),
        _ => Err(format!("unknown --pcr '{s}' (expected auto|pcr_free|pcr)")),
    }
}

pub(crate) fn parse_vcf_format(s: &str) -> Result<VcfFormat, String> {
    match s.to_ascii_lowercase().as_str() {
        "4.2" | "v4.2" => Ok(VcfFormat::V42),
        "4.5" | "v4.5" | "ga4gh" => Ok(VcfFormat::V45),
        _ => Err(format!(
            "unknown --vcf-format '{s}' (expected 4.2|4.5|ga4gh)"
        )),
    }
}

pub(crate) fn parse_positive(v: &str, flag: &str) -> Result<usize, String> {
    v.parse::<usize>()
        .ok()
        .filter(|&n| n > 0)
        .ok_or_else(|| format!("{flag} needs a positive integer"))
}

/// `--all-motifs-up-to`: 1 to 8 bp (8 already enumerates 65,536 words).
pub(crate) fn parse_motif_len(parser: &mut lexopt::Parser) -> Result<usize, String> {
    let k = parse_positive(&next_str(parser)?, "--all-motifs-up-to")?;
    (k <= 8)
        .then_some(k)
        .ok_or_else(|| "--all-motifs-up-to must be at most 8".to_owned())
}

/// `--max-per-motif <N>` sets the default cap; `<MOTIF>=<N>` (repeatable) overrides it for that
/// motif, in any rotation or strand.
pub(crate) fn parse_max_per_motif(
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

/// Reads the path value of an option that may be given once.
pub(crate) fn once_path(
    slot: &mut Option<PathBuf>,
    parser: &mut lexopt::Parser,
    flag: &str,
) -> Result<(), String> {
    set_once(slot, next_path(parser)?, flag)
}

/// Reads the value of an option that may be given once, through its `parse`.
pub(crate) fn once<T>(
    slot: &mut Option<T>,
    parser: &mut lexopt::Parser,
    flag: &str,
    parse: impl FnOnce(&str) -> Result<T, String>,
) -> Result<(), String> {
    set_once(slot, parse(&next_str(parser)?)?, flag)
}

/// `--build`: any key the packs use.
pub(crate) fn parse_build(s: &str) -> Result<String, String> {
    if s.is_empty() {
        return Err("--build needs a genome build key, e.g. hg38".to_owned());
    }
    Ok(s.to_owned())
}

/// `--sample`: a `VCF` column name, so not empty and without tabs, line breaks or other control
/// characters.
pub(crate) fn parse_sample(s: &str) -> Result<String, String> {
    if s.trim().is_empty() {
        return Err("--sample needs a name: it is the VCF sample column".to_owned());
    }
    if s.chars().any(char::is_control) {
        return Err(format!(
            "--sample {s:?} has a tab, line break or control character: it is a VCF column name"
        ));
    }
    Ok(s.to_owned())
}

/// The catalogue format, which means nothing without a catalogue.
pub(crate) fn catalog_format(
    given: Option<CatalogFormat>,
    has_catalog: bool,
) -> Result<CatalogFormat, String> {
    if given.is_some() && !has_catalog {
        return Err("--catalog-format needs --catalog <FILE>".to_owned());
    }
    Ok(given.unwrap_or_default())
}

#[cfg(test)]
#[path = "cli_tests.rs"]
mod tests;

#[cfg(test)]
mod vcf_format_tests {
    use std::ffi::OsString;

    use tralala_core::vcf::VcfFormat;

    use crate::cli::{Command, parse_cli};

    fn parse_call(extra: &str) -> Result<VcfFormat, String> {
        let line = if extra.is_empty() {
            "call -r a.bam -f a.fa -p packs -o a.vcf".to_owned()
        } else {
            format!("call -r a.bam -f a.fa -p packs -o a.vcf {extra}")
        };
        match parse_cli(line.split(' ').map(OsString::from))? {
            Command::Call(args) => Ok(args.vcf_format),
            other => Err(format!("expected Call, got {other:?}")),
        }
    }

    #[test]
    fn vcf_format_defaults_to_v42_and_parses_all_aliases() {
        assert_eq!(parse_call("").unwrap(), VcfFormat::V42);
        for tok in ["4.2", "v4.2", "V4.2"] {
            assert_eq!(
                parse_call(&format!("--vcf-format {tok}")).unwrap(),
                VcfFormat::V42,
                "{tok}"
            );
        }
        for tok in ["4.5", "v4.5", "V4.5", "ga4gh", "GA4GH", "Ga4Gh"] {
            assert_eq!(
                parse_call(&format!("--vcf-format {tok}")).unwrap(),
                VcfFormat::V45,
                "{tok}"
            );
        }
    }

    #[test]
    fn vcf_format_rejects_unknown_and_duplicate_values() {
        for bad in ["4.3", "4.4", "5.0", "vcf45", "invalid"] {
            let err = parse_call(&format!("--vcf-format {bad}")).unwrap_err();
            assert!(
                err.contains("unknown --vcf-format") && err.contains("4.2|4.5|ga4gh"),
                "{bad}: {err}"
            );
        }
        let dup = parse_call("--vcf-format 4.2 --vcf-format 4.5").unwrap_err();
        assert_eq!(dup, "--vcf-format given more than once");
    }
}
