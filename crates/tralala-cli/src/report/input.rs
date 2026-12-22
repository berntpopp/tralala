//! Reading the `call --json` document: its schema, what the run recorded about itself, and
//! whether the packs of the report are the packs of the run.

use std::collections::BTreeMap;

use serde::Deserialize;
use serde::de::IgnoredAny;
use tralala_core::vcf::CALL_JSON_SCHEMA;

use super::model::{CallJson, Pack};
use crate::provenance::Provenance;

/// The fields every `JSON` with a `schema` has. [`CallJson`] takes a default for an absent
/// field, as older versions wrote fewer; with a schema an absent one means that the two sides
/// disagree, which must not pass as an empty flag list or a missing band.
#[derive(Debug, Deserialize)]
#[expect(dead_code, reason = "only the presence of the fields is checked")]
struct Complete {
    version: IgnoredAny,
    sample: IgnoredAny,
    loci: Vec<CompleteLocus>,
}

#[derive(Debug, Deserialize)]
#[expect(dead_code, reason = "only the presence of the fields is checked")]
struct CompleteLocus {
    locus_id: IgnoredAny,
    chrom: IgnoredAny,
    pos_1based: IgnoredAny,
    end_1based: IgnoredAny,
    motifs: IgnoredAny,
    gq: IgnoredAny,
    filter: IgnoredAny,
    alleles: Vec<CompleteAllele>,
    read_counts: IgnoredAny,
    pack_gene: IgnoredAny,
    str_band: IgnoredAny,
    str_zyg: IgnoredAny,
    str_flags: IgnoredAny,
    biallelic_ridge: IgnoredAny,
    both_alleles_ge: IgnoredAny,
    capture_lower_bound: IgnoredAny,
    low_support: IgnoredAny,
}

#[derive(Debug, Deserialize)]
#[expect(dead_code, reason = "only the presence of the fields is checked")]
struct CompleteAllele {
    repcn: IgnoredAny,
    ci_lo: IgnoredAny,
    ci_hi: IgnoredAny,
    allele_bp: IgnoredAny,
    branch_id: IgnoredAny,
}

/// Parses a `call --json` document. One without `schema` (before it was written) is read as far
/// as it goes; one with another schema, or with this one but incomplete, is an error.
pub(crate) fn parse_call(text: &str) -> Result<CallJson, String> {
    let mut call: CallJson = serde_json::from_str(text).map_err(|e| e.to_string())?;
    match call.schema.as_deref() {
        None => {}
        Some(CALL_JSON_SCHEMA) => {
            serde_json::from_str::<Complete>(text).map_err(|e| e.to_string())?;
        }
        Some(other) => {
            return Err(format!(
                "its schema is '{other}', this version reads '{CALL_JSON_SCHEMA}': use the report of the version that made the calls"
            ));
        }
    }
    // Shown with the locus like the caller's own flags, so that it is never plainly normal.
    let odd = (call.provenance.as_ref()).map_or(&[][..], |p| p.reference_mismatch.as_slice());
    for l in call.loci.iter_mut().filter(|l| odd.contains(&l.locus_id)) {
        l.str_flags.push(REFERENCE_MISMATCH.to_owned());
    }
    Ok(call)
}

/// The page's flag for a locus of [`Provenance::reference_mismatch`].
pub(crate) const REFERENCE_MISMATCH: &str = "REFERENCE_MISMATCH";

/// What the run recorded about its settings, from the provenance fields; from the command line
/// for a run before they were written.
#[derive(Debug, Default, PartialEq, Eq)]
pub(crate) struct RunInfo {
    /// `sr`, `hifi`, `ont` or `clr`, when known.
    pub(crate) tech: Option<String>,
    /// How `tech` was decided when not by `--tech`: `header` or `reads`.
    pub(crate) tech_from: Option<String>,
    /// The `--assay` given, `None` for `auto`.
    pub(crate) assay: Option<String>,
    /// The build key, when known.
    pub(crate) build: Option<String>,
}

impl RunInfo {
    pub(crate) fn of(p: Option<&Provenance>) -> Self {
        let Some(p) = p else { return Self::default() };
        // `assay` is always written by the versions that record the settings.
        if p.assay.is_none() {
            let cmd = p.command_line.as_str();
            let given = |name| run_option(cmd, name).map(str::to_owned);
            return Self {
                tech: given("--tech"),
                tech_from: None,
                assay: given("--assay"),
                build: Some(command_build(cmd).to_owned()),
            };
        }
        Self {
            tech: p.tech.clone(),
            tech_from: p.tech_source.clone().filter(|s| s != "user"),
            assay: p.assay.clone().filter(|a| a != "auto"),
            build: p.build.clone().or_else(|| p.reference_build.clone()),
        }
    }
}

/// The `-b` / `--build` of a recorded command line, default `hg38`.
pub(crate) fn command_build(command_line: &str) -> &str {
    run_option(command_line, "-b")
        .or_else(|| run_option(command_line, "--build"))
        .unwrap_or("hg38")
}

/// The value of option `name` in a command line recorded as plain words: `--tech ont`,
/// `--tech=ont`, `-b hg19`, `-bhg19` or `-b=hg19`. `None` for `auto`.
pub(crate) fn run_option<'a>(command_line: &'a str, name: &str) -> Option<&'a str> {
    let mut words = command_line.split_whitespace();
    let long = name.starts_with("--");
    while let Some(w) = words.next() {
        let Some(rest) = w.strip_prefix(name) else {
            continue;
        };
        let value = match rest.strip_prefix('=') {
            Some(v) => Some(v),
            None if rest.is_empty() => words.next(),
            None if long => continue,
            None => Some(rest),
        };
        return value.filter(|v| *v != "auto");
    }
    None
}

/// Notes for the reader of the page: a `JSON` without `FILTER`s, and packs of the report that
/// are not those of the run (its bands come from the run, its ranges from the report's packs).
pub(crate) fn notes(call: &CallJson, packs: &BTreeMap<String, Pack>) -> Vec<String> {
    let mut out = Vec::new();
    if !call.filters_recorded() {
        out.push(FILTERS_NOT_RECORDED.to_owned());
    }
    let odd = (call.provenance.as_ref()).map_or(&[][..], |p| p.reference_mismatch.as_slice());
    if !odd.is_empty() {
        out.push(format!(
            "The reference does not hold the pack's repeat at {} of the {} loci ({}): calls there are not reliable. Check that the reference, the reads and the packs' coordinates belong together.",
            odd.len(),
            call.loci.len(),
            odd.join(", ")
        ));
    }
    let run: Vec<(&str, &str)> = (call.provenance.iter().flat_map(|p| &p.inputs))
        .filter(|f| f.role == "pack")
        .filter_map(|f| Some((f.id.as_deref()?, f.sha256.as_deref()?)))
        .filter(|(id, _)| call.loci.iter().any(|l| l.locus_id == *id))
        .collect();
    let list = |ids: &[&str]| {
        let shown = ids.iter().take(5).copied().collect::<Vec<_>>().join(", ");
        let more = if ids.len() > 5 { ", ..." } else { "" };
        format!("{shown}{more}")
    };
    let changed: Vec<&str> = (run.iter())
        .filter(|(id, sha)| packs.get(*id).is_some_and(|p| p.sha256 != *sha))
        .map(|r| r.0)
        .collect();
    if !changed.is_empty() {
        out.push(format!(
            "{} of the locus packs given to the report differ from those the calls were made with ({}): the size ranges shown for them may not be the ones that set the classification.",
            changed.len(),
            list(&changed)
        ));
    }
    let missing: Vec<&str> = (run.iter())
        .filter(|(id, _)| !packs.contains_key(*id))
        .map(|r| r.0)
        .collect();
    if !missing.is_empty() {
        out.push(format!(
            "{} of the {} locus packs the calls were made with were not given to the report ({}): no disease, size ranges or population sizes are shown for them.",
            missing.len(),
            run.len(),
            list(&missing)
        ));
    }
    out
}

/// Shown when any locus of the `JSON` has no `filter`.
pub(crate) const FILTERS_NOT_RECORDED: &str = "Filters not recorded: this call JSON was written before it carried the VCF FILTER values, so a locus shown here as normal may be filtered (e.g. LowGQ) in the VCF. Check its FILTER column, or call again.";

/// Stands for whatever [`redact_call`] removed.
const REDACTED: &str = "(redacted)";

fn file_name(path: &str) -> &str {
    path.rsplit(['/', '\\']).next().unwrap_or_default()
}

/// Whether `sample` is an alias set with `-s`: recorded as such, and in any letter case neither
/// an `SM` tag of the reads nor the name of a reads file. An older run record does not say, so it
/// is taken as the reads'.
fn is_alias(p: &Provenance, sample: &str) -> bool {
    let sample = sample.to_lowercase();
    let named_like = |f: &str| {
        let f = f.to_lowercase();
        f == sample || f.starts_with(&format!("{sample}."))
    };
    let mut tags = p.read_group_sm.iter().chain(&p.read_group_samples);
    p.sample_source.as_deref() == Some("user")
        && tags.all(|t| t.to_lowercase() != sample)
        && !(p.inputs.iter()).any(|f| f.role.starts_with("reads") && named_like(file_name(&f.path)))
}

/// Removes what can name a person or a place from the call: [`redact`] on the run record, and the
/// sample name unless it [is an alias](is_alias). Returns whether the sample name was removed.
pub(crate) fn redact_call(call: &mut CallJson) -> bool {
    let alias = (call.provenance.as_ref()).is_some_and(|p| is_alias(p, &call.sample));
    if !alias {
        REDACTED.clone_into(&mut call.sample);
    }
    if let Some(p) = &mut call.provenance {
        redact(p);
    }
    !alias
}

/// Removes from the run record the reads' sample tags, a sample name that is not an alias, the
/// command line, every directory, and the file names that are the user's own: all but those of
/// packs and the reference index, and of these the ones that repeat a name of the reads.
pub(crate) fn redact(p: &mut Provenance) {
    let mut names = Vec::new();
    if !is_alias(p, &p.sample) {
        names.push(std::mem::replace(&mut p.sample, REDACTED.to_owned()));
    }
    names.extend(p.read_group_sm.take());
    names.append(&mut p.read_group_samples);
    for f in p.inputs.iter().filter(|f| f.role.starts_with("reads")) {
        let stem = file_name(&f.path).split('.').next().unwrap_or_default();
        names.push(stem.to_owned());
    }
    names.retain(|n| !n.is_empty());
    let names: Vec<String> = names.iter().map(|n| n.to_lowercase()).collect();
    REDACTED.clone_into(&mut p.command_line);
    for f in &mut p.inputs {
        let name = file_name(&f.path);
        let shown = matches!(f.role.as_str(), "pack" | "reference_fai")
            && !names.iter().any(|n| name.to_lowercase().contains(n));
        f.path = if shown { name } else { REDACTED }.to_owned();
    }
}
