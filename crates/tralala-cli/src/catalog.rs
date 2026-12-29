//! Locus catalogue loading for `call`, `sinks` and `validate-catalog`: packs and external catalogues.

use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::fs;
use std::io::{self, Write};
use std::path::{Path, PathBuf};

use serde::Deserialize;
use tralala_core::catalog::{
    LocusSpec, load_pack_json, merge_pack_overrides, parse_bed_catalog, parse_eh_catalog,
    parse_trgt_catalog,
};
use tralala_core::error::CoreError;

use crate::cli::CatalogFormat;
use crate::provenance::sha256_hex;

/// One pack or catalogue file, recorded as it was read: a later edit cannot change its digest.
#[derive(Debug, Clone)]
pub(crate) struct SourceFile {
    /// `pack` or `catalog`.
    pub(crate) role: &'static str,
    /// The pack's id (`None` for a catalogue).
    pub(crate) id: Option<String>,
    pub(crate) path: PathBuf,
    pub(crate) size_bytes: u64,
    pub(crate) sha256: String,
}

impl SourceFile {
    fn new(role: &'static str, id: Option<&str>, path: &Path, text: &str) -> Self {
        Self {
            role,
            id: id.map(str::to_owned),
            path: path.to_path_buf(),
            size_bytes: text.len() as u64,
            sha256: sha256_hex(text.as_bytes()),
        }
    }
}

/// The merged locus set of a run and the files it came from, packs first.
#[derive(Debug)]
pub(crate) struct LoadedCatalog {
    pub(crate) loci: Vec<LocusSpec>,
    pub(crate) sources: Vec<SourceFile>,
}

/// The text file `path`; a gzip file gets an error that says so.
fn read_text(what: &str, path: &Path) -> Result<String, String> {
    let bytes =
        fs::read(path).map_err(|e| format!("failed reading {what} '{}': {e}", path.display()))?;
    if bytes.starts_with(&[0x1f, 0x8b]) {
        return Err(format!(
            "{what} '{}' is gzip-compressed: decompress it first (gunzip -k)",
            path.display()
        ));
    }
    String::from_utf8(bytes)
        .map_err(|_| format!("{what} '{}' is not a UTF-8 text file", path.display()))
}

/// The genome builds a pack has coordinates on (none when the text is no pack).
pub(crate) fn pack_builds(text: &str) -> BTreeSet<String> {
    #[derive(Deserialize)]
    struct Builds {
        // As `Value`: only the keys are used, but clippy forbids a map to a zero-sized type.
        builds: BTreeMap<String, serde_json::Value>,
    }
    serde_json::from_str::<Builds>(text)
        .map(|b| b.builds.into_keys().collect())
        .unwrap_or_default()
}

fn joined(builds: &BTreeSet<String>) -> String {
    let names: Vec<&str> = builds.iter().map(String::as_str).collect();
    names.join(", ")
}

/// The pack files of a directory: `<dir>/*/pack.json` and `<dir>/*.json`, by name.
pub(crate) fn pack_files(dir: &Path) -> Result<Vec<PathBuf>, String> {
    let mut entries: Vec<_> = fs::read_dir(dir)
        .map_err(|e| format!("failed reading directory '{}': {e}", dir.display()))?
        .collect::<Result<Vec<_>, _>>()
        .map_err(|e| e.to_string())?;
    entries.sort_by_key(fs::DirEntry::file_name);
    let mut files = Vec::new();
    for entry in entries {
        let p = entry.path();
        if p.is_dir() {
            let nested = p.join("pack.json");
            if nested.is_file() {
                files.push(nested);
            }
        } else if p.extension().and_then(|s| s.to_str()) == Some("json") {
            files.push(p);
        }
    }
    if files.is_empty() {
        return Err(format!("no pack JSON files found in '{}'", dir.display()));
    }
    Ok(files)
}

type LoadedPack = (SourceFile, LocusSpec);

/// The pack in one file, which must have `build`.
fn load_pack_file(path: &Path, build: &str) -> Result<LoadedPack, String> {
    let text = read_text("pack", path)?;
    let spec = load_pack_json(&text, build).map_err(|e| {
        let builds = pack_builds(&text);
        let known = if builds.is_empty() || builds.contains(build) {
            String::new()
        } else {
            format!(" (its builds: {})", joined(&builds))
        };
        format!("invalid pack '{}': {e}{known}", path.display())
    })?;
    Ok((SourceFile::new("pack", Some(&spec.id), path, &text), spec))
}

/// Every pack used: a pack file, or every pack in a directory with `build`.
fn load_packs_path(path: &Path, build: &str) -> Result<Vec<LoadedPack>, String> {
    if path.is_file() {
        return load_pack_file(path, build).map(|p| vec![p]);
    }
    if !path.is_dir() {
        return Err(format!("packs path '{}' does not exist", path.display()));
    }
    let (mut packs, mut skipped, mut known) = (Vec::new(), Vec::new(), BTreeSet::new());
    for file in pack_files(path)? {
        let text = read_text("pack", &file)?;
        let builds = pack_builds(&text);
        match load_pack_json(&text, build) {
            Ok(spec) => packs.push((SourceFile::new("pack", Some(&spec.id), &file, &text), spec)),
            // A directory is a pack set: a pack without this build is skipped, not fatal.
            Err(e @ CoreError::MissingBuild { .. }) => {
                known.extend(builds);
                skipped.push(format!("skipping pack '{}': {e}", file.display()));
            }
            Err(e) => return Err(format!("invalid pack '{}': {e}", file.display())),
        }
    }
    if packs.is_empty() {
        return Err(format!(
            "none of the {} packs in '{}' has build '{build}': pass one of their builds with -b ({})",
            skipped.len(),
            path.display(),
            joined(&known)
        ));
    }
    let mut err = io::stderr().lock();
    for s in skipped {
        let _ = writeln!(err, "tralala: note: {s}");
    }
    Ok(packs)
}

fn detect_catalog_format(path: &Path, text: &str, requested: CatalogFormat) -> CatalogFormat {
    if requested != CatalogFormat::Auto {
        return requested;
    }
    let trimmed = text.trim_start();
    if trimmed.starts_with('{') && trimmed.contains("tralala-locus-pack") {
        return CatalogFormat::Pack;
    }
    if trimmed.starts_with('[')
        || trimmed.starts_with('{')
        || path.extension().and_then(|s| s.to_str()) == Some("json")
    {
        return CatalogFormat::Eh;
    }
    let has_trgt_tags = text
        .lines()
        .find(|l| !l.trim().is_empty() && !l.starts_with('#'))
        .is_some_and(|l| l.contains("ID=") && l.contains("MOTIFS="));
    if has_trgt_tags {
        CatalogFormat::Trgt
    } else {
        CatalogFormat::Bed
    }
}

fn load_catalog_file(
    path: &Path,
    fmt: CatalogFormat,
    build: &str,
) -> Result<(SourceFile, Vec<LocusSpec>), String> {
    let text = read_text("catalog", path)?;
    let resolved = detect_catalog_format(path, &text, fmt);
    let res = match resolved {
        CatalogFormat::Pack => load_pack_json(&text, build).map(|s| vec![s]),
        CatalogFormat::Eh => parse_eh_catalog(&text),
        CatalogFormat::Trgt => parse_trgt_catalog(&text),
        CatalogFormat::Bed | CatalogFormat::Auto => parse_bed_catalog(&text),
    };
    let loci = res.map_err(|e| format!("catalog parse error in '{}': {e}", path.display()))?;
    Ok((SourceFile::new("catalog", None, path, &text), loci))
}

/// The packs at `packs` and the lines of `catalog` that no pack covers.
pub(crate) fn load_combined_catalog(
    packs: Option<&Path>,
    catalog: Option<&Path>,
    fmt: CatalogFormat,
    build: &str,
) -> Result<LoadedCatalog, String> {
    let loaded = packs.map(|p| load_packs_path(p, build)).transpose()?;
    let (mut sources, pack_loci): (Vec<_>, Vec<_>) = loaded.unwrap_or_default().into_iter().unzip();
    let lines = catalog
        .map(|c| load_catalog_file(c, fmt, build))
        .transpose()?;
    let (file, cat_loci) = lines.map_or((None, Vec::new()), |(f, l)| (Some(f), l));
    sources.extend(file);
    // A pack replaces the catalog line for the same locus (#7, #33, design §4.4).
    let loci = merge_pack_overrides(pack_loci, cat_loci)
        .map_err(|e| format!("pack set on build {build}: {e}"))?;
    if loci.is_empty() {
        return Err("catalog contains 0 loci".to_owned());
    }
    let mut seen_ids = HashSet::with_capacity(loci.len());
    for loc in &loci {
        if !seen_ids.insert(loc.id.as_str()) {
            return Err(format!(
                "duplicate locus ID '{}' in combined catalog",
                loc.id
            ));
        }
    }
    Ok(LoadedCatalog { loci, sources })
}

/// Most strand warnings written in full.
const MAX_STRAND_NOTES: usize = 10;

/// Writes the strand `notes` of the loci as warnings, the first
/// [`MAX_STRAND_NOTES`] in full.
pub(crate) fn warn_opposite_strands(notes: impl Iterator<Item = String>) {
    let mut err = io::stderr().lock();
    let mut n = 0_usize;
    for note in notes {
        n += 1;
        if n <= MAX_STRAND_NOTES {
            let _ = writeln!(err, "tralala: warning: {note}");
        }
    }
    if n > MAX_STRAND_NOTES {
        let more = n - MAX_STRAND_NOTES;
        let _ = writeln!(err, "tralala: warning: {more} more loci like these");
    }
}
