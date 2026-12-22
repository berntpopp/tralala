//! Locus catalogue loading for `call`, `sinks` and `validate-catalog`: packs and external catalogues.

use std::collections::HashSet;
use std::fs;
use std::io::{self, Write};
use std::path::{Path, PathBuf};

use tralala_core::catalog::{
    LocusSpec, load_pack_json, merge_pack_overrides, parse_bed_catalog, parse_eh_catalog,
    parse_trgt_catalog,
};
use tralala_core::error::CoreError;

use crate::cli::CatalogFormat;

/// `(pack file, locus)` per pack used: a pack file, or every pack in a directory with `build`.
fn load_packs_path(path: &Path, build: &str) -> Result<Vec<(PathBuf, LocusSpec)>, String> {
    if path.is_file() {
        let text = fs::read_to_string(path)
            .map_err(|e| format!("failed reading pack '{}': {e}", path.display()))?;
        let spec = load_pack_json(&text, build)
            .map_err(|e| format!("invalid pack '{}': {e}", path.display()))?;
        return Ok(vec![(path.to_path_buf(), spec)]);
    }
    if !path.is_dir() {
        return Err(format!("packs path '{}' does not exist", path.display()));
    }
    let mut entries: Vec<_> = fs::read_dir(path)
        .map_err(|e| format!("failed reading directory '{}': {e}", path.display()))?
        .collect::<Result<Vec<_>, _>>()
        .map_err(|e| e.to_string())?;
    entries.sort_by_key(fs::DirEntry::file_name);

    let mut candidate_files = Vec::new();
    for entry in entries {
        let p = entry.path();
        if p.is_dir() {
            let nested = p.join("pack.json");
            if nested.is_file() {
                candidate_files.push(nested);
            }
        } else if p.extension().and_then(|s| s.to_str()) == Some("json") {
            candidate_files.push(p);
        }
    }
    if candidate_files.is_empty() {
        return Err(format!("no pack JSON files found in '{}'", path.display()));
    }
    let mut loci = Vec::with_capacity(candidate_files.len());
    for file_path in candidate_files {
        let text = fs::read_to_string(&file_path)
            .map_err(|e| format!("failed reading '{}': {e}", file_path.display()))?;
        match load_pack_json(&text, build) {
            Ok(spec) => loci.push((file_path, spec)),
            // A directory is a pack set: a pack without this build is skipped, not fatal.
            Err(e @ CoreError::MissingBuild { .. }) => {
                let _ = writeln!(
                    io::stderr().lock(),
                    "tralala: note: skipping pack '{}': {e}",
                    file_path.display()
                );
            }
            Err(e) => return Err(format!("invalid pack '{}': {e}", file_path.display())),
        }
    }
    Ok(loci)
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
) -> Result<Vec<LocusSpec>, String> {
    let text = fs::read_to_string(path)
        .map_err(|e| format!("failed reading catalog '{}': {e}", path.display()))?;
    let resolved = detect_catalog_format(path, &text, fmt);
    let res = match resolved {
        CatalogFormat::Pack => load_pack_json(&text, build).map(|s| vec![s]),
        CatalogFormat::Eh => parse_eh_catalog(&text),
        CatalogFormat::Trgt => parse_trgt_catalog(&text),
        CatalogFormat::Bed | CatalogFormat::Auto => parse_bed_catalog(&text),
    };
    res.map_err(|e| format!("catalog parse error in '{}': {e}", path.display()))
}

pub(crate) fn load_combined_catalog(
    packs: Option<&Path>,
    catalog: Option<&Path>,
    fmt: CatalogFormat,
    build: &str,
) -> Result<Vec<LocusSpec>, String> {
    load_catalog_and_packs(packs, catalog, fmt, build).map(|(loci, _)| loci)
}

/// `(pack id, pack file)` of every pack used.
pub(crate) type PackFiles = Vec<(String, PathBuf)>;

/// [`load_combined_catalog`] plus `(pack id, pack file)` of every pack used.
pub(crate) fn load_catalog_and_packs(
    packs: Option<&Path>,
    catalog: Option<&Path>,
    fmt: CatalogFormat,
    build: &str,
) -> Result<(Vec<LocusSpec>, PackFiles), String> {
    let (files, pack_loci): (Vec<_>, Vec<_>) = packs
        .map(|p| load_packs_path(p, build))
        .transpose()?
        .unwrap_or_default()
        .into_iter()
        .map(|(f, spec)| ((spec.id.clone(), f), spec))
        .unzip();
    let cat_loci = catalog
        .map(|c| load_catalog_file(c, fmt, build))
        .transpose()?;
    // A pack replaces the catalog line for the same locus (#7, #33, design §4.4).
    let all = merge_pack_overrides(pack_loci, cat_loci.unwrap_or_default())
        .map_err(|e| format!("pack set on build {build}: {e}"))?;
    if all.is_empty() {
        return Err("catalog contains 0 loci".to_owned());
    }
    let mut seen_ids = HashSet::with_capacity(all.len());
    for loc in &all {
        if !seen_ids.insert(loc.id.as_str()) {
            return Err(format!(
                "duplicate locus ID '{}' in combined catalog",
                loc.id
            ));
        }
    }
    Ok((all, files))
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
