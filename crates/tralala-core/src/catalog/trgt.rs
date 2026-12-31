//! Parser for TRGT repeat catalog BED files (`chrom\tstart0\tend\tID=...;MOTIFS=...;STRUC=...`).

use crate::catalog::struc::{FlatLocusInput, build_flat_locus_spec};
use crate::catalog::types::{LocusCatalog, LocusSpec};
use crate::error::CoreError;

/// Parses a single `ID=...;MOTIFS=...;STRUC=...` info column into `(id, motifs, struc)`.
pub(crate) fn parse_trgt_info_fields(
    info: &str,
    default_id: &str,
) -> Result<(String, Vec<String>, String), CoreError> {
    let mut id: Option<String> = None;
    let mut motifs: Vec<String> = Vec::new();
    let mut struc: Option<String> = None;

    for kv in info.split(';').map(str::trim).filter(|s| !s.is_empty()) {
        let Some((key, val)) = kv.split_once('=') else {
            return Err(CoreError::InvalidCatalog(format!(
                "malformed TRGT key=value entry '{kv}'"
            )));
        };
        match key.trim() {
            "ID" => id = Some(val.trim().to_owned()),
            "MOTIFS" => {
                motifs = val
                    .split(',')
                    .map(str::trim)
                    .filter(|m| !m.is_empty())
                    .map(str::to_owned)
                    .collect();
            }
            "STRUC" => struc = Some(val.trim().to_owned()),
            _ => {}
        }
    }

    let final_id = id.unwrap_or_else(|| default_id.to_owned());
    let final_struc = if let Some(s) = struc {
        s
    } else if motifs.len() == 1 {
        format!("({})n", motifs[0])
    } else if !motifs.is_empty() {
        "<TR>".to_owned()
    } else {
        return Err(CoreError::InvalidCatalog(format!(
            "TRGT entry '{final_id}' missing both STRUC and MOTIFS"
        )));
    };
    Ok((final_id, motifs, final_struc))
}

fn parse_trgt_line(line: &str, line_no: usize) -> Result<LocusSpec, CoreError> {
    let cols: Vec<&str> = line.split('\t').collect();
    if cols.len() < 4 {
        return Err(CoreError::InvalidCatalog(format!(
            "TRGT line {line_no}: expected >= 4 tab-separated columns, got {}",
            cols.len()
        )));
    }
    let chrom = cols[0].trim();
    if chrom.is_empty() {
        return Err(CoreError::InvalidCatalog(format!(
            "TRGT line {line_no}: empty chromosome"
        )));
    }
    let start0: u64 = cols[1].trim().parse().map_err(|_| {
        CoreError::InvalidCatalog(format!("TRGT line {line_no}: invalid start0 '{}'", cols[1]))
    })?;
    let end: u64 = cols[2].trim().parse().map_err(|_| {
        CoreError::InvalidCatalog(format!("TRGT line {line_no}: invalid end '{}'", cols[2]))
    })?;
    let fallback_id = format!("{chrom}_{start0}_{end}");
    let (id, motifs, struc) = parse_trgt_info_fields(cols[3], &fallback_id)?;

    build_flat_locus_spec(FlatLocusInput {
        id,
        chrom: chrom.to_owned(),
        start0,
        end,
        struc: &struc,
        motifs_hint: &motifs,
        repeat_ids: &[],
        repeat_regions: &[],
        paralogs: Vec::new(),
    })
}

/// Parses a TRGT repeat catalog text into a `LocusCatalog`.
///
/// Automatically appends a `"spacer_lost"` fallback `ClassBranch` whenever a fixed literal
/// spacer sits between compatible repeat motifs (e.g. `(CAG)nCAACAG(CAG)n` or `(CGG)nAGG(CGG)n`).
pub fn parse_trgt_catalog(text: &str) -> Result<LocusCatalog, CoreError> {
    let mut catalog = Vec::new();
    for (idx, raw_line) in text.lines().enumerate() {
        let line = raw_line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let locus = parse_trgt_line(line, idx + 1).map_err(|e| match e {
            CoreError::InvalidCatalog(m) if !m.starts_with("TRGT line ") => {
                CoreError::InvalidCatalog(format!("TRGT line {} ('{line}'): {m}", idx + 1))
            }
            e => e,
        })?;
        catalog.push(locus);
    }
    Ok(catalog)
}
