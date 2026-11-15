//! Parser for 3-, 4-, 5-, and 6-column BED repeat catalogs.

use crate::catalog::struc::{FlatLocusInput, build_flat_locus_spec};
use crate::catalog::trgt::parse_trgt_info_fields;
use crate::catalog::types::{LocusCatalog, LocusSpec};
use crate::error::CoreError;
use crate::seq::{base_to_2bit, iupac_mask};

fn is_motif_list(token: &str) -> bool {
    if token.is_empty() {
        return false;
    }
    token
        .split(',')
        .all(|part| !part.is_empty() && part.bytes().all(|b| iupac_mask(b) != 0))
}

// Name column (col 4) must be strict ACGT to count as a motif; otherwise gene symbols like `HTT` or `CSTB` collide with IUPAC codes.
fn is_acgt_motif_list(token: &str) -> bool {
    !token.is_empty()
        && token
            .split(',')
            .all(|part| !part.is_empty() && part.bytes().all(|b| base_to_2bit(b).is_some()))
}

fn is_struc_expr(token: &str) -> bool {
    token == "<TR>" || (token.contains('(') && token.contains(')'))
}

fn infer_bed_fields(
    cols: &[&str],
    fallback_id: &str,
) -> Result<(String, Vec<String>, String), CoreError> {
    if cols.len() == 3 {
        return Ok((fallback_id.to_owned(), Vec::new(), "<TR>".to_owned()));
    }
    let c3 = cols[3].trim();
    if c3.contains('=') {
        return parse_trgt_info_fields(c3, fallback_id);
    }
    if cols.len() == 4 {
        if is_struc_expr(c3) {
            return Ok((fallback_id.to_owned(), Vec::new(), c3.to_owned()));
        }
        if is_acgt_motif_list(c3) {
            let motifs: Vec<String> = c3.split(',').map(str::to_owned).collect();
            let struc = if motifs.len() == 1 {
                format!("({})n", motifs[0])
            } else {
                "<TR>".to_owned()
            };
            return Ok((fallback_id.to_owned(), motifs, struc));
        }
        return Ok((c3.to_owned(), Vec::new(), "<TR>".to_owned()));
    }
    Ok(infer_bed5_or_6(cols, fallback_id))
}

fn infer_bed5_or_6(cols: &[&str], fallback_id: &str) -> (String, Vec<String>, String) {
    let c3 = cols[3].trim();
    let c4 = cols[4].trim();
    if c3.parse::<u32>().is_ok() && is_motif_list(c4) {
        let motifs: Vec<String> = c4.split(',').map(str::to_owned).collect();
        let struc = if motifs.len() == 1 {
            format!("({})n", motifs[0])
        } else {
            "<TR>".to_owned()
        };
        return (fallback_id.to_owned(), motifs, struc);
    }
    if is_struc_expr(c4) {
        return (c3.to_owned(), Vec::new(), c4.to_owned());
    }
    if is_motif_list(c4) && !c4.bytes().all(|b| b.is_ascii_digit()) {
        let motifs: Vec<String> = c4.split(',').map(str::to_owned).collect();
        let struc = if motifs.len() == 1 {
            format!("({})n", motifs[0])
        } else {
            "<TR>".to_owned()
        };
        return (c3.to_owned(), motifs, struc);
    }
    if is_acgt_motif_list(c3) {
        let id = if c4.parse::<f64>().is_ok() || c4 == "." {
            fallback_id.to_owned()
        } else {
            c4.to_owned()
        };
        let motifs: Vec<String> = c3.split(',').map(str::to_owned).collect();
        let struc = if motifs.len() == 1 {
            format!("({})n", motifs[0])
        } else {
            "<TR>".to_owned()
        };
        return (id, motifs, struc);
    }
    (c3.to_owned(), Vec::new(), "<TR>".to_owned())
}

fn parse_bed_line(line: &str, line_no: usize) -> Result<LocusSpec, CoreError> {
    let cols: Vec<&str> = if line.contains('\t') {
        line.split('\t').collect()
    } else {
        line.split_whitespace().collect()
    };
    if !(3..=6).contains(&cols.len()) {
        return Err(CoreError::InvalidCatalog(format!(
            "BED line {line_no}: expected 3..=6 columns, got {}",
            cols.len()
        )));
    }
    let chrom = cols[0].trim();
    if chrom.is_empty() {
        return Err(CoreError::InvalidCatalog(format!(
            "BED line {line_no}: empty chrom"
        )));
    }
    let start0: u64 = cols[1].trim().parse().map_err(|_| {
        CoreError::InvalidCatalog(format!("BED line {line_no}: invalid start0 '{}'", cols[1]))
    })?;
    let end: u64 = cols[2].trim().parse().map_err(|_| {
        CoreError::InvalidCatalog(format!("BED line {line_no}: invalid end '{}'", cols[2]))
    })?;
    if cols.len() == 6 {
        let strand = cols[5].trim();
        if !matches!(strand, "+" | "-" | ".") {
            return Err(CoreError::InvalidCatalog(format!(
                "BED line {line_no}: invalid BED6 strand '{strand}'"
            )));
        }
    }
    let fallback_id = format!("{chrom}_{start0}_{end}");
    let (id, motifs, struc) = infer_bed_fields(&cols, &fallback_id)?;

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
    .map_err(|e| match e {
        CoreError::InvalidCatalog(msg) => {
            CoreError::InvalidCatalog(format!("BED line {line_no}: {msg}"))
        }
        other => other,
    })
}

/// Parses a 3-, 4-, 5-, or 6-column BED repeat catalog into a `LocusCatalog`.
pub fn parse_bed_catalog(text: &str) -> Result<LocusCatalog, CoreError> {
    let mut out = Vec::new();
    for (idx, raw_line) in text.lines().enumerate() {
        let line = raw_line.trim();
        if line.is_empty()
            || line.starts_with('#')
            || line.starts_with("track ")
            || line.starts_with("browser ")
        {
            continue;
        }
        out.push(parse_bed_line(line, idx + 1)?);
    }
    Ok(out)
}
