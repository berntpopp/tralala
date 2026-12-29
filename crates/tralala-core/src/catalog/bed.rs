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

/// `(id, motif hints, STRUC)` of a line naming its motif list `token`.
fn motif_fields(id: String, token: &str) -> (String, Vec<String>, String) {
    let motifs: Vec<String> = token.split(',').map(str::to_owned).collect();
    let struc = if motifs.len() == 1 {
        format!("({})n", motifs[0])
    } else {
        "<TR>".to_owned()
    };
    (id, motifs, struc)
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
            return Ok(motif_fields(fallback_id.to_owned(), c3));
        }
        return Ok((c3.to_owned(), Vec::new(), "<TR>".to_owned()));
    }
    infer_bed5_or_6(c3, cols[4].trim(), fallback_id)
}

/// Column 5 of a line whose column 4 is a strict `ACGT` motif list: `true` when it can only be
/// a motif list, `false` for a name (`HTT`, `AR` and `DMD` are made of IUPAC codes too).
/// `N` beside plain bases is a common repeat code (`GCN`) and also spells genes (`TTN`): an
/// error, because a wrong guess would genotype the wrong motif without any sign of it.
fn second_is_motif(c3: &str, c4: &str) -> Result<bool, CoreError> {
    if is_acgt_motif_list(c4) || c4.contains(',') {
        return Ok(true);
    }
    if c4
        .bytes()
        .all(|b| base_to_2bit(b).is_some() || b.eq_ignore_ascii_case(&b'N'))
    {
        return Err(CoreError::InvalidCatalog(format!(
            "columns 4 '{c3}' and 5 '{c4}' could each be the name or the motif; write the motif in column 5 as a structure, such as '({c4})n' or '({c3})n'"
        )));
    }
    Ok(false)
}

/// Name and motif from columns 4 and 5: name then motif, or motif then name when only column 4
/// is a strict `ACGT` motif list ([`second_is_motif`]).
fn infer_bed5_or_6(
    c3: &str,
    c4: &str,
    fallback_id: &str,
) -> Result<(String, Vec<String>, String), CoreError> {
    if is_struc_expr(c4) {
        return Ok((c3.to_owned(), Vec::new(), c4.to_owned()));
    }
    let first_is_motif = is_acgt_motif_list(c3);
    if is_motif_list(c4) && (!first_is_motif || second_is_motif(c3, c4)?) {
        let scored = c3.parse::<u32>().is_ok();
        let id = if scored { fallback_id } else { c3 };
        return Ok(motif_fields(id.to_owned(), c4));
    }
    if first_is_motif {
        let scored = c4.parse::<f64>().is_ok() || c4 == ".";
        let id = if scored { fallback_id } else { c4 };
        return Ok(motif_fields(id.to_owned(), c3));
    }
    Ok((c3.to_owned(), Vec::new(), "<TR>".to_owned()))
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
    let at_line = |e| match e {
        CoreError::InvalidCatalog(msg) => {
            CoreError::InvalidCatalog(format!("BED line {line_no}: {msg}"))
        }
        other => other,
    };
    let (id, motifs, struc) = infer_bed_fields(&cols, &fallback_id).map_err(at_line)?;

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
    .map_err(at_line)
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

#[cfg(test)]
#[path = "bed_tests.rs"]
mod tests;
