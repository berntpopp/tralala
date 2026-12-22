//! Consistency checks of a parsed locus pack: what would load, but silently change a call.
//!
//! The pack schema (`schemas/locus-pack.schema.json` of the simulator) forbids all of it, but a
//! user's own pack has only this loader and `validate-catalog` to catch a typo: a band label
//! outside the vocabulary read as `unaffected`, a misspelt rule as `monoallelic`.

use std::collections::BTreeSet;

use crate::catalog::contig::canonical_human_contig_id;
use crate::catalog::pack_raw::{RawBand, RawPack, RawSegment, parse_chrom_class};
use crate::catalog::types::{ChromClass, DEFAULT_BRANCH_ID};
use crate::clinical::BAND_SEVERITY;
use crate::error::CoreError;

const CLASS_LABELS: [&str; 4] = ["benign", "pathogenic", "uncertain", "risk"];
const ZYGOSITY_RULES: [&str; 2] = ["monoallelic", "biallelic"];

fn invalid(msg: String) -> CoreError {
    CoreError::InvalidCatalog(msg)
}

/// `err` with the pack it is about; a missing build names its pack itself.
pub(super) fn in_pack(id: &str, err: CoreError) -> CoreError {
    match err {
        CoreError::InvalidCatalog(msg) | CoreError::InvalidSequence(msg) => {
            invalid(format!("pack '{id}': {msg}"))
        }
        other => other,
    }
}

/// The pack in `json`, or an error with its `id` (when readable) and the position of the fault.
pub(super) fn parse_raw_pack(json: &str) -> Result<RawPack, CoreError> {
    serde_json::from_str(json).map_err(|e| {
        let err = invalid(format!("pack JSON parse error: {e}"));
        let value: Option<serde_json::Value> = serde_json::from_str(json).ok();
        match value.as_ref().and_then(|v| v.get("id")?.as_str()) {
            Some(id) => in_pack(id, err),
            None => err,
        }
    })
}

/// `value` must be one of `known`; `field` names it in the error.
fn check_word(field: &str, value: Option<&str>, known: &[&str]) -> Result<(), CoreError> {
    match value {
        Some(v) if !known.contains(&v) => Err(invalid(format!(
            "{field} '{v}' is not one of {}",
            known.join(", ")
        ))),
        _ => Ok(()),
    }
}

/// Known labels; bands ascending without overlap, so that only the last can be open-ended. A
/// gap is allowed: a count in it is `uncertain`.
fn check_bands(field: &str, bands: &[RawBand]) -> Result<(), CoreError> {
    let labels = BAND_SEVERITY.map(|l| l.0);
    let mut free_from = Some(0);
    for (i, b) in bands.iter().enumerate() {
        check_word(&format!("{field}[{i}].label"), Some(&b.label), &labels)?;
        if let Some(max) = b.max.filter(|&m| m < b.min) {
            return Err(invalid(format!(
                "{field}[{i}] ('{}') has min {} above max {max}",
                b.label, b.min
            )));
        }
        if free_from.is_none_or(|f| b.min < f) {
            return Err(invalid(format!(
                "{field}[{i}] ('{}', min {}) overlaps the band before it; list bands by ascending min, open-ended ones last",
                b.label, b.min
            )));
        }
        free_from = b.max.and_then(|m| m.checked_add(1));
    }
    Ok(())
}

/// Every id of `ids` once.
fn check_unique<'a>(what: &str, ids: impl Iterator<Item = &'a str>) -> Result<(), CoreError> {
    let mut seen = BTreeSet::new();
    for id in ids {
        if !seen.insert(id) {
            return Err(invalid(format!("{what} id '{id}' is used twice")));
        }
    }
    Ok(())
}

fn check_segment_names(pack: &RawPack) -> Result<(), CoreError> {
    let ids =
        |segs: &[RawSegment]| -> Vec<String> { segs.iter().map(|s| s.id().to_owned()).collect() };
    let base = ids(&pack.segments);
    check_unique("segments", base.iter().map(String::as_str))?;
    let known: BTreeSet<String> = (base.into_iter())
        .chain(pack.allele_classes.iter().flat_map(|c| ids(&c.segments)))
        .collect();
    let counted = (pack.ranges.iter()).flat_map(|r| r.counted_segments.iter().flatten());
    let named = (counted.map(|s| ("ranges.counted_segments", s)))
        .chain((pack.variant_rules.iter()).map(|r| ("variant_rules segment", &r.segment)));
    for (field, id) in named {
        if !known.contains(id) {
            let all: Vec<&str> = known.iter().map(String::as_str).collect();
            return Err(invalid(format!(
                "{field} '{id}' names no segment (the pack has {})",
                all.join(", ")
            )));
        }
    }
    Ok(())
}

fn check_classes(pack: &RawPack) -> Result<(), CoreError> {
    let ids = || pack.allele_classes.iter().map(|c| c.id.as_str());
    check_unique(
        "allele_classes",
        std::iter::once(DEFAULT_BRANCH_ID).chain(ids()),
    )?;
    for c in &pack.allele_classes {
        let field = |name: &str| format!("allele_classes '{}' {name}", c.id);
        check_word(&field("label"), c.label.as_deref(), &CLASS_LABELS)?;
        check_bands(&field("bands"), &c.bands)?;
    }
    Ok(())
}

/// The class sets the ploidy, so a human contig must not contradict it.
fn check_chrom_class(pack: &RawPack) -> Result<(), CoreError> {
    let class = parse_chrom_class(&pack.chrom_class)?;
    for (build, b) in &pack.builds {
        if canonical_human_contig_id(&b.chrom).is_some()
            && ChromClass::from_chrom_name(&b.chrom) != class
        {
            return Err(invalid(format!(
                "chrom_class '{}' contradicts builds.{build}.chrom '{}'",
                pack.chrom_class, b.chrom
            )));
        }
    }
    Ok(())
}

/// Labels, rules, bands and segment names of `pack`.
pub(super) fn check_pack(pack: &RawPack) -> Result<(), CoreError> {
    check_chrom_class(pack)?;
    check_segment_names(pack)?;
    check_classes(pack)?;
    for r in &pack.variant_rules {
        if r.net_len_mod3.is_some_and(|m| m > 2) {
            return Err(invalid(format!(
                "variant_rules '{}' net_len_mod3 must be 0, 1 or 2",
                r.id
            )));
        }
    }
    let Some(r) = &pack.ranges else {
        return Ok(());
    };
    check_bands("ranges.bands", &r.bands)?;
    for (field, rule) in [
        ("ranges.zygosity_rule", &r.zygosity_rule),
        ("ranges.risk_zygosity_rule", &r.risk_zygosity_rule),
    ] {
        check_word(field, rule.as_deref(), &ZYGOSITY_RULES)?;
    }
    Ok(())
}

#[cfg(test)]
#[path = "pack_check_tests.rs"]
mod tests;
