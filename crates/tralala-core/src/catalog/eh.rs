//! Parser for `ExpansionHunter` JSON variant catalogs.

use serde::Deserialize;

use crate::catalog::struc::{FlatLocusInput, build_flat_locus_spec};
use crate::catalog::types::{GenomicInterval, LocusCatalog, LocusSpec};
use crate::error::CoreError;

#[derive(Debug, Deserialize)]
#[serde(untagged)]
enum StringOrVec {
    Single(String),
    Multi(Vec<String>),
}

impl StringOrVec {
    fn into_vec(self) -> Vec<String> {
        match self {
            Self::Single(s) => vec![s],
            Self::Multi(v) => v,
        }
    }
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "PascalCase")]
struct RawEhRecord {
    locus_id: String,
    locus_structure: String,
    reference_region: StringOrVec,
    #[serde(default)]
    variant_id: Option<StringOrVec>,
    #[serde(default)]
    offtarget_regions: Vec<String>,
    #[serde(default)]
    variant_type: Option<StringOrVec>,
}

impl RawEhRecord {
    /// `VariantType` lists only `SmallVariant`s (e.g. SMN `(A|T)`): no repeat to genotype.
    fn is_small_variant_only(&self) -> bool {
        let types = match &self.variant_type {
            Some(StringOrVec::Single(s)) => std::slice::from_ref(s),
            Some(StringOrVec::Multi(v)) => v.as_slice(),
            None => return false,
        };
        !types.is_empty() && types.iter().all(|t| t == "SmallVariant")
    }
}

/// Parses a `"chrom:start0-end"` region string into `(chrom, start0, end)`.
pub(crate) fn parse_region_str(region: &str) -> Result<(String, u64, u64), CoreError> {
    let (chrom, coords) = region.trim().rsplit_once(':').ok_or_else(|| {
        CoreError::InvalidCatalog(format!("invalid region '{region}': missing ':'"))
    })?;
    let (s_str, e_str) = coords.split_once('-').ok_or_else(|| {
        CoreError::InvalidCatalog(format!("invalid region '{region}': missing '-'"))
    })?;
    let start0: u64 = s_str
        .trim()
        .parse()
        .map_err(|_| CoreError::InvalidCatalog(format!("invalid start0 in region '{region}'")))?;
    let end: u64 = e_str
        .trim()
        .parse()
        .map_err(|_| CoreError::InvalidCatalog(format!("invalid end in region '{region}'")))?;
    if chrom.trim().is_empty() || start0 > end {
        return Err(CoreError::InvalidCatalog(format!(
            "invalid coordinates in region '{region}'"
        )));
    }
    Ok((chrom.trim().to_owned(), start0, end))
}

fn compile_eh_record(rec: RawEhRecord) -> Result<LocusSpec, CoreError> {
    let region_strs = rec.reference_region.into_vec();
    if region_strs.is_empty() {
        return Err(CoreError::InvalidCatalog(format!(
            "ExpansionHunter locus '{}' has empty ReferenceRegion",
            rec.locus_id
        )));
    }
    let mut chrom_opt: Option<String> = None;
    let mut repeat_regions = Vec::with_capacity(region_strs.len());
    let mut min_start = u64::MAX;
    let mut max_end = 0_u64;

    for r_str in &region_strs {
        let (c, s, e) = parse_region_str(r_str)?;
        if let Some(prev_c) = &chrom_opt {
            if prev_c != &c {
                return Err(CoreError::InvalidCatalog(format!(
                    "locus '{}' spans multiple contigs ('{prev_c}' vs '{c}')",
                    rec.locus_id
                )));
            }
        } else {
            chrom_opt = Some(c);
        }
        // Gaps between repeats are built from consecutive regions, so order must ascend.
        if let Some(&(prev_s, prev_e)) = repeat_regions.last()
            && (s < prev_s || e < prev_e)
        {
            return Err(CoreError::InvalidCatalog(format!(
                "locus '{}' ReferenceRegion '{r_str}' precedes the previous region; list regions in ascending order",
                rec.locus_id
            )));
        }
        min_start = min_start.min(s);
        max_end = max_end.max(e);
        repeat_regions.push((s, e));
    }

    let mut paralogs = Vec::with_capacity(rec.offtarget_regions.len());
    for oft in &rec.offtarget_regions {
        let (c, s, e) = parse_region_str(oft)?;
        paralogs.push(GenomicInterval {
            chrom: c,
            start0: s,
            end: e,
            note: Some("OfftargetRegion".to_owned()),
        });
    }
    let repeat_ids = rec.variant_id.map_or_else(Vec::new, StringOrVec::into_vec);

    build_flat_locus_spec(FlatLocusInput {
        id: rec.locus_id,
        chrom: chrom_opt.unwrap_or_default(),
        start0: min_start,
        end: max_end,
        struc: &rec.locus_structure,
        motifs_hint: &[],
        repeat_ids: &repeat_ids,
        repeat_regions: &repeat_regions,
        paralogs,
    })
}

/// Parses an `ExpansionHunter` variant catalog JSON array (or single object) into a `LocusCatalog`.
pub fn parse_eh_catalog(json_str: &str) -> Result<LocusCatalog, CoreError> {
    let trimmed = json_str.trim();
    let parse_err =
        |e: serde_json::Error| CoreError::InvalidCatalog(format!("EH JSON parse error: {e}"));
    let records: Vec<RawEhRecord> = if trimmed.starts_with('{') {
        vec![serde_json::from_str(trimmed).map_err(parse_err)?]
    } else {
        serde_json::from_str(trimmed).map_err(parse_err)?
    };
    // ponytail: SmallVariant-only entries are skipped silently (core has no warning channel).
    records
        .into_iter()
        .filter(|rec| !rec.is_small_variant_only())
        .map(compile_eh_record)
        .collect()
}
