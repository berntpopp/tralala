//! Pack-over-catalog precedence when packs and a TRGT/BED/EH catalog are loaded together (#7).

use crate::catalog::types::LocusSpec;
use crate::error::CoreError;

/// Contig name without a `chr` prefix, so `chr4` and `4` (and `chrM` / `MT`) compare equal.
fn canonical_chrom(chrom: &str) -> &str {
    let bare = chrom
        .strip_prefix("chr")
        .or_else(|| chrom.strip_prefix("CHR"))
        .unwrap_or(chrom);
    if bare.eq_ignore_ascii_case("MT") {
        "M"
    } else {
        bare
    }
}

/// Same canonical contig and overlapping half-open intervals.
fn loci_overlap(a: &LocusSpec, b: &LocusSpec) -> bool {
    canonical_chrom(&a.chrom).eq_ignore_ascii_case(canonical_chrom(&b.chrom))
        && a.start0 < b.end
        && b.start0 < a.end
}

/// Whether catalog line `line` describes the same locus as pack-compiled `pack`: the same ID, or
/// any overlap with the pack's repeat interval (maintainer decision on #33).
fn pack_covers(pack: &LocusSpec, line: &LocusSpec) -> bool {
    pack.id == line.id || loci_overlap(pack, line)
}

/// Packs first, then every catalog line no pack covers (design §4.4). Two packs overlapping each
/// other would genotype the same tract twice, so that is an error.
pub fn merge_pack_overrides(
    packs: Vec<LocusSpec>,
    catalog: Vec<LocusSpec>,
) -> Result<Vec<LocusSpec>, CoreError> {
    for (i, a) in packs.iter().enumerate() {
        if let Some(b) = packs[i + 1..].iter().find(|b| loci_overlap(a, b)) {
            return Err(CoreError::InvalidCatalog(format!(
                "packs '{}' ({}:{}-{}) and '{}' ({}:{}-{}) overlap; load only one of them",
                a.id, a.chrom, a.start0, a.end, b.id, b.chrom, b.start0, b.end
            )));
        }
    }
    let kept: Vec<LocusSpec> = catalog
        .into_iter()
        .filter(|line| !packs.iter().any(|p| pack_covers(p, line)))
        .collect();
    let mut out = packs;
    out.extend(kept);
    Ok(out)
}
