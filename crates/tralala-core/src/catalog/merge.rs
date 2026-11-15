//! Pack-over-catalog precedence when packs and a TRGT/BED/EH catalog are loaded together (#7).

use crate::catalog::types::LocusSpec;

/// Whether catalog line `line` describes the same locus as pack-compiled `pack`: the same ID, or
/// (TRGT catalogs use gene IDs) an ID token equal to the pack's gene on an overlapping interval.
fn pack_covers(pack: &LocusSpec, line: &LocusSpec) -> bool {
    if pack.id == line.id {
        return true;
    }
    let Some(gene) = pack.pack_gene.as_deref() else {
        return false;
    };
    let names_gene = line.id.split(['_', '-', ':']).any(|t| t == gene) || line.id == gene;
    names_gene && pack.chrom == line.chrom && pack.start0 < line.end && line.start0 < pack.end
}

/// Packs first, then every catalog line no pack covers (design §4.4).
#[must_use]
pub fn merge_pack_overrides(packs: Vec<LocusSpec>, catalog: Vec<LocusSpec>) -> Vec<LocusSpec> {
    let kept: Vec<LocusSpec> = catalog
        .into_iter()
        .filter(|line| !packs.iter().any(|p| pack_covers(p, line)))
        .collect();
    let mut out = packs;
    out.extend(kept);
    out
}
