//! Pack-over-catalog precedence when packs and a TRGT/BED/EH catalog are loaded together (#7).

use crate::catalog::contig::canonical_human_contig_id;
use crate::catalog::types::LocusSpec;
use crate::error::CoreError;

/// Whether two contig names mean the same contig: human aliases (`chr4`, `4`, `NC_000004.12`;
/// [`canonical_human_contig_id`], as the reference and the reads are matched), any other name
/// without regard to case or a `chr` prefix.
fn same_contig(a: &str, b: &str) -> bool {
    if a == b {
        return true;
    }
    let bare = |c: &'_ str| -> String {
        let c = c.to_ascii_lowercase();
        c.strip_prefix("chr").map_or(c.clone(), str::to_owned)
    };
    match (canonical_human_contig_id(a), canonical_human_contig_id(b)) {
        (Some(x), Some(y)) => x == y,
        (None, None) => bare(a) == bare(b),
        _ => false,
    }
}

/// Same contig and overlapping half-open intervals.
fn loci_overlap(a: &LocusSpec, b: &LocusSpec) -> bool {
    a.start0 < b.end && b.start0 < a.end && same_contig(&a.chrom, &b.chrom)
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::catalog::parse_trgt_catalog;

    #[test]
    fn a_pack_covers_its_locus_under_every_contig_alias() -> Result<(), CoreError> {
        let line = |chrom: &str, id: &str| {
            parse_trgt_catalog(&format!(
                "{chrom}\t100\t160\tID={id};MOTIFS=CAG;STRUC=(CAG)n\n"
            ))
        };
        let cases = [
            ("chr4", "chr4", 1),
            ("chr4", "4", 1),
            ("chr4", "NC_000004.12", 1),
            ("4", "NC_000004.12", 1),
            ("chrM", "NC_012920.1", 1),
            ("chrX", "NC_000023.11", 1),
            ("scaffold_9", "Scaffold_9", 1),
            ("chr4", "NC_000005.10", 2),
            ("chr4", "NC_000004x.1", 2),
            ("scaffold_9", "scaffold_8", 2),
        ];
        for (pack, cat, want) in cases {
            let n = merge_pack_overrides(line(pack, "P")?, line(cat, "C")?)?.len();
            assert_eq!(n, want, "{pack} / {cat}");
        }
        Ok(())
    }
}
