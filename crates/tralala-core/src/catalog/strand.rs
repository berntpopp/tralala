//! Catalogue lines whose motif is written on the other strand than the reference reads it.

use super::types::LocusSpec;
use crate::genotype::LocusRefContext;
use crate::seq::revcomp_bytes;

/// Bases of `tract` at which a whole unit of one of `motifs`, in any rotation, starts.
fn unit_starts(tract: &[u8], motifs: &[Vec<u8>]) -> usize {
    let rotated = |unit: &[u8], m: &[u8]| {
        (0..m.len()).any(|r| unit[..m.len() - r] == m[r..] && unit[m.len() - r..] == m[..r])
    };
    (0..tract.len())
        .filter(|&i| {
            motifs
                .iter()
                .any(|m| (tract.get(i..i + m.len())).is_some_and(|u| rotated(u, m)))
        })
        .count()
}

/// Advice for a catalogue line (not a pack) whose reference tract is mostly the reverse
/// complement of its motifs. Motifs are read on the reference's `+` strand; a `BED` strand
/// column does not turn them, because catalogues with a `-` differ in which strand they write.
#[must_use]
pub fn opposite_strand_note(locus: &LocusSpec, ctx: &LocusRefContext) -> Option<String> {
    if locus.pack_gene.is_some() {
        return None;
    }
    let at = |x: u64| usize::try_from(x.saturating_sub(ctx.win_start0)).ok();
    let tract = ctx.ref_window.get(at(locus.start0)?..at(locus.end)?)?;
    let turned: Vec<Vec<u8>> = (locus.motifs_ref_oriented.iter())
        .map(|m| revcomp_bytes(m))
        .collect();
    let (as_given, reversed) = (
        unit_starts(tract, &locus.motifs_ref_oriented),
        unit_starts(tract, &turned),
    );
    if 2 * reversed < tract.len() || reversed <= 2 * as_given {
        return None;
    }
    let names = |ms: &[Vec<u8>]| {
        let v: Vec<_> = ms.iter().map(|m| String::from_utf8_lossy(m)).collect();
        v.join(",")
    };
    Some(format!(
        "locus '{}' ({}:{}-{}): the reference repeat reads {}, the reverse complement of the catalogue motif {}; motifs are taken on the reference's + strand whatever the strand column says, so write {} there",
        locus.id,
        locus.chrom,
        locus.start0,
        locus.end,
        names(&turned),
        names(&locus.motifs_ref_oriented),
        names(&turned),
    ))
}

#[cfg(test)]
#[path = "strand_tests.rs"]
mod tests;
