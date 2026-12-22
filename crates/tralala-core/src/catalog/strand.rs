//! Catalogue lines whose motif is written on the other strand than the reference reads it.

use std::collections::HashSet;

use super::types::LocusSpec;
use crate::genotype::LocusRefContext;
use crate::seq::revcomp_bytes;

/// Bases of a unit compared at once: a whole unit up to this length, pieces of a longer one,
/// which are cheap to look up and survive the differences between long copies.
const WORD_BP: usize = 16;

/// Bases of `tract` at which a whole unit of one of `motifs` starts, in any rotation; of a unit
/// past [`WORD_BP`], a piece that long. Time grows with the lengths, not with their product.
fn unit_starts(tract: &[u8], motifs: &[Vec<u8>]) -> usize {
    let mut hit = vec![false; tract.len()];
    for m in motifs.iter().filter(|m| !m.is_empty()) {
        let k = m.len().min(WORD_BP);
        let round: Vec<u8> = m.iter().chain(&m[..k - 1]).copied().collect();
        let words: HashSet<&[u8]> = round.windows(k).collect();
        for (h, w) in hit.iter_mut().zip(tract.windows(k)) {
            *h |= words.contains(w);
        }
    }
    hit.iter().filter(|&&h| h).count()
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
