//! Whether the reference holds a second copy of the pseudoautosomal regions, on chrY (#13).
//!
//! Sets for alignment mask it with `N`; plain downloads often do not. The sequence itself tells.

use tralala_core::catalog::ChromClass;

use super::bam_convert::resolve_fasta_contig_name;
use crate::error::IoError;
use crate::fasta::IndexedFasta;

/// Places read in a region, and bases at each: one block of the file per place. The assembly
/// gaps of an unmasked region cover a few places, never all.
const PROBES: u64 = 32;
const PROBE_BP: u64 = 64;

/// The class of a locus of `class` at `span` of its contig in `fasta`: in a pseudoautosomal
/// region it depends on the chrY copy ([`ChromClass::with_par_copy`]).
pub(super) fn chrom_class(
    fasta: &IndexedFasta,
    class: ChromClass,
    span: (u64, u64),
    contig_len: u64,
) -> Result<ChromClass, IoError> {
    let own = class.par_regions(contig_len);
    let (Some(region), Some(own)) = (class.par_index(span, contig_len), own) else {
        return Ok(class);
    };
    let copy = has_y_copy(fasta, region, span.0 - own[region].0)?;
    Ok(class.with_par_copy(copy))
}

/// Whether chrY of `fasta` has sequence in its pseudoautosomal region `region`, anywhere or
/// (in a partly masked one) `offset` into it, where the locus is. A chrY of no known assembly
/// counts as having it: where its regions lie cannot be told.
fn has_y_copy(fasta: &IndexedFasta, region: usize, offset: u64) -> Result<bool, IoError> {
    let Some(chr_y) = resolve_fasta_contig_name(fasta, "chrY") else {
        return Ok(false);
    };
    let len = fasta.contig_len(chr_y).unwrap_or(0);
    let Some(regions) = ChromClass::Y.par_regions(len) else {
        return Ok(true);
    };
    let (start0, end) = regions[region];
    let cell = &fasta.y_par_copy[region];
    let anywhere = if let Some(&known) = cell.get() {
        known
    } else {
        // The middle of each of `PROBES` equal parts: a mask off by some bases still counts.
        let part = (end - start0).div_euclid(PROBES);
        let middles = (0..PROBES).map(|k| start0 + part * k + part.div_euclid(2));
        let found = any_base(fasta, chr_y, middles)?;
        *cell.get_or_init(|| found)
    };
    Ok(anywhere || any_base(fasta, chr_y, std::iter::once(end.min(start0 + offset)))?)
}

/// Whether [`PROBE_BP`] bases from one of `starts` hold any but `N`.
fn any_base(
    fasta: &IndexedFasta,
    contig: &str,
    starts: impl Iterator<Item = u64>,
) -> Result<bool, IoError> {
    for at in starts {
        let bases = fasta.fetch_slice(contig, at, at + PROBE_BP)?;
        if bases.iter().any(|&b| b != b'N') {
            return Ok(true);
        }
    }
    Ok(false)
}

#[cfg(test)]
#[path = "par_copy_tests.rs"]
mod tests;
