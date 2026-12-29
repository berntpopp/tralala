//! Pseudoautosomal loci on a reference that has their chrY copy too (`ChromClass::SplitParX`,
//! `SplitParY`; #13).
//!
//! The copies recombine, so a read says nothing about the chromosome it comes from: the aligner
//! places it on whichever copy fits better, or on either. An allele can lie wholly on the other
//! record, or both alleles on one that expects a single copy, and the call cannot show it.

use super::LocusCall;
use crate::catalog::LocusSpec;

/// `STR_FLAGS` entry (and `ParUnresolved` `FILTER`) of a call on one of two split copies.
pub const PAR_UNRESOLVED_FLAG: &str = "PAR_UNRESOLVED";

/// `VCF` header line of the `ParUnresolved` `FILTER` (written when a call carries the flag).
pub const PAR_UNRESOLVED_META: &str = "##FILTER=<ID=ParUnresolved,Description=\"Pseudoautosomal locus, and the reference has its chrY copy unmasked: reads of one copy can be aligned to the other, so an allele may be missing here or lie on the other record; GT has the copies of this chromosome only. Align to a reference with the chrY pseudoautosomal regions masked\">";

/// Flags a call at a split copy, with alleles or on a chromosome the sample does not have (reads
/// of the other copy can lie there, unseen, so the absence is not certain either). It is not
/// evidence of a normal sample, so `unaffected` becomes `inconclusive`; an allele that was seen
/// keeps its status.
pub(crate) fn mark(call: &mut LocusCall, locus: &LocusSpec) {
    let known = call.str_flags.iter().any(|f| f == PAR_UNRESOLVED_FLAG);
    let no_call = call.alleles.is_empty() && call.ploidy > 0;
    if !locus.chrom_class.is_split_par() || no_call || known {
        return;
    }
    if call.ploidy == 0 {
        call.gq = 0;
    }
    call.str_flags.push(PAR_UNRESOLVED_FLAG.to_owned());
    if call.str_zyg.as_deref() == Some("unaffected") {
        call.str_zyg = Some("inconclusive".to_owned());
    }
}

#[cfg(test)]
#[path = "par_split_tests.rs"]
mod tests;
