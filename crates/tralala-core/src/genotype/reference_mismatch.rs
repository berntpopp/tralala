//! Pack loci whose repeat the reference does not hold at the pack's coordinates: another
//! reference than the pack was written for, or wrong coordinates. The reads collected there can
//! come from unrelated sequence, so no size or status of the locus rests on the pack's repeat.

use super::LocusCall;
use crate::repeat_mut::{RepeatMutStatus, VntrMutFilter};

/// `STR_FLAGS` entry (and `ReferenceMismatch` `FILTER`) of a call at such a locus.
pub const REFERENCE_MISMATCH_FLAG: &str = "REFERENCE_MISMATCH";

/// `VCF` header line of the `ReferenceMismatch` `FILTER` (written when a call carries the flag).
pub(crate) const REFERENCE_MISMATCH_META: &str = "##FILTER=<ID=ReferenceMismatch,Description=\"The reference does not hold the pack's repeat at this locus: the reads there may come from unrelated sequence, so the call is not reliable and has no clinical status. Check that the reference, the reads and the pack's coordinates belong together\">";

/// Flags the call at a locus the reference does not hold. Whatever was seen there, clinical and
/// mutation status become `inconclusive`: unlike at a split pseudoautosomal copy, an allele that
/// was seen may not be one of this locus.
pub fn mark(call: &mut LocusCall) {
    if call.str_flags.iter().any(|f| f == REFERENCE_MISMATCH_FLAG) {
        return;
    }
    call.str_flags.push(REFERENCE_MISMATCH_FLAG.to_owned());
    if call.str_zyg.is_some() {
        call.str_zyg = Some("inconclusive".to_owned());
    }
    let mutation = &mut call.repeat_mut;
    if mutation.status != RepeatMutStatus::NotEvaluated {
        mutation.status = RepeatMutStatus::Inconclusive;
        mutation.filters = vec![VntrMutFilter::ReferenceMismatch];
        mutation.calls.clear();
        call.frameshift = None;
    }
}
