//! Where the bases a read holds of its own template end.

use super::fragment_anchor::ReadAnchorHit;
use super::types::RawReadRecord;
use crate::catalog::LocusSpec;

/// `seq_plus` bounds of the tail of a read anchored in one flank: up to the read end, less the
/// bases its alignment places past the tract (under `trim_max`).
pub(super) fn partial_repeat_bounds(
    read: &RawReadRecord,
    hit: &ReadAnchorHit,
    (locus, trim_max): (&LocusSpec, i64),
) -> Option<(usize, usize)> {
    let start_i = i64::try_from(locus.start0).unwrap_or(0);
    let end_i = i64::try_from(locus.end).unwrap_or(i64::MAX);
    match (hit.left_end, hit.right_start) {
        (Some(le), None) => {
            let end_idx = if !read.is_unmapped()
                && read.trail_soft_clip == 0
                && read.end0 > end_i
                && (read.end0 - end_i) < trim_max
            {
                let over = usize::try_from(read.end0 - end_i).unwrap_or(0);
                hit.seq_plus.len().saturating_sub(over).max(le)
            } else {
                hit.seq_plus.len()
            };
            Some((le, end_idx))
        }
        (None, Some(rs)) => {
            let lead_trim = if !read.is_unmapped()
                && read.lead_soft_clip == 0
                && read.pos0 >= 0
                && read.pos0 < start_i
                && (start_i - read.pos0) < trim_max
            {
                usize::try_from(start_i - read.pos0).unwrap_or(0).min(rs)
            } else {
                0
            };
            Some((lead_trim, rs))
        }
        _ => None,
    }
}
