//! Long-read record reduction before calling: repeated alignment records and depth thinning.

use std::collections::BTreeSet;

use crate::genotype::types::RawReadRecord;
use crate::num::{stride_keep, usize_to_f64};

/// Keeps every record of an evenly strided `cap` subset of sorted distinct `qname`s.
/// Returns `None` when `cap == 0` or the locus is within the cap, else `(reads, kept / total)`.
pub(super) fn thin_long_reads(
    reads: &[RawReadRecord],
    cap: usize,
) -> Option<(Vec<RawReadRecord>, f64)> {
    let qnames: BTreeSet<&[u8]> = reads.iter().map(|r| r.qname.as_slice()).collect();
    let total = qnames.len();
    if cap == 0 || total <= cap {
        return None;
    }
    let kept: BTreeSet<&[u8]> = qnames
        .into_iter()
        .enumerate()
        .filter_map(|(idx, q)| stride_keep(idx, total, cap).then_some(q))
        .collect();
    let thinned = reads
        .iter()
        .filter(|r| kept.contains(r.qname.as_slice()))
        .cloned()
        .collect();
    Some((thinned, usize_to_f64(kept.len()) / usize_to_f64(total)))
}

/// Drops repeats of one alignment record (same `qname`, flag and start; e.g. a BAM cut with
/// overlapping regions writes a read once per region) so one molecule is one read. Returns
/// `None` when every record is distinct, else `(reads, kept / total)`.
pub(super) fn distinct_long_records(reads: &[RawReadRecord]) -> Option<(Vec<RawReadRecord>, f64)> {
    let mut seen = BTreeSet::new();
    let keep: Vec<bool> = reads
        .iter()
        .map(|r| seen.insert((r.qname.as_slice(), r.flag, r.pos0)))
        .collect();
    if seen.len() == reads.len() {
        return None;
    }
    let kept: Vec<RawReadRecord> = reads
        .iter()
        .zip(&keep)
        .filter(|&(_, &k)| k)
        .map(|(r, _)| r.clone())
        .collect();
    // Over on-target records: the ratio scales `flank_depth`, calibrated on those alone.
    let on_target = |rs: &[RawReadRecord]| rs.iter().filter(|r| !r.off_target).count();
    let (k_on, n_on) = (on_target(&kept), on_target(reads));
    let ratio = if n_on == 0 {
        1.0
    } else {
        usize_to_f64(k_on) / usize_to_f64(n_on)
    };
    Some((kept, ratio))
}
