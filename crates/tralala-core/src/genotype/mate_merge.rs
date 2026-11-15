//! Mate-overlap merging (`Opus C4`) and optical duplicate coordinates (`Opus M5`).

use crate::genotype::fragment_anchor::hamming_mismatches;
use crate::genotype::types::RawReadRecord;
use crate::seq::{normalize_base, revcomp_bytes};

const MIN_MATE_OVERLAP_BP: usize = 15;
const OPTICAL_DUP_MAX_DIST_SQ: i64 = 2_500 * 2_500;

fn find_unique_suffix_prefix_overlap(s1: &[u8], s2: &[u8]) -> Option<usize> {
    let max_ov = s1.len().min(s2.len());
    if max_ov < MIN_MATE_OVERLAP_BP {
        return None;
    }
    let mut candidates: Vec<(usize, usize)> = Vec::new();
    for ov in MIN_MATE_OVERLAP_BP..=max_ov {
        let mism = hamming_mismatches(&s1[s1.len() - ov..], &s2[..ov]);
        if mism * 16 <= ov {
            candidates.push((ov, mism));
        }
    }
    let &(best_ov, best_mism) = candidates.iter().min_by(|&&(ov_a, m_a), &&(ov_b, m_b)| {
        (m_a * ov_b)
            .cmp(&(m_b * ov_a))
            .then_with(|| ov_b.cmp(&ov_a))
    })?;

    // An overlap that is itself periodic aliases even when its shifts fall below the minimum.
    let o = &s2[..best_ov];
    let has_periodic_alias = candidates
        .iter()
        .any(|&(ov, mism)| ov.abs_diff(best_ov) >= 2 && mism <= best_mism + 2 && mism * 12 <= ov)
        || (1..=best_ov >> 1)
            .any(|p| hamming_mismatches(&o[p..], &o[..best_ov - p]) * 12 <= best_ov - p);

    // A purely periodic overlap is unidentifiable, and reference placement of mates inside an
    // expanded repeat is no tie-breaker: merging would fake an enclosing short allele (#18.1).
    (!has_periodic_alias).then_some(best_ov)
}

fn build_merged_read(s1: &[u8], q1: &[u8], s2: &[u8], q2: &[u8], ov: usize) -> MergedMateRead {
    let pref = s1.len() - ov;
    let total = pref + s2.len();
    let mut seq = Vec::with_capacity(total);
    let mut qual = Vec::with_capacity(total);
    seq.extend_from_slice(&s1[..pref]);
    qual.extend_from_slice(&q1[..pref.min(q1.len())]);
    qual.resize(seq.len(), 30);

    for i in 0..ov {
        let b1 = normalize_base(s1[pref + i]);
        let b2 = normalize_base(s2[i]);
        let qa = q1.get(pref + i).copied().unwrap_or(30);
        let qb = q2.get(i).copied().unwrap_or(30);
        // `Opus C4`: matching overlap bases take `max(q1, q2)` — NEVER `q1 + q2`!
        let (b, q) = if b1 == b2 {
            (b1, qa.max(qb))
        } else if qa >= qb {
            (b1, qa - qb)
        } else {
            (b2, qb - qa)
        };
        seq.push(b);
        qual.push(q);
    }

    seq.extend_from_slice(&s2[ov..]);
    if ov < q2.len() {
        qual.extend_from_slice(&q2[ov..]);
    }
    qual.resize(seq.len(), 30);
    MergedMateRead {
        seq,
        qual,
        overlap_bounds: (pref, pref + ov),
    }
}

/// Merged sequence, quality array, and overlap bounds `(ov_start, ov_end)` for an overlapping mate pair.
#[derive(Debug, Clone)]
pub(crate) struct MergedMateRead {
    pub(crate) seq: Vec<u8>,
    pub(crate) qual: Vec<u8>,
    pub(crate) overlap_bounds: (usize, usize),
}

/// Merges genuinely overlapping paired short reads (`Opus C4`), guarding against periodic repeat aliasing.
pub(crate) fn merge_overlapping_mates(
    r1: &RawReadRecord,
    r2: &RawReadRecord,
) -> Option<MergedMateRead> {
    if r1.seq.len() > 600 || r2.seq.len() > 600 {
        return None;
    }
    let both_mapped_same = !r1.is_unmapped()
        && !r2.is_unmapped()
        && r1.ref_id == r2.ref_id
        && r1.is_reverse() != r2.is_reverse();

    if both_mapped_same {
        let (fwd, rev) = if r1.is_reverse() { (r2, r1) } else { (r1, r2) };
        if rev.pos0 < fwd.pos0 {
            return None;
        }
        let ov = find_unique_suffix_prefix_overlap(&fwd.seq, &rev.seq)?;
        return Some(build_merged_read(
            &fwd.seq, &fwd.qual, &rev.seq, &rev.qual, ov,
        ));
    }

    let (fwd, mate) = if !r1.is_unmapped() && !r1.is_reverse() {
        (r1, r2)
    } else if !r2.is_unmapped() && !r2.is_reverse() {
        (r2, r1)
    } else {
        (r1, r2)
    };
    if let Some(ov) = find_unique_suffix_prefix_overlap(&fwd.seq, &mate.seq) {
        return Some(build_merged_read(
            &fwd.seq, &fwd.qual, &mate.seq, &mate.qual, ov,
        ));
    }
    let rev_seq = revcomp_bytes(&mate.seq);
    let mut rev_qual = mate.qual.clone();
    rev_qual.reverse();
    let ov = find_unique_suffix_prefix_overlap(&fwd.seq, &rev_seq)?;
    Some(build_merged_read(
        &fwd.seq, &fwd.qual, &rev_seq, &rev_qual, ov,
    ))
}

/// Returns `true` when two `Casava` coordinates lie on the same `(lane, tile)` within `< 2500 px` (`Opus M5`).
#[inline]
#[must_use]
pub(crate) const fn is_optical_duplicate_coord(
    a: (u32, u32, i64, i64),
    b: (u32, u32, i64, i64),
) -> bool {
    if a.0 != b.0 || a.1 != b.1 {
        return false;
    }
    let dx = a.2.saturating_sub(b.2);
    let dy = a.3.saturating_sub(b.3);
    let dist_sq = dx.saturating_mul(dx).saturating_add(dy.saturating_mul(dy));
    dist_sq < OPTICAL_DUP_MAX_DIST_SQ
}
