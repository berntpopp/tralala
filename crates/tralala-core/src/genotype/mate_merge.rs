//! Mate-overlap merging (`Opus C4`).

use crate::genotype::fragment_anchor::hamming_within;
use crate::genotype::types::RawReadRecord;
use crate::seq::{normalize_base, revcomp_bytes};

const MIN_MATE_OVERLAP_BP: usize = 15;

fn find_unique_suffix_prefix_overlap(s1: &[u8], s2: &[u8]) -> Option<usize> {
    let max_ov = s1.len().min(s2.len());
    if max_ov < MIN_MATE_OVERLAP_BP {
        return None;
    }
    let mut candidates: Vec<(usize, usize)> = Vec::new();
    for ov in MIN_MATE_OVERLAP_BP..=max_ov {
        // `mism * 16 <= ov` is `mism <= ov / 16`.
        if let Some(mism) = hamming_within(&s1[s1.len() - ov..], &s2[..ov], ov >> 4) {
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
    // `mism * 12 <= len` is `mism <= len / 12`.
    #[expect(
        clippy::integer_division,
        reason = "floor of the 1-per-12 bp cap is exact"
    )]
    let alias_cap = |len: usize| len / 12;
    let has_periodic_alias = candidates
        .iter()
        .any(|&(ov, mism)| ov.abs_diff(best_ov) >= 2 && mism <= best_mism + 2 && mism * 12 <= ov)
        || (1..=best_ov >> 1).any(|p| {
            // The shifted-copy test tolerates the mismatches the overlap itself was allowed.
            let cap = alias_cap(best_ov - p).max(best_mism);
            hamming_within(&o[p..], &o[..best_ov - p], cap).is_some()
        });

    // A purely periodic overlap is unidentifiable, and reference placement of mates inside an
    // expanded repeat is no tie-breaker: merging would fake an enclosing short allele (#18.1).
    (!has_periodic_alias).then_some(best_ov)
}

fn build_merged_read(s1: &[u8], q1: &[u8], s2: &[u8], q2: &[u8], ov: usize) -> MergedMateRead {
    let pref = s1.len() - ov;
    let total = pref + s2.len();
    let mut seq = Vec::with_capacity(total);
    let mut qual = Vec::with_capacity(total);
    let mut mismatches = 0;
    seq.extend_from_slice(&s1[..pref]);
    qual.extend_from_slice(&q1[..pref.min(q1.len())]);
    qual.resize(seq.len(), 30);

    for i in 0..ov {
        let b1 = normalize_base(s1[pref + i]);
        let b2 = normalize_base(s2[i]);
        let qa = q1.get(pref + i).copied().unwrap_or(30);
        let qb = q2.get(i).copied().unwrap_or(30);
        mismatches += usize::from(b1 != b2);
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
        mismatches,
    }
}

/// Merged sequence, quality array, and overlap bounds `(ov_start, ov_end)` for an overlapping mate pair.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct MergedMateRead {
    pub(crate) seq: Vec<u8>,
    pub(crate) qual: Vec<u8>,
    pub(crate) overlap_bounds: (usize, usize),
    /// Bases of the overlap the mates disagree on.
    pub(crate) mismatches: usize,
}

/// Whether the mates' repeat ends only look alike: they disagree on a base (`mismatches`) of an
/// overlap `ov` under twice the shortest one, and fewer than `min_flank_bp` of it lie outside the
/// `tract` they would enclose (both `[start, end)` on the merged read). In a longer overlap one
/// wrong base is a sequencing error. In a fixed-end library every pair of the allele then
/// merges: `HFG_HOXA13-I` 25/95 enclosed 5 units through 17 bp, 1 of flank and 1 wrong.
pub(crate) fn chance_overlap(
    mismatches: usize,
    ov: (usize, usize),
    tract: (usize, usize),
    min_flank_bp: usize,
) -> bool {
    let bp = ov.1.saturating_sub(ov.0);
    let inside = ov.1.min(tract.1).saturating_sub(ov.0.max(tract.0));
    mismatches > 0 && bp < 2 * MIN_MATE_OVERLAP_BP && bp.saturating_sub(inside) < min_flank_bp
}

fn mate_order_key(r: &RawReadRecord) -> (bool, u16, i32, i64, &[u8], &[u8]) {
    (
        !r.is_first_in_pair(),
        r.flag,
        r.ref_id,
        r.pos0,
        &r.seq,
        &r.qual,
    )
}

/// Merges genuinely overlapping paired short reads (`Opus C4`), guarding against periodic repeat aliasing.
///
/// The result does not depend on argument (`BAM` record) order (#43).
pub(crate) fn merge_overlapping_mates(
    a: &RawReadRecord,
    b: &RawReadRecord,
) -> Option<MergedMateRead> {
    let (r1, r2) = if mate_order_key(b) < mate_order_key(a) {
        (b, a)
    } else {
        (a, b)
    };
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

    // Lay the pair out 5'->3' on `+`: a mapped forward mate leads, a lone mapped reverse mate trails.
    let lone_rev = |m: &RawReadRecord, u: &RawReadRecord| {
        !m.is_unmapped() && m.is_reverse() && u.is_unmapped()
    };
    let (anchor, mate, anchor_leads) = if !r1.is_unmapped() && !r1.is_reverse() {
        (r1, r2, true)
    } else if !r2.is_unmapped() && !r2.is_reverse() {
        (r2, r1, true)
    } else if lone_rev(r1, r2) {
        (r1, r2, false)
    } else if lone_rev(r2, r1) {
        (r2, r1, false)
    } else {
        (r1, r2, true)
    };
    let merge_with = |m_seq: &[u8], m_qual: &[u8]| {
        let ((s1, q1), (s2, q2)) = if anchor_leads {
            ((&anchor.seq[..], &anchor.qual[..]), (m_seq, m_qual))
        } else {
            ((m_seq, m_qual), (&anchor.seq[..], &anchor.qual[..]))
        };
        let ov = find_unique_suffix_prefix_overlap(s1, s2)?;
        Some(build_merged_read(s1, q1, s2, q2, ov))
    };
    merge_with(&mate.seq, &mate.qual).or_else(|| {
        let mut rev_qual = mate.qual.clone();
        rev_qual.reverse();
        merge_with(&revcomp_bytes(&mate.seq), &rev_qual)
    })
}

/// Order of a template's mates for pair classification: first mate, mapped, leftmost, then
/// [`mate_order_key`] so ties do not fall back on `BAM` record order (#43).
pub(crate) fn template_mate_order(a: &RawReadRecord, b: &RawReadRecord) -> std::cmp::Ordering {
    let primary = |r: &RawReadRecord| (r.is_second_in_pair(), r.is_unmapped(), r.pos0);
    primary(a)
        .cmp(&primary(b))
        .then_with(|| mate_order_key(a).cmp(&mate_order_key(b)))
}

#[cfg(test)]
mod tests {
    use super::{
        chance_overlap, find_unique_suffix_prefix_overlap, merge_overlapping_mates,
        template_mate_order,
    };
    use crate::genotype::types::RawReadRecord;
    use crate::rng::RngStream;

    fn fragment(len: usize) -> Vec<u8> {
        let mut rng = RngStream::new(43, "tralala-caller/1\0mate_merge");
        (0..len)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    }

    fn rec(seq: &[u8], pos0: i64, flag: u16) -> RawReadRecord {
        RawReadRecord {
            qname: b"frag".to_vec(),
            seq: seq.to_vec(),
            qual: vec![35; seq.len()],
            pos0,
            end0: pos0 + i64::try_from(seq.len()).unwrap_or(0),
            mapq: 60,
            flag,
            ..RawReadRecord::default()
        }
    }

    #[test]
    fn repeat_overlap_with_one_junction_mismatch_is_an_alias_not_a_merge() {
        // SCA10 seed5: R1 = flank + 57 bp ATTCT, R2 = 15 bp ATTCT + flank; the 16 bp "overlap" is
        // 15 repeat bases plus one mismatching flank base, so the mates need not overlap at all.
        let flank = fragment(200);
        let rep: Vec<u8> = b"ATTCT".iter().copied().cycle().take(57).collect();
        let s1 = [&flank[..94], &rep[..]].concat();
        let mut head = rep[rep.len() - 16..rep.len() - 1].to_vec();
        let junction = if rep[rep.len() - 1] == b'G' {
            b'C'
        } else {
            b'G'
        };
        head.push(junction);
        let s2 = [&head[..], &flank[100..180]].concat();
        assert_eq!(find_unique_suffix_prefix_overlap(&s1, &s2), None);
    }

    #[test]
    fn only_a_misread_overlap_with_little_flank_is_a_chance_one() {
        // 17 bp overlap, 1 of flank; without a wrong base; with 8 bp of flank; 72 bp of overlap.
        assert!(chance_overlap(1, (133, 150), (134, 150), 8));
        assert!(!chance_overlap(0, (133, 150), (134, 150), 8));
        assert!(!chance_overlap(1, (126, 150), (134, 150), 8));
        assert!(!chance_overlap(1, (78, 150), (79, 172), 8));
    }

    #[test]
    fn unmapped_5p_mate_and_reverse_mapped_3p_mate_merge_in_either_order() {
        // #43: the mapped mate is reverse, so the unmapped mate is the 5' (left) end of the fragment.
        let f = fragment(120);
        let unmapped = rec(&f[..80], 1_040, 0x1 | 0x4 | 0x20 | 0x40);
        let reverse = rec(&f[40..], 1_040, 0x1 | 0x8 | 0x10 | 0x80);
        let ab = merge_overlapping_mates(&unmapped, &reverse);
        assert_eq!(ab.as_ref().map(|m| m.seq.as_slice()), Some(f.as_slice()));
        assert_eq!(merge_overlapping_mates(&reverse, &unmapped), ab);
    }

    #[test]
    fn unmapped_pair_merge_ignores_record_order() {
        // R2 is sequenced from the opposite strand, so both overlap orientations are tried.
        let f = fragment(120);
        let r2 = crate::seq::revcomp_bytes(&f[40..]);
        let a = rec(&f[..80], -1, 0x1 | 0x4 | 0x8 | 0x40);
        let b = rec(&r2, -1, 0x1 | 0x4 | 0x8 | 0x80);
        let ab = merge_overlapping_mates(&a, &b);
        assert!(ab.is_some());
        assert_eq!(merge_overlapping_mates(&b, &a), ab);
    }

    #[test]
    fn template_mate_order_ignores_record_order_on_ties() {
        // Both flagged first-in-pair at one position: the (mate, unmapped, pos) key ties.
        let f = fragment(160);
        let a = rec(&f[..150], 200, 0x1 | 0x40);
        let b = rec(&f, 200, 0x1 | 0x10 | 0x40);
        let (mut ab, mut ba) = ([&a, &b], [&b, &a]);
        ab.sort_by(|x, y| template_mate_order(x, y));
        ba.sort_by(|x, y| template_mate_order(x, y));
        assert!(std::ptr::eq(ab[0], ba[0]) && std::ptr::eq(ab[1], ba[1]));
        // The primary key still leads: a second-in-pair mate sorts last whatever its flag.
        let c = rec(&f[..150], 100, 0x1 | 0x80);
        let mut cb = [&c, &b];
        cb.sort_by(|x, y| template_mate_order(x, y));
        assert!(std::ptr::eq(cb[0], std::ptr::from_ref(&b)));
    }
}
