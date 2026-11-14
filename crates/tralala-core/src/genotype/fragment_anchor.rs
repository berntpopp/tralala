//! Flank re-anchoring, `IRR` motif purity, mate-overlap merging (`Opus C4`), and optical dedup (`Opus M5`).

use crate::catalog::LocusSpec;
use crate::genotype::types::{LocusRefContext, RawReadRecord};
use crate::genotype::unit_kmers::{UnitKmers, locus_has_multi_or_long_units};
use crate::num::u32_to_f64;
use crate::seq::{PackedRead256, canonical_motif, normalize_base, revcomp_bytes};
use crate::simd::{FlankAnchors, locate_flank_anchors};

const FLANK_PROBE_BP: usize = 64;
const BOUNDARY_PROBE_BP: usize = 20;
const BOUNDARY_PROBE_MAX_ERR: f64 = 0.10;
const MIN_SHORT_ANCHOR_BP: usize = 10;
const MIN_RESCUE_ANCHOR_BP: usize = 5;
const MIN_MATE_OVERLAP_BP: usize = 15;
const LONG_READ_PROJ_MARGIN_BP: usize = 1_500;
const OPTICAL_DUP_MAX_DIST_SQ: i64 = 2_500 * 2_500;

const NOVEL_SWITCH_CANDIDATES: &[&[u8]] =
    &[b"AAGGG", b"ACAGG", b"AAAGG", b"AAAAG", b"TTTCA", b"CCCTCT"];

/// Re-anchored `+`-strand read view and localized left/right flank boundaries.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct ReadAnchorHit {
    pub(crate) seq_plus: Vec<u8>,
    pub(crate) qual_plus: Vec<u8>,
    pub(crate) left_end: Option<usize>,
    pub(crate) right_start: Option<usize>,
    pub(crate) left_anchor_bp: usize,
    pub(crate) right_anchor_bp: usize,
}

fn is_non_periodic_flank(slice: &[u8]) -> bool {
    let Ok(packed) = PackedRead256::from_bases(slice) else {
        return true;
    };
    !(1..=6).any(|p| p * 2 <= slice.len() && packed.period_purity(p) >= 0.82)
}

fn hamming_mismatches(a: &[u8], b: &[u8]) -> usize {
    a.iter()
        .zip(b)
        .filter(|&(&x, &y)| normalize_base(x) != normalize_base(y))
        .count()
}

fn short_prefix_left_anchor(
    seq: &[u8],
    left_flank: &[u8],
    read: &RawReadRecord,
    locus_start0: u64,
) -> Option<(usize, usize)> {
    let max_k = left_flank.len().min(FLANK_PROBE_BP - 1).min(seq.len());
    if max_k < MIN_SHORT_ANCHOR_BP {
        return None;
    }
    for k in (MIN_SHORT_ANCHOR_BP..=max_k).rev() {
        let f_suf = &left_flank[left_flank.len() - k..];
        let mism = hamming_mismatches(&seq[..k], f_suf);
        #[expect(clippy::integer_division, reason = "1 mismatch per 12 bp tolerance")]
        let max_mism = k / 12;
        if mism <= max_mism {
            let k_i64 = i64::try_from(k).unwrap_or(0);
            let coord_ok = !read.is_unmapped()
                && read.pos0 >= 0
                && (read.pos0 - (i64::try_from(locus_start0).unwrap_or(0) - k_i64)).abs() <= 4;
            if coord_ok || is_non_periodic_flank(f_suf) {
                return Some((k, k));
            }
        }
    }
    None
}

fn short_suffix_right_anchor(
    seq: &[u8],
    right_flank: &[u8],
    read: &RawReadRecord,
    locus_end0: u64,
) -> Option<(usize, usize)> {
    let max_k = right_flank.len().min(FLANK_PROBE_BP - 1).min(seq.len());
    if max_k < MIN_SHORT_ANCHOR_BP {
        return None;
    }
    for k in (MIN_SHORT_ANCHOR_BP..=max_k).rev() {
        let f_pre = &right_flank[..k];
        let r_start = seq.len() - k;
        let mism = hamming_mismatches(&seq[r_start..], f_pre);
        #[expect(clippy::integer_division, reason = "1 mismatch per 12 bp tolerance")]
        let max_mism = k / 12;
        if mism <= max_mism {
            let k_i64 = i64::try_from(k).unwrap_or(0);
            let coord_ok = !read.is_unmapped()
                && read.end0 > 0
                && (read.end0 - (i64::try_from(locus_end0).unwrap_or(0) + k_i64)).abs() <= 4;
            if coord_ok || is_non_periodic_flank(f_pre) {
                return Some((r_start, k));
            }
        }
    }
    None
}

type AnchorState = (Option<usize>, Option<usize>, usize, usize);

fn left_coord_agrees_30bp(le: usize, read: &RawReadRecord, locus_start0: u64) -> bool {
    if read.is_unmapped() || read.pos0 < 0 {
        return false;
    }
    let exp_pos0 = i64::try_from(locus_start0).unwrap_or(0) - i64::try_from(le).unwrap_or(0);
    (read.pos0 - exp_pos0).abs() <= 30
}

fn right_coord_agrees_30bp(
    seq_len: usize,
    rs: usize,
    read: &RawReadRecord,
    locus_end0: u64,
) -> bool {
    if read.is_unmapped() || read.end0 <= 0 {
        return false;
    }
    let r_tail = i64::try_from(seq_len.saturating_sub(rs)).unwrap_or(0);
    let exp_end0 = i64::try_from(locus_end0).unwrap_or(0) + r_tail;
    (read.end0 - exp_end0).abs() <= 30
}

const BOUNDARY_WINDOW_BP: usize = 36;

fn rescue_both_unanchored_20bp(
    seq: &[u8],
    probes: (&[u8], &[u8]),
    read: &RawReadRecord,
    locus: &LocusSpec,
) -> AnchorState {
    let (lp20, rp20) = probes;
    let l_win = &seq[..seq.len().min(BOUNDARY_WINDOW_BP)];
    let r_off = seq.len().saturating_sub(BOUNDARY_WINDOW_BP);
    let r_win = &seq[r_off..];

    let l_hit = locate_flank_anchors(l_win, lp20, &[], BOUNDARY_PROBE_MAX_ERR).left;
    let r_hit = locate_flank_anchors(r_win, &[], rp20, BOUNDARY_PROBE_MAX_ERR).right;
    if let (Some(lh), Some(rh)) = (l_hit, r_hit) {
        let le = lh.end_exclusive();
        let rs = r_off + rh.start_pos;
        if le <= rs {
            return (
                Some(le),
                Some(rs),
                lh.end_exclusive() - lh.start_pos,
                rh.end_exclusive() - rh.start_pos,
            );
        }
    }

    let mut state: AnchorState = (None, None, 0, 0);
    if let Some(lh) = l_hit {
        let le = lh.end_exclusive();
        if left_coord_agrees_30bp(le, read, locus.start0) || is_non_periodic_flank(lp20) {
            state.0 = Some(le);
            state.2 = lh.end_exclusive() - lh.start_pos;
        }
    }
    if let Some(rh) = r_hit {
        let rs = r_off + rh.start_pos;
        let ok_pair = state.0.is_some_and(|le| le <= rs);
        if ok_pair
            || right_coord_agrees_30bp(seq.len(), rs, read, locus.end)
            || is_non_periodic_flank(rp20)
        {
            state.1 = Some(rs);
            state.3 = rh.end_exclusive() - rh.start_pos;
        }
    }
    state
}

fn rescue_boundary_20bp(
    seq: &[u8],
    state: AnchorState,
    flanks: (&[u8], &[u8]),
    read: &RawReadRecord,
    locus: &LocusSpec,
) -> AnchorState {
    let (mut l_end, mut r_start, mut l_bp, mut r_bp) = state;
    let (left_flank, right_flank) = flanks;
    let lp20 = &left_flank[left_flank.len().saturating_sub(BOUNDARY_PROBE_BP)..];
    let rp20 = &right_flank[..right_flank.len().min(BOUNDARY_PROBE_BP)];

    match (l_end, r_start) {
        (None, Some(rs_abs)) => {
            let lim = rs_abs.min(BOUNDARY_WINDOW_BP).min(seq.len());
            let hit = locate_flank_anchors(&seq[..lim], lp20, &[], BOUNDARY_PROBE_MAX_ERR);
            if let (Some(le), Some(lh)) = (hit.left_end, hit.left) {
                l_end = Some(le);
                l_bp = lh.end_exclusive() - lh.start_pos;
            }
        }
        (Some(le_abs), None) => {
            let r_off = seq.len().saturating_sub(BOUNDARY_WINDOW_BP).max(le_abs);
            let hit = locate_flank_anchors(&seq[r_off..], &[], rp20, BOUNDARY_PROBE_MAX_ERR);
            if let (Some(rs_rel), Some(rh)) = (hit.right_start, hit.right) {
                r_start = Some(r_off + rs_rel);
                r_bp = rh.end_exclusive() - rh.start_pos;
            }
        }
        (None, None) => return rescue_both_unanchored_20bp(seq, (lp20, rp20), read, locus),
        (Some(_), Some(_)) => {}
    }
    (l_end, r_start, l_bp, r_bp)
}

#[expect(clippy::integer_division, reason = "1 mismatch per 12 bp tolerance")]
fn rescue_max_mism(k: usize) -> usize {
    if k >= MIN_SHORT_ANCHOR_BP {
        k / 12
    } else {
        usize::from(k == 9)
    }
}

fn has_window_within_mism(hay: &[u8], needle: &[u8], max_mism: usize) -> bool {
    hay.len() >= needle.len()
        && hay
            .windows(needle.len())
            .any(|w| hamming_mismatches(w, needle) <= max_mism)
}

#[expect(
    clippy::integer_division,
    reason = "integer repeat tiling factor for cyclic motif substring check"
)]
fn is_locus_repeat_substring(slice: &[u8], locus: &LocusSpec) -> bool {
    if locus.canonical_motifs.contains(&canonical_motif(slice)) {
        return true;
    }
    let norm: Vec<u8> = slice.iter().copied().map(normalize_base).collect();
    let tol = rescue_max_mism(norm.len());
    for cm in &locus.canonical_motifs {
        if !cm.is_empty() {
            let reps = norm.len() / cm.len() + 3;
            if has_window_within_mism(&cm.repeat(reps), &norm, tol)
                || has_window_within_mism(&revcomp_bytes(cm).repeat(reps), &norm, tol)
            {
                return true;
            }
        }
    }
    let units = &locus.motifs_ref_oriented;
    if units.len() > 1 && units.len() <= 16 {
        for u1 in units {
            for u2 in units {
                for u3 in units {
                    let cat = [u1.as_slice(), u2.as_slice(), u3.as_slice()].concat();
                    if has_window_within_mism(&cat, &norm, tol)
                        || has_window_within_mism(&revcomp_bytes(&cat), &norm, tol)
                    {
                        return true;
                    }
                }
            }
        }
    }
    false
}

fn rescue_short_opposite_flank(
    seq: &[u8],
    state: AnchorState,
    left_flank: &[u8],
    right_flank: &[u8],
    locus: &LocusSpec,
) -> AnchorState {
    let (mut l_end, mut r_start, mut l_bp, mut r_bp) = state;
    if let (Some(le), None) = (l_end, r_start)
        && l_bp >= MIN_SHORT_ANCHOR_BP
    {
        let max_k = right_flank
            .len()
            .min(MIN_SHORT_ANCHOR_BP - 1)
            .min(seq.len().saturating_sub(le));
        for k in (MIN_RESCUE_ANCHOR_BP..=max_k).rev() {
            let f_pre = &right_flank[..k];
            let rs = seq.len() - k;
            if hamming_mismatches(&seq[rs..], f_pre) <= rescue_max_mism(k)
                && !is_locus_repeat_substring(f_pre, locus)
            {
                r_start = Some(rs);
                r_bp = k;
                break;
            }
        }
    } else if let (None, Some(rs)) = (l_end, r_start)
        && r_bp >= MIN_SHORT_ANCHOR_BP
    {
        let max_k = left_flank.len().min(MIN_SHORT_ANCHOR_BP - 1).min(rs);
        for k in (MIN_RESCUE_ANCHOR_BP..=max_k).rev() {
            let f_suf = &left_flank[left_flank.len() - k..];
            if hamming_mismatches(&seq[..k], f_suf) <= rescue_max_mism(k)
                && !is_locus_repeat_substring(f_suf, locus)
            {
                l_end = Some(k);
                l_bp = k;
                break;
            }
        }
    }
    (l_end, r_start, l_bp, r_bp)
}

fn select_anchor_search_slice<'a>(
    seq: &'a [u8],
    read: &RawReadRecord,
    locus: &LocusSpec,
) -> (usize, &'a [u8]) {
    if seq.len() <= 1_000 {
        return (0, seq);
    }
    if let Some((qb, qe)) = read.project_ref_span_to_query(locus.start0, locus.end) {
        let ws = qb.saturating_sub(LONG_READ_PROJ_MARGIN_BP);
        let we = (qe + LONG_READ_PROJ_MARGIN_BP).min(seq.len());
        return (ws, &seq[ws..we]);
    }
    if read.is_unmapped() || (read.cigar_ops.is_empty() && seq.len() <= 25_000) {
        (0, seq)
    } else {
        (0, &[])
    }
}

fn anchor_single_orientation(
    seq: &[u8],
    read: &RawReadRecord,
    locus: &LocusSpec,
    left_flank: &[u8],
    right_flank: &[u8],
) -> AnchorState {
    let lp = &left_flank[left_flank.len().saturating_sub(FLANK_PROBE_BP)..];
    let rp = &right_flank[..right_flank.len().min(FLANK_PROBE_BP)];
    let max_err = if read.mean_qual() >= 20.0 { 0.11 } else { 0.18 };

    let (sub_off, search_slice) = select_anchor_search_slice(seq, read, locus);
    let anchors: FlankAnchors = locate_flank_anchors(search_slice, lp, rp, max_err);
    let mut state: AnchorState = (
        anchors.left_end.map(|x| x + sub_off),
        anchors.right_start.map(|x| x + sub_off),
        anchors.left.map_or(0, |h| h.end_exclusive() - h.start_pos),
        anchors.right.map_or(0, |h| h.end_exclusive() - h.start_pos),
    );

    if (state.0.is_none() || state.1.is_none()) && !search_slice.is_empty() {
        state = rescue_boundary_20bp(seq, state, (left_flank, right_flank), read, locus);
    }

    if seq.len() <= 600 {
        if state.0.is_none()
            && let Some((le, l_len)) = short_prefix_left_anchor(seq, left_flank, read, locus.start0)
        {
            state.0 = Some(le);
            state.2 = l_len;
        }
        if state.1.is_none()
            && let Some((rs, r_len)) = short_suffix_right_anchor(seq, right_flank, read, locus.end)
        {
            state.1 = Some(rs);
            state.3 = r_len;
        }
        state = rescue_short_opposite_flank(seq, state, left_flank, right_flank, locus);
        if let (Some(le), Some(rs)) = (state.0, state.1)
            && le > rs
        {
            if state.2 >= state.3 {
                state.1 = None;
                state.3 = 0;
            } else {
                state.0 = None;
                state.2 = 0;
            }
        }
    }
    state
}

/// Re-anchors `read` against `[locus.start0, locus.end)` flanks (`10..64 bp` short-read boundary safe,
/// `±1500 bp` long-read projected window).
pub(crate) fn locate_read_anchors(
    read: &RawReadRecord,
    locus: &LocusSpec,
    ref_ctx: &LocusRefContext,
) -> ReadAnchorHit {
    let (left_flank, right_flank) = ref_ctx.flanks(locus);
    let fwd = anchor_single_orientation(&read.seq, read, locus, left_flank, right_flank);
    if fwd.0.is_some() || fwd.1.is_some() || !read.is_unmapped() {
        return ReadAnchorHit {
            seq_plus: read.seq.clone(),
            qual_plus: read.qual.clone(),
            left_end: fwd.0,
            right_start: fwd.1,
            left_anchor_bp: fwd.2,
            right_anchor_bp: fwd.3,
        };
    }
    let rc_seq = revcomp_bytes(&read.seq);
    let rc = anchor_single_orientation(&rc_seq, read, locus, left_flank, right_flank);
    if rc.0.is_some() || rc.1.is_some() {
        let mut rc_qual = read.qual.clone();
        rc_qual.reverse();
        return ReadAnchorHit {
            seq_plus: rc_seq,
            qual_plus: rc_qual,
            left_end: rc.0,
            right_start: rc.1,
            left_anchor_bp: rc.2,
            right_anchor_bp: rc.3,
        };
    }
    ReadAnchorHit {
        seq_plus: read.seq.clone(),
        qual_plus: read.qual.clone(),
        left_end: None,
        right_start: None,
        left_anchor_bp: 0,
        right_anchor_bp: 0,
    }
}

fn single_motif_purity(seq: &[u8], motif: &[u8]) -> f64 {
    let p = motif.len();
    if p == 0 || seq.len() < p * 2 {
        return 0.0;
    }
    let valid_cnt = seq
        .iter()
        .filter(|&&b| matches!(normalize_base(b), b'A' | b'C' | b'G' | b'T'))
        .count();
    if valid_cnt < 24 {
        return 0.0;
    }
    let rc = revcomp_bytes(motif);
    let mut best_matches = 0_u32;
    for cand in [motif, rc.as_slice()] {
        for phase in 0..p {
            let mut m = 0_u32;
            for (i, &b) in seq.iter().enumerate() {
                if normalize_base(b) == cand[(i + phase) % p] {
                    m += 1;
                }
            }
            best_matches = best_matches.max(m);
        }
    }
    #[expect(clippy::cast_possible_truncation, reason = "valid_cnt <= seq.len()")]
    let denom = u32_to_f64(valid_cnt as u32);
    u32_to_f64(best_matches) / denom
}

/// Evaluates `IRR` purity using an optional precomputed `UnitKmers` table for multi/degenerate VNTRs.
pub(crate) fn best_irr_motif_purity_with_kmers(
    seq: &[u8],
    locus: &LocusSpec,
    unit_kmers: Option<&UnitKmers>,
) -> Option<(Vec<u8>, f64)> {
    if seq.len() < 30 {
        return None;
    }
    let mut best: Option<(Vec<u8>, f64)> = None;
    for cm in &locus.canonical_motifs {
        let pur = single_motif_purity(seq, cm);
        if pur >= 0.75 && best.as_ref().is_none_or(|(_, bp)| pur > *bp) {
            best = Some((cm.clone(), pur));
        }
    }
    for &sw in NOVEL_SWITCH_CANDIDATES {
        let pur = single_motif_purity(seq, sw);
        if pur >= 0.85 && best.as_ref().is_none_or(|(_, bp)| pur > *bp + 0.05) {
            best = Some((canonical_motif(sw), pur));
        }
    }
    if best.as_ref().is_none_or(|(_, bp)| *bp < 0.88)
        && let Some(cm0) = locus.canonical_motifs.first()
        && let Some(uk) = unit_kmers
        && !uk.is_empty()
    {
        let cov = uk.base_coverage(seq);
        if cov >= 0.78 && best.as_ref().is_none_or(|(_, bp)| cov > *bp) {
            best = Some((cm0.clone(), cov));
        }
    }
    best
}

/// Evaluates whether `seq` is a pure tandem repeat of a locus canonical motif, switch motif, or multi-unit VNTR,
/// returning `(canonical_motif, purity)`.
pub(crate) fn best_irr_motif_purity(seq: &[u8], locus: &LocusSpec) -> Option<(Vec<u8>, f64)> {
    if locus_has_multi_or_long_units(locus) {
        let uk = UnitKmers::from_locus(locus);
        best_irr_motif_purity_with_kmers(seq, locus, Some(&uk))
    } else {
        best_irr_motif_purity_with_kmers(seq, locus, None)
    }
}

fn find_unique_suffix_prefix_overlap(
    s1: &[u8],
    s2: &[u8],
    expected_ov: Option<usize>,
) -> Option<usize> {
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

    let has_periodic_alias = candidates
        .iter()
        .any(|&(ov, mism)| ov.abs_diff(best_ov) >= 2 && mism <= best_mism + 2 && mism * 12 <= ov);

    if has_periodic_alias {
        expected_ov.filter(|&exp| exp.abs_diff(best_ov) <= 2)
    } else {
        Some(best_ov)
    }
}

fn build_merged_sequence(
    s1: &[u8],
    q1: &[u8],
    s2: &[u8],
    q2: &[u8],
    ov: usize,
) -> (Vec<u8>, Vec<u8>) {
    let pref = s1.len() - ov;
    let total = pref + s2.len();
    let mut seq = Vec::with_capacity(total);
    let mut qual = Vec::with_capacity(total);
    seq.extend_from_slice(&s1[..pref]);
    qual.extend_from_slice(&q1[..pref.min(q1.len())]);
    if qual.len() < seq.len() {
        qual.resize(seq.len(), 30);
    }

    for i in 0..ov {
        let b1 = normalize_base(s1[pref + i]);
        let b2 = normalize_base(s2[i]);
        let qa = q1.get(pref + i).copied().unwrap_or(30);
        let qb = q2.get(i).copied().unwrap_or(30);
        // `Opus C4`: matching overlap bases take `max(q1, q2)` — NEVER `q1 + q2`!
        if b1 == b2 {
            seq.push(b1);
            qual.push(qa.max(qb));
        } else if qa >= qb {
            seq.push(b1);
            qual.push(qa - qb);
        } else {
            seq.push(b2);
            qual.push(qb - qa);
        }
    }

    seq.extend_from_slice(&s2[ov..]);
    if ov < q2.len() {
        qual.extend_from_slice(&q2[ov..]);
    }
    if qual.len() < seq.len() {
        qual.resize(seq.len(), 30);
    }
    (seq, qual)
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
        let delta = usize::try_from(rev.pos0 - fwd.pos0).ok()?;
        let exp_ov = (fwd.lead_soft_clip == 0
            && fwd.trail_soft_clip == 0
            && rev.lead_soft_clip == 0
            && rev.trail_soft_clip == 0
            && delta < fwd.seq.len())
        .then(|| fwd.seq.len() - delta);
        let ov = find_unique_suffix_prefix_overlap(&fwd.seq, &rev.seq, exp_ov)?;
        let pref = fwd.seq.len() - ov;
        let (seq, qual) = build_merged_sequence(&fwd.seq, &fwd.qual, &rev.seq, &rev.qual, ov);
        return Some(MergedMateRead {
            seq,
            qual,
            overlap_bounds: (pref, pref + ov),
        });
    }

    let (fwd, mate) = if !r1.is_unmapped() && !r1.is_reverse() {
        (r1, r2)
    } else if !r2.is_unmapped() && !r2.is_reverse() {
        (r2, r1)
    } else {
        (r1, r2)
    };
    if let Some(ov) = find_unique_suffix_prefix_overlap(&fwd.seq, &mate.seq, None) {
        let pref = fwd.seq.len() - ov;
        let (seq, qual) = build_merged_sequence(&fwd.seq, &fwd.qual, &mate.seq, &mate.qual, ov);
        return Some(MergedMateRead {
            seq,
            qual,
            overlap_bounds: (pref, pref + ov),
        });
    }
    let rev_seq = revcomp_bytes(&mate.seq);
    let mut rev_qual = mate.qual.clone();
    rev_qual.reverse();
    let ov = find_unique_suffix_prefix_overlap(&fwd.seq, &rev_seq, None)?;
    let pref = fwd.seq.len() - ov;
    let (seq, qual) = build_merged_sequence(&fwd.seq, &fwd.qual, &rev_seq, &rev_qual, ov);
    Some(MergedMateRead {
        seq,
        qual,
        overlap_bounds: (pref, pref + ov),
    })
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
