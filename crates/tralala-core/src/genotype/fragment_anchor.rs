//! Flank re-anchoring, `IRR` motif purity, mate-overlap merging (`Opus C4`), and optical dedup (`Opus M5`).

use crate::catalog::LocusSpec;
use crate::genotype::types::{LocusRefContext, RawReadRecord};
pub(crate) use crate::genotype::unit_kmers::{
    best_irr_motif_purity, best_irr_motif_purity_with_kmers,
};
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

fn short_terminal_anchor(
    seq: &[u8],
    flank: &[u8],
    read: &RawReadRecord,
    locus: &LocusSpec,
    is_left: bool,
) -> Option<(usize, usize)> {
    let max_k = flank.len().min(FLANK_PROBE_BP - 1).min(seq.len());
    let mut best: Option<(usize, usize, usize)> = None;
    for k in (MIN_RESCUE_ANCHOR_BP..=max_k).rev() {
        let (q_slice, f_slice, pos) = if is_left {
            (&seq[..k], &flank[flank.len() - k..], k)
        } else {
            let rs = seq.len() - k;
            (&seq[rs..], &flank[..k], rs)
        };
        let mism = hamming_mismatches(q_slice, f_slice);
        #[expect(clippy::integer_division, reason = "1 mismatch per 12 bp tolerance")]
        if mism <= k / 12
            && best.is_none_or(|b| mism < b.0)
            && !is_locus_repeat_substring(f_slice, locus)
        {
            let k_i64 = i64::try_from(k).unwrap_or(0);
            let coord_ok = !read.is_unmapped()
                && if is_left {
                    read.pos0 >= 0
                        && (read.pos0 - (i64::try_from(locus.start0).unwrap_or(0) - k_i64)).abs()
                            <= 4
                } else {
                    read.end0 > 0
                        && (read.end0 - (i64::try_from(locus.end).unwrap_or(0) + k_i64)).abs() <= 4
                };
            if coord_ok || is_non_periodic_flank(f_slice) {
                best = Some((mism, pos, k));
            }
        }
    }
    // Fewest mismatches wins: a longer k with one mismatch swallows a unit into a poly-A flank.
    best.filter(|b| b.2 >= MIN_SHORT_ANCHOR_BP)
        .map(|b| (b.1, b.2))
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

const BOUNDARY_WINDOW_BP: usize = 40;
/// 20 bp probe span: a probe clipped at a window edge aligns with edge indels into the flank.
const BOUNDARY_SEARCH_BP: usize = BOUNDARY_WINDOW_BP + BOUNDARY_PROBE_BP;
const STRADDLE_REP_BP: usize = 18;
const STRADDLE_FLK_BP: usize = 6;

fn boundary_probe_max_err(read: &RawReadRecord) -> f64 {
    if read.mean_qual() >= 20.0 {
        BOUNDARY_PROBE_MAX_ERR
    } else {
        0.16
    }
}

fn rescue_both_unanchored_20bp(
    seq: &[u8],
    probes: (&[u8], &[u8]),
    read: &RawReadRecord,
    locus: &LocusSpec,
) -> AnchorState {
    let (lp20, rp20) = probes;
    let b_err = boundary_probe_max_err(read);
    let l_win = &seq[..seq.len().min(BOUNDARY_SEARCH_BP)];
    let r_off = seq.len().saturating_sub(BOUNDARY_SEARCH_BP);
    let r_win = &seq[r_off..];

    let l_hit = locate_flank_anchors(l_win, lp20, &[], b_err)
        .left
        .filter(|_| !is_locus_repeat_substring(lp20, locus));
    let r_hit = locate_flank_anchors(r_win, &[], rp20, b_err)
        .right
        .filter(|_| !is_locus_repeat_substring(rp20, locus));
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
    let b_err = boundary_probe_max_err(read);

    match (l_end, r_start) {
        (None, Some(rs_abs)) => {
            let lim = rs_abs.min(BOUNDARY_SEARCH_BP).min(seq.len());
            let hit = locate_flank_anchors(&seq[..lim], lp20, &[], b_err);
            if let (Some(le), Some(lh)) = (hit.left_end, hit.left)
                && !is_locus_repeat_substring(lp20, locus)
            {
                l_end = Some(le);
                l_bp = lh.end_exclusive() - lh.start_pos;
            }
        }
        (Some(le_abs), None) => {
            let r_off = seq.len().saturating_sub(BOUNDARY_SEARCH_BP).max(le_abs);
            let hit = locate_flank_anchors(&seq[r_off..], &[], rp20, b_err);
            if let (Some(rs_rel), Some(rh)) = (hit.right_start, hit.right)
                && !is_locus_repeat_substring(rp20, locus)
            {
                r_start = Some(r_off + rs_rel);
                r_bp = rh.end_exclusive() - rh.start_pos;
            }
        }
        (None, None) => return rescue_both_unanchored_20bp(seq, (lp20, rp20), read, locus),
        _ => {}
    }
    (l_end, r_start, l_bp, r_bp)
}

fn rescue_straddling_terminal(
    seq: &[u8],
    state: AnchorState,
    read: &RawReadRecord,
    locus: &LocusSpec,
    ref_ctx: &LocusRefContext,
) -> AnchorState {
    let (mut l_end, mut r_start, mut l_bp, mut r_bp) = state;
    let ref_rep = &ref_ctx.ref_bases[usize::from(ref_ctx.has_pad_base)..];
    if ref_rep.len() < STRADDLE_REP_BP * 2 {
        return state;
    }
    let (lf, rf) = ref_ctx.flanks(locus);
    let b_err = boundary_probe_max_err(read);

    if let (Some(le), None) = (l_end, r_start)
        && le <= BOUNDARY_WINDOW_BP
        && rf.len() >= STRADDLE_FLK_BP
    {
        let probe = [
            &ref_rep[ref_rep.len() - STRADDLE_REP_BP..],
            &rf[..STRADDLE_FLK_BP],
        ]
        .concat();
        let r_off = seq.len().saturating_sub(BOUNDARY_WINDOW_BP).max(le);
        if let Some(rh) = locate_flank_anchors(&seq[r_off..], &[], &probe, b_err).right
            && seq.len().saturating_sub(r_off + rh.end_exclusive()) <= 8
        {
            let interior = &ref_rep[..ref_rep.len() - STRADDLE_REP_BP];
            if !is_locus_repeat_substring(&probe, locus)
                && locate_flank_anchors(interior, &[], &probe, 0.25)
                    .right
                    .is_none()
            {
                r_start = Some((r_off + rh.end_exclusive()).saturating_sub(STRADDLE_FLK_BP));
                r_bp = STRADDLE_FLK_BP;
            }
        }
    } else if let (None, Some(rs)) = (l_end, r_start)
        && seq.len().saturating_sub(rs) <= BOUNDARY_WINDOW_BP
        && lf.len() >= STRADDLE_FLK_BP
    {
        let probe = [
            &lf[lf.len() - STRADDLE_FLK_BP..],
            &ref_rep[..STRADDLE_REP_BP],
        ]
        .concat();
        let lim = rs.min(BOUNDARY_WINDOW_BP);
        if let Some(lh) = locate_flank_anchors(&seq[..lim], &probe, &[], b_err).left
            && lh.start_pos <= 8
        {
            let interior = &ref_rep[STRADDLE_REP_BP..];
            if !is_locus_repeat_substring(&probe, locus)
                && locate_flank_anchors(interior, &probe, &[], 0.25)
                    .left
                    .is_none()
            {
                l_end = Some(lh.start_pos + STRADDLE_FLK_BP);
                l_bp = STRADDLE_FLK_BP;
            }
        }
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
        && hay.windows(needle.len()).any(|w| {
            // Stop counting once over budget; only `<= max_mism` matters.
            w.iter()
                .zip(needle)
                .filter(|&(&x, &y)| normalize_base(x) != normalize_base(y))
                .take(max_mism + 1)
                .count()
                <= max_mism
        })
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
            // Periodic hay: windows starting at >= `cm.len()` repeat earlier ones.
            let lim = cm.len() + norm.len() - 1;
            if has_window_within_mism(&cm.repeat(reps)[..lim], &norm, tol)
                || has_window_within_mism(&revcomp_bytes(cm).repeat(reps)[..lim], &norm, tol)
            {
                return true;
            }
        }
    }
    let units = &locus.motifs_ref_oriented;
    units.len() > 1 && units.len() <= 16 && unit_triples_contain(units, &norm, tol)
}

/// Whether `norm` lies within `tol` mismatches of a window of any 3-unit concatenation (either
/// strand). Only windows starting in the first unit are scanned: a later start lies in the
/// prefix of a rotated triple, which the loop also visits.
fn unit_triples_contain(units: &[Vec<u8>], norm: &[u8], tol: usize) -> bool {
    let rcs: Vec<Vec<u8>> = units.iter().map(|u| revcomp_bytes(u)).collect();
    let (mut cat, mut rcat) = (Vec::new(), Vec::new());
    for (i1, u1) in units.iter().enumerate() {
        for (i2, u2) in units.iter().enumerate() {
            for (i3, u3) in units.iter().enumerate() {
                cat.clear();
                cat.extend_from_slice(u1);
                cat.extend_from_slice(u2);
                cat.extend_from_slice(u3);
                rcat.clear();
                rcat.extend_from_slice(&rcs[i3]);
                rcat.extend_from_slice(&rcs[i2]);
                rcat.extend_from_slice(&rcs[i1]);
                let lf = (u1.len() + norm.len()).saturating_sub(1).min(cat.len());
                let lr = (u3.len() + norm.len()).saturating_sub(1).min(rcat.len());
                if has_window_within_mism(&cat[..lf], norm, tol)
                    || has_window_within_mism(&rcat[..lr], norm, tol)
                {
                    return true;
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
            if hamming_mismatches(&seq[rs..], f_pre) == 0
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
            if hamming_mismatches(&seq[..k], f_suf) == 0 && !is_locus_repeat_substring(f_suf, locus)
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

/// An overflow flank sits past the projected window only if the repeat runs on to it, so the gap
/// between window edge and hit must be repeat (else a paralogous flank copy, issue #17).
fn rescue_overflow_flank(
    seq: &[u8],
    mut st: AnchorState,
    win: (usize, usize),
    probes: (&[u8], &[u8]),
    (max_err, locus): (f64, &LocusSpec),
) -> AnchorState {
    let gap_is_repeat = |gap: &[u8]| {
        gap.len() < FLANK_PROBE_BP
            || best_irr_motif_purity(gap, locus).is_some_and(|(_, p)| p >= 0.78)
    };
    let we = win.0 + win.1;
    if let (Some(le), None) = (st.0, st.1)
        && we < seq.len()
    {
        let off = we.saturating_sub(FLANK_PROBE_BP).max(le);
        let hit = locate_flank_anchors(&seq[off..], &[], probes.1, max_err);
        if let (Some(rs), Some(rh)) = (hit.right_start, hit.right)
            && gap_is_repeat(&seq[we.min(off + rs)..off + rs])
        {
            (st.1, st.3) = (Some(off + rs), rh.end_exclusive() - rh.start_pos);
        }
    } else if let (None, Some(rs)) = (st.0, st.1)
        && win.0 > 0
    {
        let lim = (win.0 + FLANK_PROBE_BP).min(rs);
        let hit = locate_flank_anchors(&seq[..lim], probes.0, &[], max_err);
        if let (Some(le), Some(lh)) = (hit.left_end, hit.left)
            && gap_is_repeat(&seq[le.min(win.0)..win.0])
        {
            (st.0, st.2) = (Some(le), lh.end_exclusive() - lh.start_pos);
        }
    }
    st
}

fn anchor_single_orientation(
    seq: &[u8],
    read: &RawReadRecord,
    locus: &LocusSpec,
    ref_ctx: &LocusRefContext,
) -> AnchorState {
    let (left_flank, right_flank) = ref_ctx.flanks(locus);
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
    if !search_slice.is_empty() {
        state = rescue_overflow_flank(
            seq,
            state,
            (sub_off, search_slice.len()),
            (lp, rp),
            (max_err, locus),
        );
    }

    if (state.0.is_none() || state.1.is_none()) && !search_slice.is_empty() {
        state = rescue_boundary_20bp(seq, state, (left_flank, right_flank), read, locus);
        state = rescue_straddling_terminal(seq, state, read, locus, ref_ctx);
    }

    if seq.len() <= 600 {
        if state.0.is_none()
            && let Some((le, l_len)) = short_terminal_anchor(seq, left_flank, read, locus, true)
        {
            state.0 = Some(le);
            state.2 = l_len;
        }
        if state.1.is_none()
            && let Some((rs, r_len)) = short_terminal_anchor(seq, right_flank, read, locus, false)
        {
            state.1 = Some(rs);
            state.3 = r_len;
        }
        state = rescue_short_opposite_flank(seq, state, left_flank, right_flank, locus);
        if let (Some(le), Some(rs)) = (state.0, state.1)
            && le > rs
        {
            if state.2 >= state.3 {
                (state.1, state.3) = (None, 0);
            } else {
                (state.0, state.2) = (None, 0);
            }
        }
    }
    state
}

fn anchor_hit_from_state(seq_plus: Vec<u8>, qual_plus: Vec<u8>, s: AnchorState) -> ReadAnchorHit {
    ReadAnchorHit {
        seq_plus,
        qual_plus,
        left_end: s.0,
        right_start: s.1,
        left_anchor_bp: s.2,
        right_anchor_bp: s.3,
    }
}

/// Re-anchors `read` against `[locus.start0, locus.end)` flanks (`10..64 bp` short-read boundary safe,
/// `±1500 bp` long-read projected window).
pub(crate) fn locate_read_anchors(
    read: &RawReadRecord,
    locus: &LocusSpec,
    ref_ctx: &LocusRefContext,
) -> ReadAnchorHit {
    let fwd = anchor_single_orientation(&read.seq, read, locus, ref_ctx);
    // A rescued mate placed off the window may sit on the opposite strand (FXN GAA on a TTC tract).
    // ponytail: coordinates only; a mate on another contig inside these coordinates skips the rc try.
    let in_window = read.pos0 < i64::try_from(ref_ctx.win_end0).unwrap_or(i64::MAX)
        && read.end0 > i64::try_from(ref_ctx.win_start0).unwrap_or(0);
    if fwd.0.is_some() || fwd.1.is_some() || (!read.is_unmapped() && in_window) {
        return anchor_hit_from_state(read.seq.clone(), read.qual.clone(), fwd);
    }
    let rc_seq = revcomp_bytes(&read.seq);
    let rc = anchor_single_orientation(&rc_seq, read, locus, ref_ctx);
    if rc.0.is_some() || rc.1.is_some() {
        let mut rc_qual = read.qual.clone();
        rc_qual.reverse();
        return anchor_hit_from_state(rc_seq, rc_qual, rc);
    }
    anchor_hit_from_state(read.seq.clone(), read.qual.clone(), (None, None, 0, 0))
}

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

#[cfg(test)]
#[path = "fragment_anchor_tests.rs"]
mod tests;
