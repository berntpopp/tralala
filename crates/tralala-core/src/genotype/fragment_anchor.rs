//! Flank re-anchoring and `IRR` motif purity.

use std::cell::OnceCell;

use crate::catalog::LocusSpec;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{LocusRefContext, RawReadRecord};
pub(crate) use crate::genotype::unit_kmers::{
    best_irr_motif_purity, best_irr_motif_purity_with_kmers,
};
use crate::seq::{PackedRead256, canonical_motif, normalize_base, revcomp_bytes};
use crate::simd::{FlankAnchors, locate_flank_anchors};

const FLANK_PROBE_BP: usize = 64;
const BOUNDARY_PROBE_BP: usize = 20;
const LONG_READ_PROJ_MARGIN_BP: usize = 1_500;

/// Locus, short-read model parameters and the locus's flank repeat memo.
type AnchorCtx<'a> = (&'a LocusSpec, &'a ShortModelParams, &'a FlankRepeatMemo);

/// `is_locus_repeat_substring` per static reference slice of one locus (#42), by `(row, k)`:
/// right-flank prefix (row 0) / left-flank suffix (row 1) of length `k`, straddle probes (row 2).
pub(crate) struct FlankRepeatMemo([[OnceCell<bool>; FLANK_PROBE_BP + 1]; 3]);

impl Default for FlankRepeatMemo {
    fn default() -> Self {
        let row = || std::array::from_fn(|_| OnceCell::new());
        Self(std::array::from_fn(|_| row()))
    }
}

/// `is_locus_repeat_substring(slice)`, memoized in slot `(row, k)` when it exists.
fn repeat_flag(slice: &[u8], (row, k): (usize, usize), (locus, p, memo): AnchorCtx<'_>) -> bool {
    let compute = || is_locus_repeat_substring(slice, (locus, p));
    let cell = memo.0[row].get(k);
    cell.map_or_else(compute, |c| *c.get_or_init(compute))
}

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

pub(super) fn hamming_mismatches(a: &[u8], b: &[u8]) -> usize {
    a.iter()
        .zip(b)
        .filter(|&(&x, &y)| normalize_base(x) != normalize_base(y))
        .count()
}

fn short_terminal_anchor(
    seq: &[u8],
    flank: &[u8],
    read: &RawReadRecord,
    (locus, p, memo): AnchorCtx<'_>,
    is_left: bool,
) -> Option<(usize, usize)> {
    let max_k = flank.len().min(FLANK_PROBE_BP - 1).min(seq.len());
    let pieces = |k: usize| {
        if is_left {
            (&seq[..k], &flank[flank.len() - k..], k)
        } else {
            let rs = seq.len() - k;
            (&seq[rs..], &flank[..k], rs)
        }
    };
    // One exact k places the junction even in a near-periodic flank (SCA7 CCGCCGCCTCCG); a
    // truly periodic one (FRDA poly-A) matches at several k.
    let mut exact_ks: Option<usize> = None;
    let mut count_exact = || {
        *exact_ks.get_or_insert_with(|| {
            (p.min_rescue_anchor_bp..=max_k)
                .filter(|&k| {
                    let (q, f, _) = pieces(k);
                    hamming_mismatches(q, f) == 0
                })
                .count()
        })
    };
    let mut best: Option<(usize, usize, usize)> = None;
    for k in (p.min_rescue_anchor_bp..=max_k).rev() {
        let (q_slice, f_slice, pos) = pieces(k);
        let mism = hamming_mismatches(q_slice, f_slice);
        #[expect(clippy::integer_division, reason = "1 mismatch per 12 bp tolerance")]
        if mism <= k / 12
            && best.is_none_or(|b| mism < b.0)
            && !repeat_flag(f_slice, (usize::from(is_left), k), (locus, p, memo))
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
            if coord_ok || is_non_periodic_flank(f_slice) || (mism == 0 && count_exact() == 1) {
                best = Some((mism, pos, k));
            }
        }
    }
    // Fewest mismatches wins: a longer k with one mismatch swallows a unit into a poly-A flank.
    best.filter(|b| b.2 >= p.min_short_anchor_bp)
        .map(|b| (b.1, b.2))
        .or_else(|| seeded_terminal_anchor(seq, flank, is_left, p.seed_anchor_bp))
}

/// An exact, non-periodic, unique flank seed at the read end fixes the junction by itself, so
/// clustered errors in GC-rich flank bases next to the repeat (FMR1) may exceed 1 per 12 bp.
fn seeded_terminal_anchor(
    seq: &[u8],
    flank: &[u8],
    is_left: bool,
    seed_bp: usize,
) -> Option<(usize, usize)> {
    if seq.len() < seed_bp {
        return None;
    }
    let probe = if is_left {
        &flank[flank.len().saturating_sub(FLANK_PROBE_BP)..]
    } else {
        &flank[..flank.len().min(FLANK_PROBE_BP)]
    };
    let seed = if is_left {
        &seq[..seed_bp]
    } else {
        &seq[seq.len() - seed_bp..]
    };
    if !is_non_periodic_flank(seed) {
        return None;
    }
    let mut hits = probe
        .windows(seed_bp)
        .enumerate()
        .filter(|(_, w)| hamming_mismatches(w, seed) == 0)
        .map(|(j, _)| j);
    let j = hits.next()?;
    if hits.next().is_some() {
        return None;
    }
    let k = if is_left {
        probe.len() - j
    } else {
        j + seed_bp
    };
    if k > seq.len() {
        return None;
    }
    let (q, f, pos) = if is_left {
        (&seq[..k], &probe[j..], k)
    } else {
        (&seq[seq.len() - k..], &probe[..k], seq.len() - k)
    };
    #[expect(
        clippy::integer_division,
        reason = "1 mismatch per 6 bp beyond an exact seed"
    )]
    (hamming_mismatches(q, f) <= k / 6 && !junction_fits_shifted(seq, probe, pos, is_left))
        .then_some((pos, k))
}

/// A 1 bp indel between seed and junction shows as the 8 read bases next to the junction fitting
/// the flank strictly better one base off: the seed's placement is then not trusted.
fn junction_fits_shifted(seq: &[u8], probe: &[u8], pos: usize, is_left: bool) -> bool {
    const W: usize = 8;
    if pos <= W || pos + W >= seq.len() || probe.len() < W {
        return false;
    }
    let fl = if is_left {
        &probe[probe.len() - W..]
    } else {
        &probe[..W]
    };
    let at = |shift: isize| {
        let start = pos.saturating_add_signed(shift) - if is_left { W } else { 0 };
        hamming_mismatches(&seq[start..start + W], fl)
    };
    let here = at(0);
    at(-1) < here || at(1) < here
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

fn boundary_probe_max_err(read: &RawReadRecord, p: &ShortModelParams) -> f64 {
    if read.mean_qual() >= 20.0 {
        p.boundary_probe_max_err
    } else {
        p.boundary_probe_max_err_low_qual
    }
}

fn rescue_both_unanchored_20bp(
    seq: &[u8],
    probes: (&[u8], &[u8]),
    read: &RawReadRecord,
    (locus, p, memo): AnchorCtx<'_>,
) -> AnchorState {
    let (lp20, rp20) = probes;
    let b_err = boundary_probe_max_err(read, p);
    let l_win = &seq[..seq.len().min(BOUNDARY_SEARCH_BP)];
    let r_off = seq.len().saturating_sub(BOUNDARY_SEARCH_BP);
    let r_win = &seq[r_off..];

    let l_hit = locate_flank_anchors(l_win, lp20, &[], b_err)
        .left
        .filter(|_| !repeat_flag(lp20, (1, lp20.len()), (locus, p, memo)));
    let r_hit = locate_flank_anchors(r_win, &[], rp20, b_err)
        .right
        .filter(|_| !repeat_flag(rp20, (0, rp20.len()), (locus, p, memo)));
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
    (locus, p, memo): AnchorCtx<'_>,
) -> AnchorState {
    let (mut l_end, mut r_start, mut l_bp, mut r_bp) = state;
    let (left_flank, right_flank) = flanks;
    let lp20 = &left_flank[left_flank.len().saturating_sub(BOUNDARY_PROBE_BP)..];
    let rp20 = &right_flank[..right_flank.len().min(BOUNDARY_PROBE_BP)];
    let b_err = boundary_probe_max_err(read, p);

    match (l_end, r_start) {
        (None, Some(rs_abs)) => {
            let lim = rs_abs.min(BOUNDARY_SEARCH_BP).min(seq.len());
            let hit = locate_flank_anchors(&seq[..lim], lp20, &[], b_err);
            if let (Some(le), Some(lh)) = (hit.left_end, hit.left)
                && !repeat_flag(lp20, (1, lp20.len()), (locus, p, memo))
            {
                l_end = Some(le);
                l_bp = lh.end_exclusive() - lh.start_pos;
            }
        }
        (Some(le_abs), None) => {
            let r_off = seq.len().saturating_sub(BOUNDARY_SEARCH_BP).max(le_abs);
            let hit = locate_flank_anchors(&seq[r_off..], &[], rp20, b_err);
            if let (Some(rs_rel), Some(rh)) = (hit.right_start, hit.right)
                && !repeat_flag(rp20, (0, rp20.len()), (locus, p, memo))
            {
                r_start = Some(r_off + rs_rel);
                r_bp = rh.end_exclusive() - rh.start_pos;
            }
        }
        (None, None) => {
            return rescue_both_unanchored_20bp(seq, (lp20, rp20), read, (locus, p, memo));
        }
        _ => {}
    }
    (l_end, r_start, l_bp, r_bp)
}

fn rescue_straddling_terminal(
    seq: &[u8],
    state: AnchorState,
    read: &RawReadRecord,
    (locus, p, memo): AnchorCtx<'_>,
    ref_ctx: &LocusRefContext,
) -> AnchorState {
    let (mut l_end, mut r_start, mut l_bp, mut r_bp) = state;
    let ref_rep = &ref_ctx.ref_bases[usize::from(ref_ctx.has_pad_base)..];
    if ref_rep.len() < STRADDLE_REP_BP * 2 {
        return state;
    }
    let (lf, rf) = ref_ctx.flanks(locus);
    let b_err = boundary_probe_max_err(read, p);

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
            if !repeat_flag(&probe, (2, 0), (locus, p, memo))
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
            if !repeat_flag(&probe, (2, 1), (locus, p, memo))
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
fn rescue_max_mism(k: usize, min_short_anchor_bp: usize) -> usize {
    if k >= min_short_anchor_bp {
        k / 12
    } else {
        // 8-9 bp pieces get one mismatch: SCA37's flank `AAATAAAT` is 1 off `(AAAAT)n`.
        usize::from(k >= 8)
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
fn is_locus_repeat_substring(slice: &[u8], (locus, p): (&LocusSpec, &ShortModelParams)) -> bool {
    if locus.canonical_motifs.contains(&canonical_motif(slice)) {
        return true;
    }
    let norm: Vec<u8> = slice.iter().copied().map(normalize_base).collect();
    let tol = rescue_max_mism(norm.len(), p.min_short_anchor_bp);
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
    (locus, p, memo): AnchorCtx<'_>,
) -> AnchorState {
    let (mut l_end, mut r_start, mut l_bp, mut r_bp) = state;
    // Testing k = 10 too: if the read holds >= 10 bp of a periodic flank (FRDA's poly-A), a
    // 9 bp match fits at a wrong offset, so an exact 10 bp match means "cannot place".
    if let (Some(le), None) = (l_end, r_start)
        && l_bp >= p.min_short_anchor_bp
    {
        let max_k = right_flank
            .len()
            .min(p.min_short_anchor_bp)
            .min(seq.len().saturating_sub(le));
        for k in (p.min_rescue_anchor_bp..=max_k).rev() {
            let f_pre = &right_flank[..k];
            let rs = seq.len() - k;
            if hamming_mismatches(&seq[rs..], f_pre) == 0
                && !repeat_flag(f_pre, (0, k), (locus, p, memo))
            {
                if k < p.min_short_anchor_bp {
                    r_start = Some(rs);
                    r_bp = k;
                }
                break;
            }
        }
    } else if let (None, Some(rs)) = (l_end, r_start)
        && r_bp >= p.min_short_anchor_bp
    {
        let max_k = left_flank.len().min(p.min_short_anchor_bp).min(rs);
        for k in (p.min_rescue_anchor_bp..=max_k).rev() {
            let f_suf = &left_flank[left_flank.len() - k..];
            if hamming_mismatches(&seq[..k], f_suf) == 0
                && !repeat_flag(f_suf, (1, k), (locus, p, memo))
            {
                if k < p.min_short_anchor_bp {
                    l_end = Some(k);
                    l_bp = k;
                }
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
    (max_err, (locus, p, _)): (f64, AnchorCtx<'_>),
) -> AnchorState {
    let gap_is_repeat = |gap: &[u8]| {
        gap.len() < FLANK_PROBE_BP
            || best_irr_motif_purity(gap, locus, p.purity_phase_window_bp)
                .is_some_and(|(_, q)| q >= p.overflow_gap_min_purity)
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
    ctx: AnchorCtx<'_>,
    ref_ctx: &LocusRefContext,
) -> AnchorState {
    let (locus, p, _) = ctx;
    let (left_flank, right_flank) = ref_ctx.flanks(locus);
    let lp = &left_flank[left_flank.len().saturating_sub(FLANK_PROBE_BP)..];
    let rp = &right_flank[..right_flank.len().min(FLANK_PROBE_BP)];
    let max_err = if read.mean_qual() >= 20.0 {
        p.flank_max_err
    } else {
        p.flank_max_err_low_qual
    };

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
            (max_err, ctx),
        );
    }

    if (state.0.is_none() || state.1.is_none()) && !search_slice.is_empty() {
        state = rescue_boundary_20bp(seq, state, (left_flank, right_flank), read, ctx);
        state = rescue_straddling_terminal(seq, state, read, ctx, ref_ctx);
    }

    if seq.len() <= 600 {
        if state.0.is_none()
            && let Some((le, l_len)) = short_terminal_anchor(seq, left_flank, read, ctx, true)
        {
            state.0 = Some(le);
            state.2 = l_len;
        }
        if state.1.is_none()
            && let Some((rs, r_len)) = short_terminal_anchor(seq, right_flank, read, ctx, false)
        {
            state.1 = Some(rs);
            state.3 = r_len;
        }
        state = rescue_short_opposite_flank(seq, state, left_flank, right_flank, ctx);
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
    p: &ShortModelParams,
) -> ReadAnchorHit {
    locate_read_anchors_memo(read, ref_ctx, (locus, p, &FlankRepeatMemo::default()))
}

/// [`locate_read_anchors`] reusing `memo`, which must only ever see this `(locus, ref_ctx, p)`.
pub(crate) fn locate_read_anchors_memo(
    read: &RawReadRecord,
    ref_ctx: &LocusRefContext,
    ctx: AnchorCtx<'_>,
) -> ReadAnchorHit {
    let fwd = anchor_single_orientation(&read.seq, read, ctx, ref_ctx);
    // A rescued mate placed off the window may sit on the opposite strand (FXN GAA on a TTC tract).
    // ponytail: coordinates only; a mate on another contig inside these coordinates skips the rc try.
    let in_window = read.pos0 < i64::try_from(ref_ctx.win_end0).unwrap_or(i64::MAX)
        && read.end0 > i64::try_from(ref_ctx.win_start0).unwrap_or(0);
    if fwd.0.is_some() || fwd.1.is_some() || (!read.is_unmapped() && in_window) {
        return anchor_hit_from_state(read.seq.clone(), read.qual.clone(), fwd);
    }
    let rc_seq = revcomp_bytes(&read.seq);
    let rc = anchor_single_orientation(&rc_seq, read, ctx, ref_ctx);
    if rc.0.is_some() || rc.1.is_some() {
        let mut rc_qual = read.qual.clone();
        rc_qual.reverse();
        return anchor_hit_from_state(rc_seq, rc_qual, rc);
    }
    anchor_hit_from_state(read.seq.clone(), read.qual.clone(), (None, None, 0, 0))
}

#[cfg(test)]
#[path = "fragment_anchor_tests.rs"]
mod tests;
