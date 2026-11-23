//! Flank re-anchoring and `IRR` motif purity.

use std::cell::OnceCell;

use crate::catalog::LocusSpec;
use crate::genotype::flank_realign::{FlankRealignMode, realign_hit, shadow_read};
use crate::genotype::params::ShortModelParams;
use crate::genotype::repeat_piece::{has_window_within_mism, is_locus_repeat_substring};
use crate::genotype::types::{LocusRefContext, RawReadRecord};
use crate::genotype::unit_kmers::{UnitKmers, locus_has_multi_or_long_units};
pub(crate) use crate::genotype::unit_kmers::{
    best_irr_motif_purity, best_irr_motif_purity_with_kmers,
};
use crate::seq::{PackedRead256, normalize_base, revcomp_bytes};
use crate::simd::{MyersHit, locate_flank_anchors};
use overflow::{RefEdgeShifts, off_repeat, rescue_overflow_flank};
use refine::anchor_hit_from_state;
pub(crate) use refine::{far_llrs_outside_tract, mates_overlap_as_aligned, refine_junctions};

pub(crate) const FLANK_PROBE_BP: usize = 64;
const BOUNDARY_PROBE_BP: usize = 20;
const LONG_READ_PROJ_MARGIN_BP: usize = 1_500;
/// Reads longer than this are searched in a projected window and may be reprobed far in a flank.
const LONG_READ_MIN_BP: usize = 1_000;

/// Locus, params, memo, and the locus contig (`None` when unknown: positions alone are trusted).
type AnchorCtx<'a> = (
    &'a LocusSpec,
    &'a ShortModelParams,
    &'a FlankRepeatMemo,
    Option<i32>,
);

/// `is_locus_repeat_substring` per static reference slice of one locus (#42), by `(row, k)`:
/// right-flank prefix (row 0) / left-flank suffix (row 1) of length `k`, straddle probes (row 2);
/// plus the reference repeat-edge shifts of the far flank probes and the locus [`UnitKmers`]
/// (`None` unless multi/long-unit), built once per locus instead of per gap window.
pub(crate) struct FlankRepeatMemo(
    [[OnceCell<bool>; FLANK_PROBE_BP + 1]; 3],
    OnceCell<RefEdgeShifts>,
    OnceCell<Option<UnitKmers>>,
    [OnceCell<bool>; 2],
);

impl Default for FlankRepeatMemo {
    fn default() -> Self {
        let row = || std::array::from_fn(|_| OnceCell::new());
        Self(
            std::array::from_fn(|_| row()),
            OnceCell::new(),
            OnceCell::new(),
            [OnceCell::new(), OnceCell::new()],
        )
    }
}

impl FlankRepeatMemo {
    /// The [`UnitKmers`] of `locus` (`None` unless multi/long-unit), built on first use.
    pub(crate) fn unit_kmers(&self, locus: &LocusSpec) -> Option<&UnitKmers> {
        self.2
            .get_or_init(|| {
                locus_has_multi_or_long_units(locus).then(|| UnitKmers::from_locus(locus))
            })
            .as_ref()
    }
}

/// [`best_irr_motif_purity`] with the locus [`UnitKmers`] memoized in `memo`.
fn memo_irr_motif_purity(seq: &[u8], (locus, p, memo, _): AnchorCtx<'_>) -> Option<(Vec<u8>, f64)> {
    let uk = memo.unit_kmers(locus);
    best_irr_motif_purity_with_kmers(seq, locus, uk, p.purity_phase_window_bp)
}

/// `is_locus_repeat_substring(slice)`, memoized in slot `(row, k)` when it exists.
fn repeat_flag(slice: &[u8], (row, k): (usize, usize), (locus, p, memo, _): AnchorCtx<'_>) -> bool {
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
    pub(crate) reverse: bool,
    /// An anchor was dropped as ambiguous (`refine::ref_check`): no partial sizes from it.
    pub(crate) ambiguous_end: bool,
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

/// [`hamming_mismatches`] when it is `<= max`, else `None`: stops at the first mismatch past
/// `max`, so a hopeless candidate costs a few bases instead of its whole length.
pub(super) fn hamming_within(a: &[u8], b: &[u8], max: usize) -> Option<usize> {
    let mut mism = 0;
    for (&x, &y) in a.iter().zip(b) {
        if normalize_base(x) != normalize_base(y) {
            mism += 1;
            if mism > max {
                return None;
            }
        }
    }
    Some(mism)
}

fn short_terminal_anchor(
    seq: &[u8],
    flank: &[u8],
    read: &RawReadRecord,
    (locus, p, memo, contig): AnchorCtx<'_>,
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
                    hamming_within(q, f, 0).is_some()
                })
                .count()
        })
    };
    let mut best: Option<(usize, usize, usize)> = None;
    for k in (p.min_rescue_anchor_bp..=max_k).rev() {
        let (q_slice, f_slice, pos) = pieces(k);
        // Only `mism <= k / 12` and fewer than the best so far can win.
        #[expect(clippy::integer_division, reason = "1 mismatch per 12 bp tolerance")]
        let cap = best.map_or(Some(k / 12), |b| b.0.checked_sub(1).map(|c| c.min(k / 12)));
        if let Some(mism) = cap.and_then(|c| hamming_within(q_slice, f_slice, c))
            && !repeat_flag(f_slice, (usize::from(is_left), k), (locus, p, memo, contig))
        {
            let k_i64 = i64::try_from(k).unwrap_or(0);
            let coord_ok = !read.is_unmapped()
                && contig.is_none_or(|c| read.ref_id == c)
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
        .filter(|(_, w)| hamming_within(w, seed, 0).is_some())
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
    (hamming_within(q, f, k / 6).is_some() && !junction_fits_shifted(seq, probe, pos, is_left))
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

fn left_coord_agrees_30bp(
    le: usize,
    read: &RawReadRecord,
    (locus_start0, contig): (u64, Option<i32>),
) -> bool {
    if read.is_unmapped() || read.pos0 < 0 || contig.is_some_and(|c| read.ref_id != c) {
        return false;
    }
    let exp_pos0 = i64::try_from(locus_start0).unwrap_or(0) - i64::try_from(le).unwrap_or(0);
    (read.pos0 - exp_pos0).abs() <= 30
}

fn right_coord_agrees_30bp(
    seq_len: usize,
    rs: usize,
    read: &RawReadRecord,
    (locus_end0, contig): (u64, Option<i32>),
) -> bool {
    if read.is_unmapped() || read.end0 <= 0 || contig.is_some_and(|c| read.ref_id != c) {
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

/// A boundary-probe `hit` on `win` whose read bases a locus-unit tiling fits within
/// `boundary_probe_repeat_excess` edits of the hit's own cost: repeat bases, no junction (a read
/// ending in the repeat next to an impure flank places the 20 bp probe on the repeat).
/// ponytail: a rejected hit does not retry the next-best probe position; a true junction that ties
/// repeat bases (2+ errors in the flank piece) leaves the read a lower bound, never a wrong call.
fn hit_fits_repeat(win: &[u8], hit: MyersHit, (locus, p, _, _): AnchorCtx<'_>) -> bool {
    let piece = &win[hit.start_pos..hit.end_exclusive()];
    let need = hit.cost.saturating_add(p.boundary_probe_repeat_excess);
    #[expect(
        clippy::integer_division,
        reason = "units tiling the piece plus phase slack"
    )]
    let tile = |u: &[u8]| u.repeat(piece.len() / u.len() + 2);
    locus.motifs_ref_oriented.iter().any(|u| {
        !u.is_empty()
            && locate_flank_anchors(&tile(u), piece, &[], 1.0)
                .left
                .is_some_and(|r| r.cost < need)
    })
}

fn boundary_probe_max_err(read: &RawReadRecord, p: &ShortModelParams) -> f64 {
    if read.mean_qual() >= p.low_qual_mean_q {
        p.boundary_probe_max_err
    } else {
        p.boundary_probe_max_err_low_qual
    }
}

fn rescue_both_unanchored_20bp(
    seq: &[u8],
    probes: (&[u8], &[u8]),
    read: &RawReadRecord,
    (locus, p, memo, contig): AnchorCtx<'_>,
) -> AnchorState {
    let (lp20, rp20) = probes;
    let b_err = boundary_probe_max_err(read, p);
    let l_win = &seq[..seq.len().min(BOUNDARY_SEARCH_BP)];
    let r_off = seq.len().saturating_sub(BOUNDARY_SEARCH_BP);
    let r_win = &seq[r_off..];

    let ctx = (locus, p, memo, contig);
    let l_hit = locate_flank_anchors(l_win, lp20, &[], b_err)
        .left
        .filter(|&h| !repeat_flag(lp20, (1, lp20.len()), ctx) && !hit_fits_repeat(l_win, h, ctx));
    let r_hit = locate_flank_anchors(r_win, &[], rp20, b_err)
        .right
        .filter(|&h| !repeat_flag(rp20, (0, rp20.len()), ctx) && !hit_fits_repeat(r_win, h, ctx));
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
        if left_coord_agrees_30bp(le, read, (locus.start0, contig)) || is_non_periodic_flank(lp20) {
            state.0 = Some(le);
            state.2 = lh.end_exclusive() - lh.start_pos;
        }
    }
    if let Some(rh) = r_hit {
        let rs = r_off + rh.start_pos;
        let ok_pair = state.0.is_some_and(|le| le <= rs);
        if ok_pair
            || right_coord_agrees_30bp(seq.len(), rs, read, (locus.end, contig))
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
    (locus, p, memo, contig): AnchorCtx<'_>,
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
                && !repeat_flag(lp20, (1, lp20.len()), (locus, p, memo, contig))
                && !hit_fits_repeat(seq, lh, (locus, p, memo, contig))
            {
                l_end = Some(le);
                l_bp = lh.end_exclusive() - lh.start_pos;
            }
        }
        (Some(le_abs), None) => {
            let r_off = seq.len().saturating_sub(BOUNDARY_SEARCH_BP).max(le_abs);
            let hit = locate_flank_anchors(&seq[r_off..], &[], rp20, b_err);
            if let (Some(rs_rel), Some(rh)) = (hit.right_start, hit.right)
                && !repeat_flag(rp20, (0, rp20.len()), (locus, p, memo, contig))
                && !hit_fits_repeat(&seq[r_off..], rh, (locus, p, memo, contig))
            {
                r_start = Some(r_off + rs_rel);
                r_bp = rh.end_exclusive() - rh.start_pos;
            }
        }
        (None, None) => {
            return rescue_both_unanchored_20bp(seq, (lp20, rp20), read, (locus, p, memo, contig));
        }
        _ => {}
    }
    (l_end, r_start, l_bp, r_bp)
}

fn rescue_straddling_terminal(
    seq: &[u8],
    state: AnchorState,
    read: &RawReadRecord,
    (locus, p, memo, contig): AnchorCtx<'_>,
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
            if !repeat_flag(&probe, (2, 0), (locus, p, memo, contig))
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
            if !repeat_flag(&probe, (2, 1), (locus, p, memo, contig))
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

/// Longest exact non-repeat flank piece of `min_rescue..=max_k` bp at a read end, if < `min_short`.
fn short_exact_end(
    seq: &[u8],
    flanks: (&[u8], &[u8]),
    (max_k, is_left): (usize, bool),
    ctx: AnchorCtx<'_>,
) -> Option<usize> {
    let flank = if is_left { flanks.0 } else { flanks.1 };
    let max_k = max_k.min(flank.len()).min(seq.len());
    let piece = |k: usize| {
        if is_left {
            (&seq[..k], &flank[flank.len() - k..])
        } else {
            (&seq[seq.len() - k..], &flank[..k])
        }
    };
    // The longest exact piece decides: a repeat-like one (an AG flank run next to an AG tract)
    // places the junction as well as a shorter piece further out, so the read cannot be placed.
    (ctx.1.min_rescue_anchor_bp..=max_k)
        .rev()
        .find(|&k| hamming_within(piece(k).0, piece(k).1, 0).is_some())
        .filter(|&k| {
            k < ctx.1.min_short_anchor_bp
                && !repeat_flag(piece(k).1, (usize::from(is_left), k), ctx)
        })
}

fn rescue_short_opposite_flank(
    seq: &[u8],
    st: AnchorState,
    flanks: (&[u8], &[u8]),
    ctx: AnchorCtx<'_>,
) -> AnchorState {
    let min_k = ctx.1.min_short_anchor_bp;
    // Testing k >= 10 too: if the read holds >= 10 bp of a periodic flank (FRDA's poly-A, TCF4's
    // GGA next to GCA), a 9 bp match fits a period early, so any longer exact match (which the
    // terminal anchor refused as ambiguous) means "cannot place".
    let top = FLANK_PROBE_BP - 1;
    let end = |max_k: usize, is_left| short_exact_end(seq, flanks, (max_k, is_left), ctx);
    match (st.0, st.1) {
        (Some(le), None) if st.2 >= min_k => end(top.min(seq.len().saturating_sub(le)), false)
            .map_or(st, |k| (st.0, Some(seq.len() - k), st.2, k)),
        (None, Some(rs)) if st.3 >= min_k => {
            end(top.min(rs), true).map_or(st, |k| (Some(k), st.1, k, st.3))
        }
        // A read enclosing a near-read-length allele may hold < 10 bp of each flank.
        (None, None) => match (
            end(top.min(seq.len() >> 1), true),
            end(top.min(seq.len() >> 1), false),
        ) {
            // A piece that recurs inside the read (FMR1 AGG, CAG/CAA) marks no unique junction.
            (Some(kl), Some(kr))
                if [&seq[..kl], &seq[seq.len() - kr..]].iter().all(|piece| {
                    let k = piece.len();
                    !has_window_within_mism(&seq[k..seq.len() - k], piece, 0)
                }) =>
            {
                (Some(kl), Some(seq.len() - kr), kl, kr)
            }
            _ => st,
        },
        _ => st,
    }
}

fn select_anchor_search_slice<'a>(
    seq: &'a [u8],
    read: &RawReadRecord,
    locus: &LocusSpec,
) -> (usize, &'a [u8]) {
    if seq.len() <= LONG_READ_MIN_BP {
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
    ctx: AnchorCtx<'_>,
    ref_ctx: &LocusRefContext,
) -> AnchorState {
    let (locus, p, _, _) = ctx;
    let (left_flank, right_flank) = ref_ctx.flanks(locus);
    let lp = &left_flank[left_flank.len().saturating_sub(FLANK_PROBE_BP)..];
    let rp = &right_flank[..right_flank.len().min(FLANK_PROBE_BP)];
    let max_err = if read.mean_qual() >= p.low_qual_mean_q {
        p.flank_max_err
    } else {
        p.flank_max_err_low_qual
    };

    let (sub_off, search_slice) = select_anchor_search_slice(seq, read, locus);
    let found = locate_flank_anchors(search_slice, lp, rp, max_err);
    let anchors = off_repeat(found, (search_slice, sub_off, read), (lp, rp), ctx);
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
            (ref_ctx, max_err, ctx),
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
        state = rescue_short_opposite_flank(seq, state, (left_flank, right_flank), ctx);
        state = refine_junctions((seq, read), state, ref_ctx, ctx);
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

/// Re-anchors `read` against `[locus.start0, locus.end)` flanks (`10..64 bp` boundary safe).
#[cfg(test)]
pub(crate) fn locate_read_anchors(
    read: &RawReadRecord,
    locus: &LocusSpec,
    ref_ctx: &LocusRefContext,
    p: &ShortModelParams,
) -> ReadAnchorHit {
    locate_read_anchors_memo(read, ref_ctx, (locus, p, &FlankRepeatMemo::default(), None))
}

/// Re-anchors `read` (see `locate_read_anchors`) reusing `memo`, which must only ever see this `(locus, ref_ctx, p)`.
pub(crate) fn locate_read_anchors_memo(
    read: &RawReadRecord,
    ref_ctx: &LocusRefContext,
    ctx: AnchorCtx<'_>,
) -> ReadAnchorHit {
    let mut hit = locate_oriented(read, ref_ctx, ctx);
    hit.reverse = read.is_reverse() != (hit.seq_plus != read.seq);
    match ctx.1.flank_realign.mode {
        FlankRealignMode::Off => {}
        FlankRealignMode::Shadow => shadow_read(&hit, (ctx.0, ctx.1), ref_ctx, FLANK_PROBE_BP),
        FlankRealignMode::On => {
            realign_hit(&mut hit, (ctx.0, ctx.1), ref_ctx, FLANK_PROBE_BP, &ctx.2.3);
        }
    }
    hit
}

fn locate_oriented(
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

#[path = "fragment_anchor_overflow.rs"]
mod overflow;
#[path = "fragment_anchor_refine.rs"]
mod refine;

#[cfg(test)]
#[path = "fragment_anchor_tests.rs"]
mod tests;
