//! Long-read flank anchors past the projected window (overflow) or behind a flank indel (reprobe).

use super::{
    AnchorCtx, AnchorState, BOUNDARY_PROBE_BP, FLANK_PROBE_BP, LONG_READ_MIN_BP, hit_fits_repeat,
    is_non_periodic_flank, left_coord_agrees_30bp, memo_irr_motif_purity, right_coord_agrees_30bp,
};
use crate::automaton::{DecompScratch, decompose_slice};
use crate::genotype::types::{LocusRefContext, RawReadRecord};
use crate::seq::revcomp_bytes;
use crate::simd::{FlankAnchors, MyersHit, locate_flank_anchors};

/// Shortest window `memo_irr_motif_purity` scores; also the repeat-edge scan window.
const EDGE_WINDOW_BP: usize = 30;
/// Gaps longer than this decompose in full only if an end piece passes first (~0.2 µs/bp).
const LONG_GAP_BP: usize = 5_000;
const GAP_END_PIECE_BP: usize = 1_000;

/// Where [`repeat_edge`] lands on the reference from one far probe, relative to the catalogue
/// boundary (positive = rightward): an A-rich or repeat-like flank next to the repeat, or catalogue
/// padding, shifts it; a repeat-like stretch separated from the repeat by unique flank stops it
/// early (`separated`).
#[derive(Debug, Clone, Copy)]
pub(super) struct RefEdge {
    pub(super) shift: isize,
    pub(super) separated: bool,
}

/// [`RefEdge`] per side (right, left) and per `flank_reprobe_offsets_bp` entry.
pub(super) type RefEdgeShifts = [[Option<RefEdge>; 3]; 2];

/// A gap of fewer than [`FLANK_PROBE_BP`] bases, or one that is repeat by motif purity or, for
/// indel-dense reads whose motif phase shifts every few dozen bp (Sequel II FMR1 CGG), by grammar.
fn is_repeat_gap(gap: &[u8], ctx: AnchorCtx<'_>) -> bool {
    let n = gap.len();
    let ends_pass = || {
        // A speed screen, not a stricter test: one noisy ONT kilobase (ws-18 C9) fails its piece.
        n <= LONG_GAP_BP
            || by_grammar(&gap[..GAP_END_PIECE_BP], ctx)
            || by_grammar(&gap[n - GAP_END_PIECE_BP..], ctx)
    };
    n < FLANK_PROBE_BP || is_repeat_window(gap, ctx) || (ends_pass() && by_grammar(gap, ctx))
}

fn by_grammar(g: &[u8], ctx: AnchorCtx<'_>) -> bool {
    decompose_slice(ctx.0, g, None, false, &mut DecompScratch::default()).purity
        >= ctx.1.overflow_gap_min_decomp_purity
}

fn is_repeat_window(w: &[u8], ctx: AnchorCtx<'_>) -> bool {
    memo_irr_motif_purity(w, ctx).is_some_and(|(_, q)| q >= ctx.1.overflow_gap_min_purity)
}

/// An overflow flank sits past the projected window only if the repeat runs on to it, so the gap
/// between window edge and hit must be repeat (else a paralogous flank copy, issue #17). Then
/// `reprobe_far_flank` tries probes deeper in the flanks.
pub(super) fn rescue_overflow_flank(
    seq: &[u8],
    mut st: AnchorState,
    win: (usize, usize),
    probes: (&[u8], &[u8]),
    (ref_ctx, max_err, ctx): (&LocusRefContext, f64, AnchorCtx<'_>),
) -> AnchorState {
    let we = win.0 + win.1;
    if let (Some(le), None) = (st.0, st.1)
        && we < seq.len()
    {
        let off = we.saturating_sub(FLANK_PROBE_BP).max(le);
        let hit = locate_flank_anchors(&seq[off..], &[], probes.1, max_err);
        if let (Some(rs), Some(rh)) = (hit.right_start, hit.right)
            && is_repeat_gap(&seq[we.min(off + rs)..off + rs], ctx)
        {
            (st.1, st.3) = (Some(off + rs), rh.end_exclusive() - rh.start_pos);
        }
    } else if let (None, Some(rs)) = (st.0, st.1)
        && win.0 > 0
    {
        let lim = (win.0 + FLANK_PROBE_BP).min(rs);
        let hit = locate_flank_anchors(&seq[..lim], probes.0, &[], max_err);
        if let (Some(le), Some(lh)) = (hit.left_end, hit.left)
            && is_repeat_gap(&seq[le.min(win.0)..win.0], ctx)
        {
            (st.0, st.2) = (Some(le), lh.end_exclusive() - lh.start_pos);
        }
    }
    if seq.len() <= LONG_READ_MIN_BP {
        return st;
    }
    reprobe_far_flank(seq, st, win, ref_ctx, (max_err, ctx))
}

/// Repeat edge between the anchored side and a far probe hit: the first repeat window met walking
/// from the hit back at most `reach` bp, refined to where the motif period stops.
fn repeat_edge(
    seq: &[u8],
    (lo, hi): (usize, usize),
    reach: usize,
    is_right: bool,
    ctx: AnchorCtx<'_>,
) -> Option<usize> {
    let per = usize::try_from(ctx.0.primary_motif_len.max(1)).unwrap_or(1);
    let span = hi.checked_sub(lo)?;
    let steps = reach.min(span.checked_sub(EDGE_WINDOW_BP)?);
    let edge = (0..=steps).find_map(|j| {
        let x = if is_right { hi - j } else { lo + j };
        let w = if is_right {
            &seq[x - EDGE_WINDOW_BP..x]
        } else {
            &seq[x..x + EDGE_WINDOW_BP]
        };
        is_repeat_window(w, ctx).then_some(x)
    })?;
    // Walk the window outward from its inner end; the edge is where in-period matches minus
    // misses peaks, so trailing flank bases that only pass the window purity are dropped.
    let (mut score, mut best) = (0_i32, (0_i32, edge));
    for d in per..EDGE_WINDOW_BP {
        let (i, j, out) = if is_right {
            let i = edge - EDGE_WINDOW_BP + d;
            (i, i - per, i + 1)
        } else {
            let i = edge + EDGE_WINDOW_BP - 1 - d;
            (i, i + per, i)
        };
        score += if seq[i] == seq[j] { 1 } else { -1 };
        if score > best.0 || d == per {
            best = (score, out);
        }
    }
    Some(best.1)
}

/// [`RefEdgeShifts`] of `ref_ctx`: [`repeat_edge`] run on the reference window from each probe.
fn ref_edge_shifts(ref_ctx: &LocusRefContext, ctx: AnchorCtx<'_>) -> RefEdgeShifts {
    let w = ref_ctx.ref_window.as_slice();
    let (lf, rf) = ref_ctx.flanks(ctx.0);
    let (rel_s, rel_e) = (lf.len(), w.len() - rf.len());
    let per = usize::try_from(ctx.0.primary_motif_len.max(1)).unwrap_or(1);
    // Every edge window from the boundary out to the edge is repeat: the flank next to the repeat
    // is repeat-like (FXN A-rich), not a stretch separated from it by unique flank (FMR1 CGG-like).
    let contiguous = |lo: usize, hi: usize, is_right: bool| {
        (lo..=hi).all(|x| {
            let piece = if is_right {
                w.get(x.saturating_sub(EDGE_WINDOW_BP)..x)
            } else {
                w.get(x..x + EDGE_WINDOW_BP)
            };
            piece.is_some_and(|pc| pc.len() == EDGE_WINDOW_BP && is_repeat_window(pc, ctx))
        })
    };
    let edge = |b: usize, at: usize, inward: bool, sep: bool| {
        let d = isize::try_from(b).ok()? - isize::try_from(at).ok()?;
        Some(RefEdge {
            shift: d,
            separated: !inward && d.unsigned_abs() > per && sep,
        })
    };
    let mut out = [[None; 3]; 2];
    for (i, &off) in ctx.1.flank_reprobe_offsets_bp.iter().enumerate() {
        let reach = off + FLANK_PROBE_BP;
        if rf.len() >= reach
            && let Some(b) = repeat_edge(w, (0, rel_e + off), reach, true, ctx)
        {
            out[0][i] = edge(b, rel_e, b <= rel_e, !contiguous(rel_e, b, true));
        }
        if lf.len() >= reach
            && let Some(b) = repeat_edge(w, (rel_s - off, w.len()), reach, false, ctx)
        {
            out[1][i] = edge(b, rel_s, b >= rel_s, !contiguous(b, rel_s, false));
        }
    }
    out
}

/// Read boundary from its repeat edge `b`. A plain reference shift is subtracted, unless the read
/// holds a unique 12-mer of `outer` (the flank up to the probe) on the repeat side of the shifted
/// `b` (not of `b`: the shifted-over flank, FXN's left poly-A, is flank): its edge then stopped at
/// a repeat-like stretch cleaner than the reference's (review of 05436e0). Past a separated
/// stretch the read edge may sit at the stretch or at the repeat (a noisy stretch fails the window
/// purity), so the reference piece from the stretch to the boundary is searched on both sides of
/// `b` and the boundary is where it ends; no match (the read lost the stretch, or an indel there)
/// tries the piece's repeat-side 30 bp, then keeps `b` unless the read still holds the piece's
/// unique flank on the repeat side of `b` (it stopped at the stretch, so the boundary is unknown).
pub(super) fn place_boundary(
    seq: &[u8],
    (b, bound): (usize, usize),
    (e, piece, outer): (RefEdge, &[u8], &[u8]),
    is_right: bool,
    (max_err, ctx): (f64, AnchorCtx<'_>),
) -> Option<usize> {
    if !e.separated {
        let x = b.checked_add_signed(-e.shift)?;
        let inner = if is_right {
            seq.get(x.saturating_sub(outer.len()).max(bound)..x)?
        } else {
            seq.get(x..(x + outer.len()).min(bound))?
        };
        let in_bound = if is_right { x >= bound } else { x <= bound };
        return (in_bound && !has_unique_kmer(outer, inner, ctx)).then_some(x);
    }
    let span = piece.len() + EDGE_WINDOW_BP;
    let find = |pc: &[u8]| {
        if is_right {
            let lo = b.saturating_sub(span).max(bound);
            let hay = seq.get(lo..(b + span).min(seq.len()))?;
            locate_flank_anchors(hay, &[], pc, max_err)
                .right_start
                .map(|r| lo + r)
        } else {
            let lo = b.saturating_sub(span);
            let hay = seq.get(lo..(b + span).min(bound))?;
            locate_flank_anchors(hay, pc, &[], max_err)
                .left_end
                .map(|l| lo + l)
        }
    };
    // A flank indel inside the piece (C9 left: 25 bp deleted 30 bp out) leaves its repeat-side end.
    let k = piece.len().min(EDGE_WINDOW_BP);
    let tail = if is_right {
        &piece[..k]
    } else {
        &piece[piece.len() - k..]
    };
    let inner = if is_right {
        b.checked_sub(span).and_then(|lo| seq.get(lo..b))
    } else {
        seq.get(b..b + span)
    };
    find(piece)
        .or_else(|| find(tail))
        .or_else(|| inner.filter(|g| !has_unique_kmer(piece, g, ctx)).map(|_| b))
}

/// Whether `hay` holds an exact 12-mer of `piece` that no locus motif tiling contains: the read
/// still carries the unique flank between a stretch and the repeat, so its edge is the stretch.
fn has_unique_kmer(piece: &[u8], hay: &[u8], ctx: AnchorCtx<'_>) -> bool {
    const K: usize = 12;
    let tiles: Vec<Vec<u8>> = ctx
        .0
        .canonical_motifs
        .iter()
        .filter(|m| !m.is_empty())
        .flat_map(|m| {
            [
                m.repeat(K.div_ceil(m.len()) + 1),
                revcomp_bytes(m).repeat(K.div_ceil(m.len()) + 1),
            ]
        })
        .collect();
    piece
        .windows(K)
        .filter(|k| !tiles.iter().any(|t| t.windows(K).any(|w| w == *k)))
        .any(|k| hay.windows(K).any(|w| w == k))
}

/// An indel next to the repeat (FXN expanded alleles: a 45 bp Alu deletion 30 bp into the right
/// flank) fails the adjacent probe: probes `flank_reprobe_offsets_bp` further in place the flank,
/// and the boundary is the repeat edge corrected by the reference ([`place_boundary`]), so neither
/// the flank indel nor a repeat-like flank changes the size. The #17 gap guard still applies, and
/// a hit at its own boundary (`flank_reprobe_min_flank_bp`) is a repeat-like probe inside the repeat.
fn reprobe_far_flank(
    seq: &[u8],
    mut st: AnchorState,
    win: (usize, usize),
    ref_ctx: &LocusRefContext,
    (max_err, ctx): (f64, AnchorCtx<'_>),
) -> AnchorState {
    let shifts = ctx.2.1.get_or_init(|| ref_edge_shifts(ref_ctx, ctx));
    let w = ref_ctx.ref_window.as_slice();
    let (left_flank, right_flank) = ref_ctx.flanks(ctx.0);
    let (rel_s, rel_e) = (left_flank.len(), w.len() - right_flank.len());
    let we = win.0 + win.1;
    for (i, &off) in ctx.1.flank_reprobe_offsets_bp.iter().enumerate() {
        let reach = off + FLANK_PROBE_BP;
        if let (Some(le), None, Some(e)) = (st.0, st.1, shifts[0][i]) {
            let piece = &w[rel_e..rel_e.saturating_add_signed(e.shift).max(rel_e)];
            let hit = locate_flank_anchors(&seq[le..], &[], &right_flank[off..reach], max_err);
            if let (Some(h), Some(rh)) = (hit.right_start, hit.right)
                && let Some(b) = repeat_edge(seq, (le, le + h), reach, true, ctx)
                && let Some(b) = place_boundary(
                    seq,
                    (b, le),
                    (e, piece, &right_flank[..off]),
                    true,
                    (max_err, ctx),
                )
                && le + h >= b + ctx.1.flank_reprobe_min_flank_bp
                && is_repeat_gap(&seq[we.min(b)..b], ctx)
            {
                (st.1, st.3) = (Some(b), rh.end_exclusive() - rh.start_pos);
            }
        } else if let (None, Some(rs), Some(e)) = (st.0, st.1, shifts[1][i]) {
            let piece = &w[rel_s.saturating_add_signed(e.shift).min(rel_s)..rel_s];
            let s = rel_s - reach;
            let hit = locate_flank_anchors(&seq[..rs], &w[s..s + FLANK_PROBE_BP], &[], max_err);
            if let (Some(l), Some(lh)) = (hit.left_end, hit.left)
                && let Some(b) = repeat_edge(seq, (l, rs), reach, false, ctx)
                && let Some(b) = place_boundary(
                    seq,
                    (b, rs),
                    (e, piece, &w[rel_s - off..rel_s]),
                    false,
                    (max_err, ctx),
                )
                && b >= l + ctx.1.flank_reprobe_min_flank_bp
                && is_repeat_gap(&seq[b..win.0.max(b)], ctx)
            {
                (st.0, st.2) = (Some(b), lh.end_exclusive() - lh.start_pos);
            }
        }
    }
    st
}

/// `anchors` less a 64 bp probe placed with edits on read bases the locus motif tiles as well:
/// repeat, not a junction (an `AG` flank run with `AAAG` interruptions fits the tract start).
/// A side so dropped takes the longest read end that is exactly the flank's
/// junction-side piece (`BOUNDARY_PROBE_BP..64` bp): the read ends inside the flank.
pub(super) fn off_repeat(
    mut anchors: FlankAnchors,
    (slice, sub_off, read): (&[u8], usize, &RawReadRecord),
    probes: (&[u8], &[u8]),
    ctx: AnchorCtx<'_>,
) -> FlankAnchors {
    let on_repeat =
        |h: Option<MyersHit>| h.is_some_and(|h| h.cost > 0 && hit_fits_repeat(slice, h, ctx));
    if on_repeat(anchors.left) {
        anchors.left = end_piece(slice, (sub_off, read), (probes.0, true), ctx);
        anchors.left_end = anchors.left.map(|h| h.end_exclusive());
    }
    if on_repeat(anchors.right) {
        anchors.right = end_piece(slice, (sub_off, read), (probes.1, false), ctx);
        anchors.right_start = anchors.right.map(|h| h.start_pos);
    }
    anchors
}

/// The longest read end of `BOUNDARY_PROBE_BP..probe.len()` bp equal to the flank's
/// junction-side piece (left: read start = probe suffix; right: read end = probe prefix), as an
/// exact hit; a shorter match is the flank's self-similarity. Not on a motif-pure piece, and a
/// periodic piece only where the read's mapping agrees within 30 bp (the 20 bp rescue's rule).
fn end_piece(
    seq: &[u8],
    (sub_off, read): (usize, &RawReadRecord),
    (probe, is_left): (&[u8], bool),
    ctx: AnchorCtx<'_>,
) -> Option<MyersHit> {
    let top = probe.len().min(seq.len() + 1);
    let k = (BOUNDARY_PROBE_BP..top).rev().find(|&k| {
        if is_left {
            seq[..k] == probe[probe.len() - k..]
        } else {
            seq[seq.len() - k..] == probe[..k]
        }
    })?;
    let start_pos = if is_left { 0 } else { seq.len() - k };
    let hit = MyersHit {
        start_pos,
        end_pos: start_pos + k - 1,
        cost: 0,
    };
    let (locus, contig) = (ctx.0, ctx.3);
    let placed = if is_left {
        left_coord_agrees_30bp(sub_off + k, read, (locus.start0, contig))
    } else {
        right_coord_agrees_30bp(
            sub_off + seq.len(),
            sub_off + start_pos,
            read,
            (locus.end, contig),
        )
    };
    let piece = &seq[start_pos..start_pos + k];
    (!hit_fits_repeat(seq, hit, ctx) && (placed || is_non_periodic_flank(piece))).then_some(hit)
}
