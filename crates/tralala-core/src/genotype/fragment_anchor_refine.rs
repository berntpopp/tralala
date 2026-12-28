//! Junction refinement of a placed flank anchor (WS-3L).
//!
//! A probe needs ~20 flank bases. A read holding fewer of a near-motif or periodic flank
//! (TCF4 `(GAG)n|(CAG)n`, FRDA poly-A`|(GAA)n`) can reach that length by reading the first
//! repeat units as flank with mismatches, which drops units from the count. A rescued mate off
//! target has no coordinates to stop it.

use super::{AnchorCtx, AnchorState, FLANK_PROBE_BP, ReadAnchorHit, hamming_mismatches};
use crate::catalog::LocusSpec;
use crate::genotype::background::alignment_explains;
use crate::genotype::flank_realign::FlankRealignMode;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{LocusRefContext, RawReadRecord};
use crate::num::{f64_to_u32_clamped, usize_to_f64};

/// Flank bases compared at a candidate junction (the boundary probe length).
const WINDOW_BP: usize = 20;

/// The left junction `le` moved back by up to `max_units` units to the junction with the fewest
/// errors (ties: the latest), counting the `WINDOW_BP` read bases before it against the flank
/// (cut at the read start, at most one error) plus the moved bases against the read's own unit
/// after `le` (at most one error; an error in that unit itself, FRDA v3 read 316 `A16|GATGAA..`,
/// keeps the junction), and only below `le`'s own flank errors. The moved bases must fit the
/// unit strictly better than the flank: a sample SNP in a poly-A flank leaves them one error
/// off either way (review probe: `(GAA)20` called 21-22).
/// Unchanged when `le`'s flank piece matches; never below `min_k` flank bases. Only near-exact
/// fits move it: junk read ends by a degenerate `GCN` unit fit loosely (WS-2K HPE5 15/15).
/// The move must also lower the errors over the read's flank bases up to a probe's length: a
/// sample SNV that continues the unit beside a periodic flank (tgedge2 `(TG)14|(AG)13`, read
/// `(TG)15(AG)12`) fits the window a unit late but not the flank past its run (counted 15).
pub(super) fn refine_left_junction(
    seq: &[u8],
    le: usize,
    flank: &[u8],
    (unit, max_units, min_k): (usize, usize, usize),
) -> usize {
    if unit == 0 || le + unit > seq.len() {
        return le;
    }
    if let Some(j) = shrink_left_junction(seq, le, flank, (unit, max_units)) {
        return j;
    }
    let flank_mism = |j: usize| {
        let m = j.min(WINDOW_BP).min(flank.len());
        hamming_mismatches(&seq[j - m..j], &flank[flank.len() - m..])
    };
    let base = flank_mism(le);
    if base == 0 {
        return le;
    }
    let rep_mism = |j: usize| {
        (j..le)
            .filter(|&i| seq[i] != seq[le + (unit - (le - i) % unit) % unit])
            .count()
    };
    let lo = le
        .saturating_sub(max_units * unit)
        .max(le.saturating_sub(flank.len()))
        .max(min_k);
    let probe_fit = |j: usize, rep: usize| {
        let s = j - j
            .min(FLANK_PROBE_BP)
            .min(flank.len().saturating_sub(le - j));
        let tail = |e: usize| &flank[flank.len() - (e - s)..];
        rep + hamming_mismatches(&seq[s..j], tail(j)) < hamming_mismatches(&seq[s..le], tail(le))
    };
    let fit = |j: usize| {
        let moved_flank =
            hamming_mismatches(&seq[j..le], &flank[flank.len().saturating_sub(le - j)..]);
        let (rep, fl) = (rep_mism(j), flank_mism(j));
        (fl <= 1 && rep <= 1 && rep < moved_flank && probe_fit(j, rep)).then_some(fl + rep)
    };
    (lo..le)
        .rev()
        .fold((base, le), |best, j| match fit(j) {
            Some(t) if t < best.0 => (t, j),
            _ => best,
        })
        .1
}

/// `le` moved forward by up to `max_units` whole units when its `WINDOW_BP` flank piece matches
/// but its flank bases up to a probe's length do not, and the read's bases before the moved
/// junction fit the flank within one error and no worse than `le`'s plus the moved bases against
/// the read's unit after them (fewest errors, ties: the nearest). A 20 bp boundary probe inside a
/// periodic flank run (tgedge2 `(TG)14|(AG)13`, read `(TG)15(AG)12` after a flank SNV) fits a
/// unit early exactly; the flank past the run does not (counted 15). A read ending inside the
/// run cannot tell the two apart and keeps its junction.
fn shrink_left_junction(
    seq: &[u8],
    le: usize,
    flank: &[u8],
    (unit, max_units): (usize, usize),
) -> Option<usize> {
    let s = le.saturating_sub(FLANK_PROBE_BP);
    let fl = |j: usize| {
        (j - s <= flank.len())
            .then(|| hamming_mismatches(&seq[s..j], &flank[flank.len() - (j - s)..]))
    };
    let m = le.min(WINDOW_BP).min(flank.len());
    let exact = hamming_mismatches(&seq[le - m..le], &flank[flank.len() - m..]) == 0;
    let at_le = fl(le).filter(|&e| exact && e > 0)?;
    (1..=max_units)
        .map(|k| le + k * unit)
        .take_while(|&j| j + unit <= seq.len())
        .filter_map(|j| {
            let rep = (le..j)
                .filter(|&i| seq[i] != seq[j + (i - le) % unit])
                .count();
            fl(j)
                .filter(|&e| e <= 1 && e <= at_le + rep)
                .map(|e| (e, j))
        })
        .min()
        .map(|(_, j)| j)
}

/// [`refine_left_junction`] mirrored for the right junction `rs` (`flank`: the right flank).
pub(super) fn refine_right_junction(
    seq: &[u8],
    rs: usize,
    flank: &[u8],
    geom: (usize, usize, usize),
) -> usize {
    let m = (seq.len().saturating_sub(rs))
        .min(FLANK_PROBE_BP)
        .min(flank.len());
    if rs > seq.len() || hamming_mismatches(&seq[rs..rs + m], &flank[..m]) == 0 {
        return rs;
    }
    let rev: Vec<u8> = seq.iter().rev().copied().collect();
    let rev_flank: Vec<u8> = flank.iter().rev().copied().collect();
    let n = seq.len();
    n - refine_left_junction(&rev, n - rs.min(n), &rev_flank, geom)
}

/// A read-end flank piece against the reference read shifted `d` bp into the tract.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum RefShift {
    Keep,
    /// The reference read explains the piece best shifted by this many bp: the junction moves.
    Move(usize),
    /// ... as well as at the junction, or only past the reference tract: no anchor.
    Ambiguous,
}

/// The right-end piece `seq[rs..]` (its first `WINDOW_BP` bases: a sample indel further out,
/// `HG002` `chr12:838078` `TAG` 14 bp into the flank, misaligns the rest, and a compound
/// segment's flank holds the other tract), led by the read's last tract unit, against the
/// reference `near · tract · flank` at the tract end and `d` bp before it, `d` in `1..=tract.len()`; the
/// leading unit keeps a shift in the tract's phase. A periodic or motif-like flank fits a 64 bp
/// probe a tract early with errors the shifted reference does not make (catdense `(TTCC)10`
/// before `TCCCTCCC..`: a read 24 bp into it counted 0): the junction moves by `d` while that
/// leaves `min_anchor` piece bases and a tract no longer
/// than the reference's. A piece the
/// shifted reference reads as well (`(AT)22ACAC` before `(AC)6TT`: a read under 14 bp into it
/// counted 22), or only past the reference tract (`HG002` `(GATA)5` beside a `GATA`-like
/// flank, truth 24,40), does not say where the tract ends: no anchor, while the junction itself
/// fits within the probe's `flank_max_err` share (rounded up): past it the anchor is misplaced,
/// not ambiguous, and stays (catdense `chr9:33981103` lost a good left flank so). Among shifts
/// tied at the fewest errors, `prefer` (the read's own alignment's) wins, then the shortest: a
/// tract-long window inside a `TA`-rich flank reads `d` 20 and 22 alike (#111 `chr10:29833662`).
fn ref_shift_right(
    seq: &[u8],
    (le, rs): (usize, usize),
    (near, tract, flank): (&[u8], &[u8], &[u8]),
    (min_anchor, unit, max_err): (usize, usize, f64),
    prefer: Option<usize>,
) -> RefShift {
    let full_bp = seq.len().saturating_sub(rs);
    let piece_bp = full_bp.min(WINDOW_BP);
    let lead = unit.min(rs.saturating_sub(le)).min(near.len());
    if piece_bp == 0 || piece_bp > flank.len() || rs < le {
        return RefShift::Keep;
    }
    let window = &seq[rs - lead..rs + piece_bp];
    let reference = [near, tract, flank].concat();
    let (t, junction) = (tract.len(), near.len() + tract.len());
    let at = |d: usize| hamming_mismatches(window, &reference[junction - d - lead..]);
    let at_junction = at(0);
    let max_err = f64_to_u32_clamped((max_err * usize_to_f64(window.len())).ceil()) as usize;
    match (1..=t).map(|d| (at(d), Some(d) != prefer, d)).min() {
        Some((e, _, d)) if e < at_junction && full_bp >= d + min_anchor && rs - le + d <= t => {
            RefShift::Move(d)
        }
        Some((e, _, _)) if e <= at_junction && at_junction <= max_err => RefShift::Ambiguous,
        _ => RefShift::Keep,
    }
}

/// [`ref_shift_right`] mirrored for the left-end piece `seq[..le]` (`flank`: the left flank).
fn ref_shift_left(
    seq: &[u8],
    (le, rs): (usize, usize),
    (flank, tract, near): (&[u8], &[u8], &[u8]),
    geom: (usize, usize, f64),
    prefer: Option<usize>,
) -> RefShift {
    let rev = |x: &[u8]| x.iter().rev().copied().collect::<Vec<u8>>();
    let n = seq.len();
    let mirrored = (n - rs.min(n), n - le.min(n));
    let parts = (rev(near), rev(tract), rev(flank));
    ref_shift_right(
        &rev(seq),
        mirrored,
        (&parts.0, &parts.1, &parts.2),
        geom,
        prefer,
    )
}

/// [`ref_shift_right`]'s `(min_anchor, unit, max_err)`.
fn shift_geom(locus: &LocusSpec, p: &ShortModelParams) -> (usize, usize, f64) {
    (
        p.min_short_anchor_bp,
        locus.primary_motif_len as usize,
        p.flank_max_err,
    )
}

/// The reference as `(left flank, tract, right flank)`, each flank cut to the
/// `WINDOW_BP.max(unit)` bases next to the tract that [`ref_shift_right`] compares (its window is
/// one unit of tract plus at most `WINDOW_BP` of flank): no per-read copy of the kb flanks.
fn ref_parts<'a>(
    ref_ctx: &'a LocusRefContext,
    locus: &LocusSpec,
) -> (&'a [u8], &'a [u8], &'a [u8]) {
    let (left, right) = ref_ctx.flanks(locus);
    let tract = &ref_ctx.ref_window[left.len()..ref_ctx.ref_window.len() - right.len()];
    let keep = WINDOW_BP.max(locus.primary_motif_len as usize);
    let near = &left[left.len().saturating_sub(keep)..];
    (near, tract, &right[..right.len().min(keep)])
}

/// Whether the far-flank piece of a flanking partial's tail `seq[beg..end]` (its last `b` bases
/// when `left`-anchored, else its first `b`, `b` the peak of its far-flank ratios `far`) is one the shifted reference read explains as well
/// or better ([`ref_shift_right`]): it does not place the repeat end (`(AT)22ACAC` before
/// `(AC)6TT`: a tail ending `ACACA` put the end 4 bp early, 44,48 at `PASS`).
fn far_end_in_tract(
    seq: &[u8],
    (beg, end, far): (usize, usize, &[f64]),
    left: bool,
    (ref_ctx, locus, p): (&LocusRefContext, &LocusSpec, &ShortModelParams),
) -> bool {
    let b = peak_bp(far);
    if !p.junction_ref_check || b == 0 || beg + b > end || end > seq.len() {
        return false;
    }
    let parts = ref_parts(ref_ctx, locus);
    let geom = shift_geom(locus, p);
    let shift = if left {
        ref_shift_right(&seq[..end], (beg, end - b), parts, geom, None)
    } else {
        ref_shift_left(&seq[beg..], (b, end - beg), parts, geom, None)
    };
    shift != RefShift::Keep
}

/// A partial's far-flank ratios `far`, none when [`far_end_in_tract`].
pub(crate) fn far_llrs_outside_tract(
    seq: &[u8],
    (beg, end, far): (usize, usize, Vec<f64>),
    left: bool,
    ctx: (&LocusRefContext, &LocusSpec, &ShortModelParams),
) -> Vec<f64> {
    if far_end_in_tract(seq, (beg, end, &far), left, ctx) {
        Vec::new()
    } else {
        far
    }
}

/// Anchor length marking a dropped ambiguous anchor in an [`AnchorState`]: the hit becomes
/// [`ReadAnchorHit::ambiguous_end`](super::ReadAnchorHit) and sizes nothing as a partial (from
/// its other end it would run on through the repeat-like flank: `HG002` `chr9:79169259`
/// `(TCTT)n` called 36,120, `chr8:116752787` `(GGAA)n` 48,136).
pub(super) const AMBIGUOUS_BP: usize = usize::MAX;

/// The far-flank bases `b` of a tail's highest positive far-flank ratio (`0`: none).
fn peak_bp(far: &[f64]) -> usize {
    (far.iter().enumerate().skip(1))
        .filter(|(_, x)| **x > 0.0)
        .max_by(|a, b| a.1.total_cmp(b.1))
        .map_or(0, |(b, _)| b)
}

/// The hit of an anchoring `AnchorState` ([`AMBIGUOUS_BP`] anchors become `ambiguous_end`).
pub(super) fn anchor_hit_from_state(
    seq_plus: Vec<u8>,
    qual_plus: Vec<u8>,
    s: AnchorState,
) -> ReadAnchorHit {
    ReadAnchorHit {
        seq_plus,
        qual_plus,
        left_end: s.0,
        right_start: s.1,
        left_anchor_bp: if s.2 == AMBIGUOUS_BP { 0 } else { s.2 },
        right_anchor_bp: if s.3 == AMBIGUOUS_BP { 0 } else { s.3 },
        reverse: false,
        ambiguous_end: s.2 == AMBIGUOUS_BP || s.3 == AMBIGUOUS_BP,
    }
}

impl ReadAnchorHit {
    /// No anchor placed and none dropped as ambiguous: a candidate in-repeat read (a dropped
    /// tandem-copy read is none: catdense v1 `(TCT)n` 66 bp, 24 stray `IRR`s in r4).
    pub(crate) const fn is_bare(&self) -> bool {
        self.left_end.is_none() && self.right_start.is_none() && !self.ambiguous_end
    }
}

/// Query positions where `read`'s gap-free alignment puts the tract start and end, each read
/// from its own read end (callers take gap-free reads only, [`reads_reference_there`]).
fn aligned_junctions(seq: &[u8], read: &RawReadRecord, locus: &LocusSpec) -> (i64, i64) {
    let at = |x: u64| i64::try_from(x).unwrap_or(i64::MAX);
    let n = i64::try_from(seq.len()).unwrap_or(i64::MAX);
    let first = read.pos0 - i64::from(read.lead_soft_clip);
    let past = read.end0 + i64::from(read.trail_soft_clip);
    (at(locus.start0) - first, n - (past - at(locus.end)))
}

/// Both junctions of a both-anchored, cleanly aligned reference read (a `CIGAR`: a merged mate
/// pair has no alignment to trust; [`cleanly_aligned`],
/// [`reads_reference_there`]: a contraction beside a repeat-like flank aligned gap-free reads
/// a few mismatches off, `HG002` `chr8:116752787` `(GGAA)n`) checked
/// against the shifted reference ([`ref_shift_right`]), but only a junction the read's own
/// alignment also disagrees with ([`aligned_junctions`]; the read is gap-free, so exactly): a
/// reference-explained flank piece alone does not move a read of a real short allele
/// (`HG002` `chr8:135946766` `(GA)n` 6,30 read 26,30). A move must land where the alignment
/// puts the junction; an ambiguous anchor is dropped ([`AMBIGUOUS_BP`]). An exact gap-free
/// reference read takes its alignment's junctions ([`snap_to_alignment`]).
fn ref_check(
    (seq, read): (&[u8], &RawReadRecord),
    state: AnchorState,
    ref_ctx: &LocusRefContext,
    (locus, p, _, contig): AnchorCtx<'_>,
) -> AnchorState {
    let (Some(l), Some(r)) = (state.0, state.1) else {
        return state;
    };
    if !p.junction_ref_check || l > r || r > seq.len() {
        return state;
    }
    let (al, ar) = aligned_junctions(seq, read, locus);
    if !trusted((seq, read), ref_ctx, (p, contig)) {
        let near = near_tract((al, ar), seq.len());
        let near_ok = !read.cigar_ops.is_empty()
            && cleanly_aligned(seq, read, (p, contig))
            && reference_mismatches((seq, read), ref_ctx, near)
                .is_some_and(|m| m <= p.junction_ref_max_mismatch);
        return if near_ok {
            shift_to_alignment(seq, state, (al, ar), ((ref_ctx, locus, p), false))
        } else {
            state
        };
    }
    if reads_reference_there((seq, read), ref_ctx, 0) {
        return snap_to_alignment(seq, state, (al, ar), (ref_ctx, locus, p));
    }
    shift_to_alignment(seq, state, (al, ar), ((ref_ctx, locus, p), true))
}

/// Read positions of the tract at `(al, ar)` and [`WINDOW_BP`] of flank on each side, within a
/// read of `n` bp.
fn near_tract((al, ar): (i64, i64), n: usize) -> Option<(usize, usize)> {
    let w = i64::try_from(WINDOW_BP).unwrap_or(0);
    let at = |x: i64| usize::try_from(x.clamp(0, i64::try_from(n).unwrap_or(i64::MAX))).ok();
    at(al - w).zip(at(ar + w))
}

/// Whether `read`'s own alignment can place its junctions: it has a `CIGAR`, explains the read
/// cleanly ([`cleanly_aligned`]) and reads the reference there gap-free to within
/// `junction_ref_max_mismatch` ([`reads_reference_there`]).
fn trusted(
    (seq, read): (&[u8], &RawReadRecord),
    ref_ctx: &LocusRefContext,
    (p, contig): (&ShortModelParams, Option<i32>),
) -> bool {
    !read.cigar_ops.is_empty()
        && cleanly_aligned(seq, read, (p, contig))
        && reads_reference_there((seq, read), ref_ctx, p.junction_ref_max_mismatch)
}

/// [`ref_check`]'s move of each junction off the read's alignment `(al, ar)` to it, when the
/// shifted reference reads the junction's piece better there ([`RefShift::Move`]); an
/// ambiguous junction is dropped when `drop`. A read whose alignment reads the reference
/// near the tract ([`near_tract`]) but not over its whole length (sequencing errors further
/// out) moves too, but drops nothing: its alignment agrees with the move (#111
/// `chr10:29833662` `(TA)13`: reads with 3-7 errors far from it counted 2, called 2/13).
fn shift_to_alignment(
    seq: &[u8],
    state: AnchorState,
    (al, ar): (i64, i64),
    ((ref_ctx, locus, p), drop): ((&LocusRefContext, &LocusSpec, &ShortModelParams), bool),
) -> AnchorState {
    let (mut le, mut rs, mut l_bp, mut r_bp) = state;
    let (Some(l), Some(r)) = (le, rs) else {
        return state;
    };
    let off = |q: usize, want: i64| i64::try_from(q).unwrap_or(i64::MAX) != want;
    let gap = |a: i64, b: i64| usize::try_from(a - b).ok();
    let (parts, geom) = (ref_parts(ref_ctx, locus), shift_geom(locus, p));
    if off(r, ar) {
        match ref_shift_right(seq, (l, r), parts, geom, gap(ar, bp(r))) {
            RefShift::Move(d) if !off(r + d, ar) => {
                (rs, r_bp) = (Some(r + d), r_bp.saturating_sub(d));
            }
            RefShift::Ambiguous if drop => (rs, r_bp) = (None, AMBIGUOUS_BP),
            _ => {}
        }
    }
    if off(l, al) {
        match ref_shift_left(seq, (l, rs.unwrap_or(r)), parts, geom, gap(bp(l), al)) {
            RefShift::Move(d) if !off(l - d, al) => {
                (le, l_bp) = (Some(l - d), l_bp.saturating_sub(d));
            }
            RefShift::Ambiguous if drop => (le, l_bp) = (None, AMBIGUOUS_BP),
            _ => {}
        }
    }
    (le, rs, l_bp, r_bp)
}

fn bp(x: usize) -> i64 {
    i64::try_from(x).unwrap_or(i64::MAX)
}

/// The junctions of an exact gap-free reference read moved to where its alignment puts the
/// tract (`(al, ar)`, [`aligned_junctions`]): the read is the reference there, so is its tract
/// (catdense `chr9:33981103` `(AT)17` before `TTCTGG(AT)n`: both junctions placed at the same
/// base, 5 bp into the left flank). A moved junction whose piece the shifted reference reads as well
/// ([`ref_shift_right`]: under 14 bp of `(AC)6TT` after `(AT)22ACAC`), or that leaves under
/// `min_anchor` flank bases, is dropped ([`AMBIGUOUS_BP`]). Junctions outside the read leave it
/// (a tandem copy's: [`coord_check`]).
fn snap_to_alignment(
    seq: &[u8],
    state: AnchorState,
    (al, ar): (i64, i64),
    (ref_ctx, locus, p): (&LocusRefContext, &LocusSpec, &ShortModelParams),
) -> AnchorState {
    let len = seq.len();
    let (Ok(lj), Ok(rj)) = (usize::try_from(al), usize::try_from(ar)) else {
        return state;
    };
    if lj > rj || rj > len {
        return state;
    }
    let (parts, geom) = (ref_parts(ref_ctx, locus), shift_geom(locus, p));
    let ambiguous = |shift: RefShift, flank_bp: usize| {
        shift == RefShift::Ambiguous || flank_bp < p.min_short_anchor_bp
    };
    let right = ambiguous(ref_shift_right(seq, (lj, rj), parts, geom, None), len - rj);
    let left = ambiguous(ref_shift_left(seq, (lj, rj), parts, geom, None), lj);
    // A junction already where the alignment puts it keeps its anchor as placed.
    let pick = |was: (Option<usize>, usize), drop: bool, j: usize, bp: usize| match was.0 {
        Some(x) if x == j => was,
        _ if drop => (None, AMBIGUOUS_BP),
        _ => (Some(j), bp),
    };
    let (le, l_bp) = pick((state.0, state.2), left, lj, lj);
    let (rs, r_bp) = pick((state.1, state.3), right, rj, len - rj);
    (le, rs, l_bp, r_bp)
}

/// Whether `read`'s own alignment explains it ([`alignment_explains`]) on the locus contig (when
/// known), `seq` being its bases as aligned.
fn cleanly_aligned(
    seq: &[u8],
    read: &RawReadRecord,
    (p, contig): (&ShortModelParams, Option<i32>),
) -> bool {
    alignment_explains(read, p)
        && contig.is_none_or(|c| c == read.ref_id)
        && seq == read.seq.as_slice()
}

/// Whether `read`'s gap-free alignment reads the reference where it lies, to within
/// `max_mismatch`: a read of another allele does not, whatever its `CIGAR` claims
/// (a contraction beside a repeat-like flank can align gap-free a few mismatches off).
fn reads_reference_there(
    (seq, read): (&[u8], &RawReadRecord),
    ref_ctx: &LocusRefContext,
    max_mismatch: usize,
) -> bool {
    reference_mismatches((seq, read), ref_ctx, Some((0, seq.len())))
        .is_some_and(|m| m <= max_mismatch)
}

/// Mismatches of `read`'s gap-free alignment against the reference where it lies, at read
/// positions `near`; `None` when it is gapped, empty or off the reference window.
fn reference_mismatches(
    (seq, read): (&[u8], &RawReadRecord),
    ref_ctx: &LocusRefContext,
    near: Option<(usize, usize)>,
) -> Option<usize> {
    if read.cigar_ops.iter().any(|&op| matches!(op & 0xF, 1 | 2)) {
        return None;
    }
    let lead = read.lead_soft_clip as usize;
    let aligned = seq
        .get(lead..seq.len().saturating_sub(read.trail_soft_clip as usize))
        .filter(|a| !a.is_empty())?;
    let off = usize::try_from(read.pos0 - i64::try_from(ref_ctx.win_start0).ok()?).ok()?;
    let there = ref_ctx.ref_window.get(off..off + aligned.len())?;
    let (lo, hi) = near?;
    let (lo, hi) = (
        lo.saturating_sub(lead),
        hi.saturating_sub(lead).min(aligned.len()),
    );
    Some(hamming_mismatches(aligned.get(lo..hi)?, &there[lo..hi]))
}

/// Whether mates whose sequences overlap by `seq_ov` bp may merge: unless both are cleanly
/// aligned gap-free reference reads ([`cleanly_aligned`], [`reads_reference_there`]), whose
/// alignments, clips included, must then overlap by exactly as much. A tandem copy aliases their ends
/// (catdense `chr20:36858311` `X(AC)20 X(AC)13 X`: a 348 bp fragment merged to 266 bp, one copy
/// short, enclosed 14 units). Other mates the aligner placed ([`placed`]) neither merge when
/// both lie on one side of the tract ([`placed_clear_of_tract`]) nor when their alignments
/// overlap by less than `seq_ov` minus the tract and `elsewhere_max_indel_bp`, more than any
/// allele of the locus can hide (#111 `chr4:181403849`: a mate on a 95% copy 450 bp upstream
/// merged with a locus mate 470 bp away through the copy's flank, enclosing 5 units of 9).
pub(crate) fn mates_overlap_as_aligned(
    (r1, r2): (&RawReadRecord, &RawReadRecord),
    seq_ov: usize,
    (ref_ctx, locus, p, contig): (&LocusRefContext, &LocusSpec, &ShortModelParams, Option<i32>),
) -> bool {
    let reference = |r: &RawReadRecord| {
        cleanly_aligned(&r.seq, r, (p, contig))
            && reads_reference_there((&r.seq, r), ref_ctx, p.junction_coord_max_mismatch)
    };
    if !p.junction_ref_check || r1.ref_id != r2.ref_id {
        return true;
    }
    // The sequence overlap holds clipped bases too: so does the alignment span compared.
    let ((f1, p1), (f2, p2)) = (clipped_span(r1), clipped_span(r2));
    let aligned_ov = p1.min(p2) - f1.max(f2);
    let seq_ov = i64::try_from(seq_ov).unwrap_or(i64::MAX);
    if reference(r1) && reference(r2) {
        return aligned_ov == seq_ov;
    }
    if !placed(r1, (p, contig)) || !placed(r2, (p, contig)) {
        return true;
    }
    let tract = i64::try_from(locus.end.saturating_sub(locus.start0)).unwrap_or(i64::MAX);
    let hidden = tract.saturating_add(i64::from(p.elsewhere_max_indel_bp));
    !placed_clear_of_tract(&[r1, r2], locus, (p, contig))
        && aligned_ov.saturating_add(hidden) >= seq_ov
}

/// `r`'s aligned reference span, its soft clips included.
fn clipped_span(r: &RawReadRecord) -> (i64, i64) {
    (
        r.pos0 - i64::from(r.lead_soft_clip),
        r.end0 + i64::from(r.trail_soft_clip),
    )
}

/// Whether the aligner placed `r` ([`alignment_explains`]) on the locus contig (when known).
fn placed(r: &RawReadRecord, (p, contig): (&ShortModelParams, Option<i32>)) -> bool {
    alignment_explains(r, p) && contig.is_none_or(|c| c == r.ref_id)
}

/// Whether the aligner placed all of `reads` ([`placed`]), clips included, on one side of the
/// tract: they hold none of it, so flank anchors on both sides are a nearby copy's (#111
/// `chr4:181403849` `(AG)9`: mates on a 95% copy `(AG)5` 450 bp upstream enclosed 5 units).
fn placed_clear_of_tract(
    reads: &[&RawReadRecord],
    locus: &LocusSpec,
    geo: (&ShortModelParams, Option<i32>),
) -> bool {
    let at = |x: u64| i64::try_from(x).unwrap_or(i64::MAX);
    let spans = || reads.iter().map(|r| clipped_span(r));
    reads.iter().all(|r| placed(r, geo))
        && (spans().all(|(_, e)| e <= at(locus.start0)) || spans().all(|(b, _)| b >= at(locus.end)))
}

/// A cleanly aligned read ([`cleanly_aligned`]) that reads the reference where it lies
/// ([`reads_reference_there`], so gap-free) but puts a junction off the locus by more than the
/// `junction_refine_max_units` units the refinement may move it keeps no anchor (both sides
/// ambiguous, [`AMBIGUOUS_BP`]: one left would make a partial of the copy's run, a 25/12 bp copy
/// read in review of 8a6559f): the read is a tandem copy of
/// the locus and its flanks (catdense `chr20:36858311` `X(AC)20 X(AC)13 X`: reads over the
/// second copy counted 13-14, called 28,40; `chr9:33981103` partials of the next `(AT)n` copy
/// read its flank as this one's far flank, called 28,34). Each side is read from its own end;
/// only a copy read to within `junction_coord_max_mismatch` and `junction_coord_min_flank_bp`
/// read bases past the junction name the copy (not the anchor: `chr1:27489453`'s 18 bp ones).
/// A both-anchored read placed clear of the tract ([`placed_clear_of_tract`]) that reads the
/// reference there to within `junction_ref_max_mismatch` loses both anchors too (#111
/// `chr4:181403849`'s 95% copy); one that does not may be an allele the aligner parked on a
/// tandem copy, and keeps them (`chr20:36858311`, `chr16:10652451`: dropped, 26,42 -> 28,42).
fn coord_check(
    (seq, read): (&[u8], &RawReadRecord),
    state: AnchorState,
    ref_ctx: &LocusRefContext,
    (locus, p, _, contig): AnchorCtx<'_>,
) -> AnchorState {
    let (le, rs, _, _) = state;
    if p.junction_ref_check
        && le.is_some()
        && rs.is_some()
        && seq == read.seq.as_slice()
        && placed_clear_of_tract(&[read], locus, (p, contig))
        && reads_reference_there((seq, read), ref_ctx, p.junction_ref_max_mismatch)
    {
        return (None, None, AMBIGUOUS_BP, AMBIGUOUS_BP);
    }
    if (le.is_none() && rs.is_none())
        || !p.junction_ref_check
        || !cleanly_aligned(seq, read, (p, contig))
        || !reads_reference_there((seq, read), ref_ctx, p.junction_coord_max_mismatch)
    {
        return state;
    }
    let at = |x: u64| i64::try_from(x).unwrap_or(i64::MAX);
    let bp = |x: usize| i64::try_from(x).unwrap_or(i64::MAX);
    let slack = i64::from(locus.primary_motif_len) * bp(p.junction_refine_max_units);
    let left_at = |l| read.pos0 - i64::from(read.lead_soft_clip) + bp(l);
    let right_at = |r| read.end0 + i64::from(read.trail_soft_clip) - bp(seq.len()) + bp(r);
    // The read is the reference there, so every base past a junction is copy flank, however
    // short the anchor (a boundary anchor refined 2 bp short of the copy's junction is 18 bp).
    let named = |flank_bp: usize| flank_bp >= p.junction_coord_min_flank_bp;
    let off_l = le.is_some_and(|l| (left_at(l) - at(locus.start0)).abs() > slack && named(l));
    let off_r = rs.is_some_and(|r| {
        (right_at(r) - at(locus.end)).abs() > slack && named(seq.len().saturating_sub(r))
    });
    if off_l || off_r {
        return (None, None, AMBIGUOUS_BP, AMBIGUOUS_BP);
    }
    state
}

/// Both placed junctions of `state` refined, then checked against the reference ([`ref_check`])
/// and the read's own alignment ([`coord_check`]); each anchor's length changes by its move.
pub(crate) fn refine_junctions(
    (seq, read): (&[u8], &RawReadRecord),
    state: AnchorState,
    ref_ctx: &LocusRefContext,
    ctx: AnchorCtx<'_>,
) -> AnchorState {
    let (locus, p, _, _) = ctx;
    let (left, right) = ref_ctx.flanks(locus);
    let unit = locus.primary_motif_len as usize;
    let geom = (unit, p.junction_refine_max_units, p.min_rescue_anchor_bp);
    let (mut le, mut rs, mut l_bp, mut r_bp) = state;
    if let Some(l) = le {
        let j = refine_left_junction(seq, l, left, geom);
        (le, l_bp) = (Some(j), (l_bp + j).saturating_sub(l));
    }
    if let Some(r) = rs {
        let j = refine_right_junction(seq, r, right, geom);
        (rs, r_bp) = (Some(j), (r_bp + r).saturating_sub(j));
    }
    let shifted = ref_check((seq, read), (le, rs, l_bp, r_bp), ref_ctx, ctx);
    let (le, rs, l_bp, r_bp) = coord_check((seq, read), shifted, ref_ctx, ctx);
    if p.flank_realign.mode == FlankRealignMode::Shadow && (le, rs) != (state.0, state.1) {
        crate::phase::dbg(|| {
            let id = &locus.id;
            let key = String::from_utf8_lossy(&seq[..seq.len().min(24)]);
            format!(
                "flank_refine locus={id} key={key} from={:?} to={:?}",
                (state.0, state.1),
                (le, rs)
            )
        });
    }
    (le, rs, l_bp, r_bp)
}

#[cfg(test)]
#[path = "fragment_anchor_refine_tests.rs"]
mod tests;
