//! Local flank realigner (#53, design B stages 0-1): per-count `ln P(read | L · U^n · R)`.
//!
//! The grammar automaton (`run_base_dp` / `run_unit_viterbi`) keeps only the best path, with no
//! count dimension, so this is the smallest count-banded variant: one Viterbi over the template
//! `L · U^max` whose rows are shared by every count, plus an exact `R` tail per count. The read is
//! global (every base aligned), the template free at both ends (partial start and end), so the
//! junction is a nuisance maximised per count instead of an input. A diagonal band around the
//! anchor's junction keeps the shadow cheap.
//!
//! ponytail: single-motif loci only; multi-unit grammars need a unit-level count layer in
//! `run_unit_viterbi` (stage 2 if the census holds there too).

use std::sync::OnceLock;

use serde::{Deserialize, Serialize};

use super::fragment_anchor::ReadAnchorHit;
use super::params::ShortModelParams;
use super::types::LocusRefContext;
use crate::automaton::{LN_DEL, LN_INS, qual_emission_ln};
use crate::catalog::LocusSpec;
use crate::num::nearest_units;

/// Whether the flank realigner runs (`Shadow`: computed and logged, calls unchanged).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum FlankRealignMode {
    /// Not computed: byte-identical to builds without the realigner.
    Off,
    /// Computed for ambiguous anchors and logged under `TRL_DBG`; calls unchanged.
    Shadow,
    /// Gated enclosing reads take the realigner's best count: the short anchor's junction moves
    /// by whole units so the hard junctions imply it. Default since R53 (rw2k HG002/CHM +25/+18
    /// exact, fewer false hets; user decision 2026-11-17).
    #[default]
    On,
}

/// Flank realigner settings (`"flank_realign": {"mode": "shadow"}`).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct FlankRealignParams {
    /// `off`, `shadow` or `on` (default since R53).
    pub mode: FlankRealignMode,
    /// Counts scored on each side of the hard-junction count of an enclosing read (`6`). A best
    /// count on the band edge is unconverged and never moves a read (WS-3P).
    pub band_units: usize,
    /// Longest read scored (`1000`): the DP is O(read x band), and long reads need their own gate.
    pub max_read_bp: usize,
    /// `on`: least `ln` margin of the best count over the hard-junction count before a junction
    /// moves (`1.0`); keeps near-flat profiles (a SNP in a near-repeat flank) where they were.
    pub min_llr: f64,
    /// `on`, reference-consistency guard: length of the read cut from the reference
    /// (`L · tract · R`, `150`). If the realigner would move that read off the reference count,
    /// it miscounts the locus (an impure tract tail) and `on` moves no read there.
    pub guard_read_bp: usize,
    /// Guard: the reference read's short anchor (`20`; scored once per locus and short side).
    /// Must stay gated: `guard_anchor_bp + flank error slack < 64` (checked by `validate`).
    pub guard_anchor_bp: usize,
    /// Guard: base quality of every reference-read base (`37`; the miscount grows with the
    /// mismatch cost, and a fixed value keeps the per-locus memo independent of read order).
    pub guard_qual: u8,
    /// Least `ln` cost of a substitution (`-4.6`, a 1 % per-base variant rate). Quality alone
    /// prices a Q37 mismatch at ~9.6 nats, above an indel's 5.5, so a real interruption or
    /// flank variant in the sample was cheaper as dropped units plus insertions (WS-3P).
    pub mismatch_floor_ln: f64,
    /// Tract-end check: mismatches allowed per base between a tract end's non-unit bases and the
    /// reference flank (`0.25`; in `[0, 1)`), on top of `edge_flank_slack`.
    pub edge_flank_rate: f64,
    /// Tract-end check: mismatches always allowed there (`1`, a sequencing error or SNP).
    pub edge_flank_slack: usize,
    /// ws-46c: an enclosing read ending inside a periodic flank run beside the tract, where one
    /// more or one fewer unit fits as well with the shared flank variant, weighs both counts
    /// equally when an unambiguous read counts the other one (`true`; `genotype::run_soft`).
    pub soft_run_count: bool,
}

impl Default for FlankRealignParams {
    fn default() -> Self {
        Self {
            mode: FlankRealignMode::On,
            band_units: 6,
            max_read_bp: 1_000,
            min_llr: 1.0,
            guard_read_bp: 150,
            guard_anchor_bp: 20,
            guard_qual: 37,
            mismatch_floor_ln: -4.6,
            edge_flank_rate: 0.25,
            edge_flank_slack: 1,
            soft_run_count: true,
        }
    }
}

impl FlankRealignParams {
    /// Config rules: the guard's reference read must itself be a gated (short-anchor) read, the
    /// substitution floor is a log-probability and the tract-end mismatch rate a fraction.
    pub(crate) fn rules(&self, flank_max_err: f64) -> [(&'static str, bool); 3] {
        let probe = super::fragment_anchor::FLANK_PROBE_BP;
        [
            (
                "flank_realign.guard_anchor_bp + flank error slack < 64",
                self.guard_anchor_bp + slack(flank_max_err, probe) < probe,
            ),
            (
                "flank_realign.mismatch_floor_ln <= 0",
                self.mismatch_floor_ln <= 0.0,
            ),
            (
                "0 <= flank_realign.edge_flank_rate < 1",
                (0.0..1.0).contains(&self.edge_flank_rate),
            ),
        ]
    }
}

/// Junction error allowance of a `probe_bp` flank probe.
fn slack(flank_max_err: f64, probe_bp: usize) -> usize {
    let probe = f64::from(u32::try_from(probe_bp).unwrap_or(u32::MAX));
    usize::try_from(crate::num::f64_to_u32_clamped(
        (flank_max_err * probe).ceil(),
    ))
    .unwrap_or(0)
}

/// Diagonal band: forward row `t` (template bases of `L · U^n` consumed) is scored at read
/// columns within `half` of `t + shift`; backward tail row `r` within `half` of `r + tail_shift`
/// (`None`: unbanded tail).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Band {
    pub(crate) shift: isize,
    pub(crate) tail_shift: Option<isize>,
    pub(crate) half: usize,
}

/// Read bases and their per-base `(ln_match, ln_mismatch)`.
type Read<'a> = (&'a [u8], &'a [(f64, f64)]);

/// Read columns `lo..=hi` of a row centred on `center`.
fn cols(center: isize, half: usize, m: usize) -> (usize, usize) {
    let h = isize::try_from(half).unwrap_or(isize::MAX >> 2);
    let lo = usize::try_from(center.saturating_sub(h)).unwrap_or(0);
    let hi = usize::try_from(center.saturating_add(h)).unwrap_or(0);
    (lo, hi.min(m))
}

/// One template row: `cur[j]` = best score with `j` read bases aligned through template base `b`.
/// `cur[0] = 0` lets the read start at any template position (partial start).
fn step_row(
    prev: &[f64],
    cur: &mut Vec<f64>,
    b: u8,
    (read, emis): Read<'_>,
    (lo, hi): (usize, usize),
) {
    cur.clear();
    cur.resize(prev.len(), f64::NEG_INFINITY);
    cur[0] = 0.0;
    for j in lo.max(1)..=hi {
        let (ln_m, ln_x) = emis[j - 1];
        let diag = prev[j - 1]
            + if read[j - 1] == b && b != b'N' {
                ln_m
            } else {
                ln_x
            };
        cur[j] = diag.max(prev[j] + LN_DEL).max(cur[j - 1] + LN_INS);
    }
}

/// Backward DP over `tail`: `back[j]` = best score of `read[j..]` entering `tail` at its first
/// base and ending anywhere in it (partial end), plus the best read that starts inside `tail`.
/// Every path into `tail` crosses its first row once, so `max_j row_n[j] + back[j]` is exact.
fn tail_scores(tail: &[u8], (read, emis): Read<'_>, band: Band) -> (Vec<f64>, f64) {
    let m = read.len();
    let mut next: Vec<f64> = (0..=m)
        .map(|j| LN_INS * f64::from(u32::try_from(m - j).unwrap_or(u32::MAX)))
        .collect();
    let mut cur = vec![f64::NEG_INFINITY; m + 1];
    let mut start_inside = next[0];
    for (r, &b) in tail.iter().enumerate().rev() {
        let (lo, hi) = band
            .tail_shift
            .map_or((0, m), |s| cols(s.saturating_add_unsigned(r), band.half, m));
        cur.fill(f64::NEG_INFINITY);
        cur[m] = 0.0;
        for j in (lo..(hi + 1).min(m)).rev() {
            let (ln_m, ln_x) = emis[j];
            let diag = next[j + 1]
                + if read[j] == b && b != b'N' {
                    ln_m
                } else {
                    ln_x
                };
            cur[j] = diag.max(next[j] + LN_DEL).max(cur[j + 1] + LN_INS);
        }
        std::mem::swap(&mut next, &mut cur);
        start_inside = start_inside.max(next[0]);
    }
    (next, start_inside)
}

/// `ln P(read | L · U^n · R)` for `n` in `counts.0..=counts.1`: the read is global, the template
/// free at both ends (the read may start in `L` or the repeat and end in the repeat or `R`).
pub(crate) fn count_profile(
    (read, qual): (&[u8], &[u8]),
    (left, unit, right): (&[u8], &[u8], &[u8]),
    (lo_n, hi_n): (usize, usize),
    (band, floor): (Band, f64),
) -> Vec<f64> {
    debug_assert_eq!(qual.len(), read.len(), "one quality per read base");
    let emis: Vec<(f64, f64)> = (0..read.len())
        .map(|j| {
            let (m, x) = qual_emission_ln(qual[j]);
            (m, x.max(floor))
        })
        .collect();
    let rd = (read, &emis[..]);
    let m = read.len();
    let mut row: Vec<f64> = (0..=m)
        .map(|j| LN_INS * f64::from(u32::try_from(j).unwrap_or(u32::MAX)))
        .collect();
    let mut cur = Vec::with_capacity(m + 1);
    let mut prefix_end = row[m];
    let (back, start_inside) = tail_scores(right, rd, band);
    let mut out = Vec::with_capacity(hi_n.saturating_sub(lo_n) + 1);
    let mut t = 0_usize;
    for n in 0..=hi_n {
        for &b in if n == 0 { left } else { unit } {
            t += 1;
            let span = cols(band.shift.saturating_add_unsigned(t), band.half, m);
            step_row(&row, &mut cur, b, rd, span);
            std::mem::swap(&mut row, &mut cur);
            prefix_end = prefix_end.max(row[m]);
        }
        if n >= lo_n {
            let through = row
                .iter()
                .zip(&back)
                .map(|(a, b)| a + b)
                .fold(start_inside, f64::max);
            out.push(prefix_end.max(through));
        }
    }
    out
}

/// The lowest count with the maximal likelihood.
pub(crate) fn best_count(profile: &[f64]) -> Option<usize> {
    let mut best: Option<(usize, f64)> = None;
    for (n, &v) in profile.iter().enumerate() {
        if best.is_none_or(|(_, bv)| v > bv) {
            best = Some((n, v));
        }
    }
    best.map(|(n, _)| n)
}

/// One shadow-scored read: first scored count, its profile, and the hard-junction count.
pub(crate) struct ShadowProfile {
    pub(crate) lo_n: usize,
    pub(crate) profile: Vec<f64>,
    pub(crate) cur: Option<usize>,
}

/// Read and template turned so the read is left-anchored (a right-only read is reversed, as is
/// its template: alignment scores are invariant under reversing both).
fn left_anchored(hit: &ReadAnchorHit, flanks: (&[u8], &[u8]), unit: &[u8]) -> Option<[Vec<u8>; 5]> {
    let rev = |s: &[u8]| s.iter().rev().copied().collect::<Vec<u8>>();
    let (seq, qual) = (&hit.seq_plus, &hit.qual_plus);
    match (hit.left_end, hit.right_start) {
        (Some(_), _) => Some([
            seq.clone(),
            qual.clone(),
            flanks.0.to_vec(),
            unit.to_vec(),
            flanks.1.to_vec(),
        ]),
        (None, Some(_)) => Some([rev(seq), rev(qual), rev(flanks.1), rev(unit), rev(flanks.0)]),
        (None, None) => None,
    }
}

/// Trailing partial-unit suffix of the reference tract (`0 < r < u`) when `hit` is enclosing
/// and its hard-junction tract has the same remainder `(rs - le) % u == ref_len % u` (protects
/// polymorphic partial-end deletions like `68/71 bp`) and the reference tract ends with that
/// prefix of `unit`. Empty otherwise (zero change on whole-unit loci).
fn partial_suffix<'a>(
    hit: &ReadAnchorHit,
    locus: &LocusSpec,
    ref_ctx: &'a LocusRefContext,
    unit: &[u8],
) -> &'a [u8] {
    let u = unit.len();
    let (Some(le), Some(rs)) = (hit.left_end, hit.right_start) else {
        return &[];
    };
    let (left, right) = ref_ctx.flanks(locus);
    let tract = &ref_ctx.ref_window[left.len()..ref_ctx.ref_window.len() - right.len()];
    let r = tract.len().checked_rem(u).unwrap_or(0);
    if r == 0 || rs.saturating_sub(le) % u != r {
        return &[];
    }
    let suffix = &tract[tract.len() - r..];
    if suffix == &unit[..r] { suffix } else { &[] }
}

/// Scores `hit` in a band of `band_units` counts around its hard-junction count (enclosing) or
/// up to the censoring count (one anchor), with flank windows covering the whole read;
/// substitutions cost at least `floor`.
#[cfg_attr(not(test), expect(dead_code, reason = "used by unit tests"))]
pub(crate) fn shadow_profile(
    hit: &ReadAnchorHit,
    flanks: (&[u8], &[u8]),
    unit: &[u8],
    params: (usize, usize, f64),
) -> Option<ShadowProfile> {
    shadow_profile_with_suffix(hit, flanks, unit, &[], params)
}

/// [`shadow_profile`] over `L · U^n · suffix · R` (identical to `L · U^n · R` when `suffix` is
/// empty; when non-empty, `lo_n` and `cur` remain in `nearest_units` count space).
fn shadow_profile_with_suffix(
    hit: &ReadAnchorHit,
    flanks: (&[u8], &[u8]),
    unit: &[u8],
    suffix: &[u8],
    (band_units, slack, floor): (usize, usize, f64),
) -> Option<ShadowProfile> {
    let [seq, qual, left, unit, right] = left_anchored(hit, flanks, unit)?;
    let (m, u, r) = (seq.len(), unit.len(), suffix.len());
    let le = hit
        .left_end
        .unwrap_or_else(|| m - hit.right_start.unwrap_or(m));
    let rs = hit.left_end.and(hit.right_start);
    let to_i = |x: usize| i64::try_from(x).ok();
    let cur = rs
        .and_then(|rs| Some(nearest_units(to_i(rs.saturating_sub(le))?, to_i(u)?)))
        .and_then(|c| usize::try_from(c).ok());
    let round_up = usize::from(2 * r > u);
    let (lo_c, hi_c) = cur.map_or((round_up, (m - le).div_ceil(u) + 1), |c| {
        (c.saturating_sub(band_units).max(round_up), c + band_units)
    });
    let half = u * band_units + slack;
    let k_l = (le + half).min(left.len());
    let k_r = (m - rs.unwrap_or(le) + half).min(right.len());
    let band = Band {
        shift: isize::try_from(le).ok()? - isize::try_from(k_l).ok()?,
        tail_shift: rs.and_then(|pos| isize::try_from(pos.saturating_sub(r)).ok()),
        half,
    };
    let tail_buf: Vec<u8>;
    let right_tpl = if r == 0 {
        &right[..k_r]
    } else {
        tail_buf = [suffix, &right[..k_r]].concat();
        &tail_buf
    };
    let tpl = (&left[left.len() - k_l..], &unit[..], right_tpl);
    let profile = count_profile(
        (&seq, &qual),
        tpl,
        (lo_c - round_up, hi_c.saturating_sub(round_up)),
        (band, floor),
    );
    Some(ShadowProfile {
        lo_n: lo_c,
        profile,
        cur,
    })
}

/// Scores a read whose placed anchor is shorter than a full `probe_bp` probe less its error
/// allowance (a rescue, terminal or refined junction), or whose anchors leave a tract shorter
/// than the reference's: a full probe slides into a tract its flank resembles, its overhang past
/// the read end costing more than the slide's mismatches (`HG002` `chr2:215980865` `AGGGC`, a
/// reference read 4 units counted 1). Single-motif loci and reads within `max_read_bp` only;
/// `None` for every other read.
fn gated_profile(
    hit: &ReadAnchorHit,
    (locus, p): (&LocusSpec, &ShortModelParams),
    ref_ctx: &LocusRefContext,
    probe_bp: usize,
) -> Option<ShadowProfile> {
    let slack = slack(p.flank_max_err, probe_bp);
    let tract = (hit.left_end.zip(hit.right_start)).map(|(le, rs)| rs.saturating_sub(le));
    let contracted = tract.is_some_and(|t| u64::try_from(t).is_ok_and(|t| t < locus.ref_len_bp()));
    let gated = contracted || short_anchor(hit, p, probe_bp);
    let [unit] = &locus.motifs_ref_oriented[..] else {
        return None;
    };
    let fr = p.flank_realign;
    let lens_ok = hit.qual_plus.len() == hit.seq_plus.len() && hit.seq_plus.len() <= fr.max_read_bp;
    if !gated || unit.is_empty() || !lens_ok {
        return None;
    }
    let bands = (fr.band_units, slack, fr.mismatch_floor_ln);
    let suffix = partial_suffix(hit, locus, ref_ctx, unit);
    shadow_profile_with_suffix(hit, ref_ctx.flanks(locus), unit, suffix, bands)
}

/// Whether a placed anchor of `hit` is shorter than a full `probe_bp` probe less its error
/// allowance (a rescue, terminal or refined junction).
fn short_anchor(hit: &ReadAnchorHit, p: &ShortModelParams, probe_bp: usize) -> bool {
    let slack = slack(p.flank_max_err, probe_bp);
    let short = |pos: Option<usize>, bp: usize| pos.is_some() && bp + slack < probe_bp;
    short(hit.left_end, hit.left_anchor_bp) || short(hit.right_start, hit.right_anchor_bp)
}

/// `(hard-junction count, best count)` when the best count of `sp` beats the hard-junction count
/// by `min_llr`; `None` when `on` keeps the read, or the best count is a band edge (not count 0):
/// the profile may still rise beyond it, so that count is an artefact of the band.
fn proposed_move(sp: &ShadowProfile, min_llr: f64) -> Option<(usize, usize)> {
    let (cur, bi) = (sp.cur?, best_count(&sp.profile)?);
    // `best_count` takes the lowest of tied counts: a flat top reaching the last slot is an edge.
    let flat_to_edge = sp.profile.last().is_some_and(|&v| v >= sp.profile[bi]);
    if (bi == 0 && sp.lo_n > 0) || flat_to_edge {
        return None;
    }
    let (best, at_cur) = (sp.lo_n + bi, *sp.profile.get(cur.checked_sub(sp.lo_n)?)?);
    (best != cur && sp.profile[bi] - at_cur >= min_llr).then_some((cur, best))
}

/// Reference-consistency guard: whether an error-free read cut from the reference
/// (`guard_anchor_bp` of flank on the `left_short` side, `guard_read_bp` long, every base at
/// `guard_qual`) would itself be moved off the reference count, i.e. the realigner miscounts this
/// locus. Fail-safe: a reference read that cannot be built or scored blocks every move.
fn ref_read_moves(
    ctx: (&LocusSpec, &ShortModelParams),
    ref_ctx: &LocusRefContext,
    probe_bp: usize,
    left_short: bool,
) -> bool {
    let (left, right) = ref_ctx.flanks(ctx.0);
    let w = &ref_ctx.ref_window;
    let tract = &w[left.len()..w.len() - right.len()];
    let fr = ctx.1.flank_realign;
    let short = fr.guard_anchor_bp;
    let long = fr
        .guard_read_bp
        .saturating_sub(tract.len() + short)
        .max(short);
    let (a_l, a_r) = if left_short {
        (short, long)
    } else {
        (long, short)
    };
    if a_l > left.len() || a_r > right.len() {
        return true;
    }
    let seq = [&left[left.len() - a_l..], tract, &right[..a_r]].concat();
    let hit = ReadAnchorHit {
        qual_plus: vec![fr.guard_qual; seq.len()],
        seq_plus: seq,
        left_end: Some(a_l),
        right_start: Some(a_l + tract.len()),
        left_anchor_bp: a_l,
        right_anchor_bp: a_r,
        reverse: false,
        ambiguous_end: false,
    };
    gated_profile(&hit, ctx, ref_ctx, probe_bp)
        .is_none_or(|sp| proposed_move(&sp, fr.min_llr).is_some())
}

/// Whether the tract's end (`at_start`: its start) is a whole repeat unit (any rotation) after
/// `k >= 0` bases that are reference flank (`tol`: up to `slack + rate * k` mismatches), for some
/// `k`.
/// The realigner resolves repeat / flank boundaries; a non-motif, non-flank stretch there is a
/// sample-only insertion (WS-3P) that `L · U^n · R` would absorb as repeat units.
/// ponytail: 1-3 bp insertions slip through (the slack absorbs them), and a longer one does when
/// it happens to resemble the flank; a local re-alignment of the junk would catch them.
fn edge_is_flank(
    tract: &[u8],
    unit: &[u8],
    flank: &[u8],
    at_start: bool,
    (rate, slack): (f64, usize),
) -> bool {
    let n = |x: usize| f64::from(u32::try_from(x).unwrap_or(u32::MAX));
    let (m, u) = (tract.len(), unit.len());
    let rot = unit.repeat(2);
    let is_unit = |e: &[u8]| rot.windows(u).any(|w| w == e);
    (0..=m.saturating_sub(u)).any(|k| {
        let (at, junk, refs) = if at_start {
            (k, &tract[..k], flank.get(flank.len().wrapping_sub(k)..))
        } else {
            (m - k - u, &tract[m - k..], flank.get(..k))
        };
        let mm = |r: &[u8]| junk.iter().zip(r).filter(|(a, b)| a != b).count();
        let near_flank = |r: &[u8]| n(mm(r)) <= n(slack) + rate * n(k);
        is_unit(&tract[at..at + u]) && refs.is_some_and(near_flank)
    })
}

/// [`edge_is_flank`] at both ends of the read's hard-junction tract.
/// ponytail: safe-side limits. A tract shorter than one unit never moves (a hard count of 0
/// cannot grow), and a catalog tract whose reference end has >= 2 non-unit bases fails the check
/// for every read, so no read moves at that locus.
fn tract_edges_are_flank(
    hit: &ReadAnchorHit,
    locus: &LocusSpec,
    ref_ctx: &LocusRefContext,
    (le, rs): (usize, usize),
    tol: (f64, usize),
) -> bool {
    let (Some(unit), Some(tract)) = (locus.motifs_ref_oriented.first(), hit.seq_plus.get(le..rs))
    else {
        return false;
    };
    let (left, right) = ref_ctx.flanks(locus);
    !unit.is_empty()
        && tract.len() >= unit.len()
        && edge_is_flank(tract, unit, left, true, tol)
        && edge_is_flank(tract, unit, right, false, tol)
}

/// Which side to move (`true` = left): the shorter anchor, or on an equal-anchor tie the side
/// whose moved junction improves flank mismatches more (tie: the side with more current errors).
fn pick_move_left(
    hit: &ReadAnchorHit,
    (le, rs, grow, d): (usize, usize, bool, usize),
    (left, right): (&[u8], &[u8]),
    probe_bp: usize,
) -> bool {
    if hit.left_anchor_bp != hit.right_anchor_bp {
        return hit.left_anchor_bp < hit.right_anchor_bp;
    }
    let seq = &hit.seq_plus;
    let l_err = |j: usize| {
        let k = j.min(probe_bp).min(left.len());
        super::fragment_anchor::hamming_mismatches(&seq[j - k..j], &left[left.len() - k..])
    };
    let r_err = |j: usize| {
        let k = (seq.len() - j).min(probe_bp).min(right.len());
        super::fragment_anchor::hamming_mismatches(&seq[j..j + k], &right[..k])
    };
    let jl = if grow {
        le.checked_sub(d)
    } else {
        Some(le + d)
    }
    .filter(|&j| j <= rs);
    let jr = if grow {
        Some(rs + d)
    } else {
        rs.checked_sub(d)
    }
    .filter(|&j| j >= le && j <= seq.len());
    match (jl, jr) {
        (Some(_), None) => true,
        (None, _) => false,
        (Some(jl), Some(jr)) => {
            let (cl, cr) = (l_err(le), r_err(rs));
            let dl =
                isize::try_from(l_err(jl)).unwrap_or(isize::MAX) - isize::try_from(cl).unwrap_or(0);
            let dr =
                isize::try_from(r_err(jr)).unwrap_or(isize::MAX) - isize::try_from(cr).unwrap_or(0);
            dl < dr || (dl == dr && cl > cr)
        }
    }
}

/// Stage 2 (`on`): an enclosing gated read whose best count beats its hard-junction count by
/// `min_llr` gets its shorter anchor's junction moved by whole units to imply the best count,
/// unless the reference-consistency guard trips (`guard`: per locus, indexed by the short side).
/// ponytail: argmax, enclosing reads only; a soft count distribution into the rates is the next step.
pub(crate) fn realign_hit(
    hit: &mut ReadAnchorHit,
    ctx: (&LocusSpec, &ShortModelParams),
    ref_ctx: &LocusRefContext,
    probe_bp: usize,
    guard: &[OnceLock<bool>; 2],
) {
    let (Some(le), Some(rs)) = (hit.left_end, hit.right_start) else {
        return;
    };
    // Skip banded Viterbi when the cached guard already tripped or the tract edges are not flank.
    let blocked = if hit.left_anchor_bp == hit.right_anchor_bp {
        guard[0].get() == Some(&true) && guard[1].get() == Some(&true)
    } else {
        guard[usize::from(hit.left_anchor_bp < hit.right_anchor_bp)].get() == Some(&true)
    };
    let fr = ctx.1.flank_realign;
    let tol = (fr.edge_flank_rate, fr.edge_flank_slack);
    if blocked || !tract_edges_are_flank(hit, ctx.0, ref_ctx, (le, rs), tol) {
        return;
    }
    let sp = gated_profile(hit, ctx, ref_ctx, probe_bp);
    let Some((cur, best)) = sp.and_then(|sp| proposed_move(&sp, fr.min_llr)) else {
        return;
    };
    let u = ctx.0.motifs_ref_oriented.first().map_or(1, Vec::len);
    let ref_u = i64::try_from(ctx.0.ref_len_bp())
        .ok()
        .zip(i64::try_from(u).ok())
        .and_then(|(bp, u)| usize::try_from(nearest_units(bp, u)).ok());
    let past_ref = ref_u.is_some_and(|ru| best > ru);
    if past_ref && !short_anchor(hit, ctx.1, probe_bp) {
        return;
    }
    let (grow, d) = (best > cur, best.abs_diff(cur) * u);
    let left_short = pick_move_left(hit, (le, rs, grow, d), ref_ctx.flanks(ctx.0), probe_bp);
    let cell = &guard[usize::from(left_short)];
    if *cell.get_or_init(|| ref_read_moves(ctx, ref_ctx, probe_bp, left_short)) {
        let id = &ctx.0.id;
        crate::phase::dbg(|| format!("flank_realign guard locus={id} cur={cur} best={best}"));
        return;
    }
    crate::phase::dbg(|| {
        format!(
            "flank_realign move locus={} cur={cur} best={best}",
            ctx.0.id
        )
    });
    let (j0, range) = if left_short {
        (le, 0..=rs)
    } else {
        (rs, le..=hit.seq_plus.len())
    };
    let moved = if grow == left_short {
        j0.checked_sub(d)
    } else {
        Some(j0 + d)
    };
    let Some(j) = moved.filter(|j| range.contains(j)) else {
        return;
    };
    let (pos, bp) = if left_short {
        (&mut hit.left_end, &mut hit.left_anchor_bp)
    } else {
        (&mut hit.right_start, &mut hit.right_anchor_bp)
    };
    *pos = Some(j);
    *bp = if grow { bp.saturating_sub(d) } else { *bp + d };
}

/// Stage-1 shadow: logs a gated read's best count beside the count its hard junctions imply
/// (see [`gated_profile`]); the hit is kept.
pub(crate) fn shadow_read(
    hit: &ReadAnchorHit,
    ctx: (&LocusSpec, &ShortModelParams),
    ref_ctx: &LocusRefContext,
    probe_bp: usize,
) {
    if !crate::phase::dbg_enabled() {
        return;
    }
    let Some(sp) = gated_profile(hit, ctx, ref_ctx, probe_bp) else {
        return;
    };
    let Some(bi) = best_count(&sp.profile) else {
        return;
    };
    let locus = ctx.0;
    crate::phase::dbg(|| {
        let at = |n: usize| n.checked_sub(sp.lo_n).and_then(|i| sp.profile.get(i));
        let llr = sp.cur.and_then(at).map_or(f64::NAN, |v| sp.profile[bi] - v);
        let edge = sp.profile.last().is_some_and(|&v| v >= sp.profile[bi]);
        let key = String::from_utf8_lossy(&hit.seq_plus[..hit.seq_plus.len().min(24)]);
        format!(
            "flank_realign locus={} key={key} le={:?} rs={:?} lbp={} rbp={} cur={:?} best={} llr={llr:.3} flat={edge}",
            locus.id,
            hit.left_end,
            hit.right_start,
            hit.left_anchor_bp,
            hit.right_anchor_bp,
            sp.cur,
            sp.lo_n + bi
        )
    });
}

#[cfg(test)]
#[path = "flank_realign_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "half_unit_tie_tests.rs"]
mod half_unit_tie_tests;

#[cfg(test)]
#[path = "flank_realign_partial_tests.rs"]
mod partial_tests;
