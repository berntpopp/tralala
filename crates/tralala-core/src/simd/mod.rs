//! Myers bit-parallel 64-bit alignment and flank anchor localization.

use std::cell::RefCell;

use crate::error::CoreError;
use crate::num::{f64_to_u32_clamped, usize_to_f64};
use crate::seq::{base_to_2bit, iupac_mask};

thread_local! {
    /// Reusable per-thread cost buffers for [`locate_flank_anchors_phased`] (overwritten in full
    /// on every call, so outputs remain thread-count invariant and bit-deterministic).
    static MYERS_COST_SCRATCH: RefCell<(Vec<u8>, Vec<u8>)> =
        const { RefCell::new((Vec::new(), Vec::new())) };
}

/// Best alignment match of a flank probe against a target sequence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MyersHit {
    /// 0-based inclusive end index on `text` (`text[start_pos..=end_pos]`).
    pub end_pos: usize,
    /// 0-based inclusive start index on `text`.
    pub start_pos: usize,
    /// Levenshtein edit distance of `pattern` against `text[start_pos..=end_pos]`.
    pub cost: u32,
}

impl MyersHit {
    /// Exclusive end position (`end_pos + 1`) for half-open Rust slicing.
    #[inline]
    #[must_use]
    pub const fn end_exclusive(&self) -> usize {
        self.end_pos + 1
    }

    /// Half-open byte range `start_pos .. end_pos + 1` on `text`.
    #[inline]
    #[must_use]
    pub const fn range(&self) -> std::ops::Range<usize> {
        self.start_pos..(self.end_pos + 1)
    }
}

/// Localized 5' and 3' flank probe anchors around a tandem repeat tract on a read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FlankAnchors {
    /// 5' flank suffix probe hit, if within `max_err_rate`.
    pub left: Option<MyersHit>,
    /// 3' flank prefix probe hit, if within `max_err_rate`.
    pub right: Option<MyersHit>,
    /// Exclusive end of `left_probe` (= inclusive start of repeat slice).
    pub left_end: Option<usize>,
    /// Inclusive start of `right_probe` (= exclusive end of repeat slice).
    pub right_start: Option<usize>,
}

impl FlankAnchors {
    const EMPTY: Self = Self {
        left: None,
        right: None,
        left_end: None,
        right_start: None,
    };

    /// Returns `(left_end, right_start)` when both flanks anchored with `left_end <= right_start`.
    #[inline]
    #[must_use]
    pub const fn repeat_range(&self) -> Option<(usize, usize)> {
        match (self.left_end, self.right_start) {
            (Some(l), Some(r)) if l <= r => Some((l, r)),
            _ => None,
        }
    }

    /// Extracts `&read[left_end..right_start]` when both flanks anchored cleanly.
    #[inline]
    #[must_use]
    pub fn repeat_slice<'a>(&self, read: &'a [u8]) -> Option<&'a [u8]> {
        let (l, r) = self.repeat_range()?;
        read.get(l..r)
    }
}

fn build_peq64_dir(pattern: &[u8], reverse: bool) -> Result<[u64; 4], CoreError> {
    let m = pattern.len();
    if m == 0 || m > 64 {
        return Err(CoreError::InvalidSequence(format!(
            "myers64 pattern length must be in 1..=64, got {m}"
        )));
    }
    let mut peq = [0_u64; 4];
    for (idx, &b) in pattern.iter().enumerate() {
        let mask = iupac_mask(b);
        if mask == 0 {
            return Err(CoreError::InvalidSequence(format!(
                "invalid IUPAC byte {:?} in Myers pattern",
                char::from(b)
            )));
        }
        let pos = if reverse { m - 1 - idx } else { idx };
        let bit = 1_u64 << pos;
        for (code, slot) in peq.iter_mut().enumerate() {
            if (mask & (1_u8 << code)) != 0 {
                *slot |= bit;
            }
        }
    }
    Ok(peq)
}

/// Builds the 4-base (`A, C, G, T`) 64-bit equality mask table for an IUPAC `pattern` (`1..=64 bp`).
pub fn build_peq64(pattern: &[u8]) -> Result<[u64; 4], CoreError> {
    build_peq64_dir(pattern, false)
}

/// Advances one single-word Myers column (`global_carry = 0` semi-global, `1` global).
#[inline]
pub(crate) fn step_myers64(
    eq: u64,
    pv: &mut u64,
    mv: &mut u64,
    shift: u32,
    global_carry: u64,
) -> i32 {
    let xv = eq | *mv;
    let xh = (((eq & *pv).wrapping_add(*pv)) ^ *pv) | eq;
    let ph_raw = *mv | !(xh | *pv);
    let mh_raw = *pv & xh;
    let delta = (((ph_raw >> shift) & 1) as i32) - (((mh_raw >> shift) & 1) as i32);
    let ph = (ph_raw << 1) | global_carry;
    let mh = mh_raw << 1;
    *pv = mh | !(xv | ph);
    *mv = ph & xv;
    delta
}

/// Computes semi-global edit distance of `pattern` (`1..=64 bp`, IUPAC allowed) ending at each `text[j]`.
pub fn myers64_end_costs(
    pattern: &[u8],
    text: &[u8],
    out_costs: &mut [u8],
) -> Result<(), CoreError> {
    let peq = build_peq64(pattern)?;
    #[expect(
        clippy::cast_possible_truncation,
        reason = "build_peq64 validated 1 <= pattern.len() <= 64"
    )]
    let pat_len = pattern.len() as u8;
    myers64_end_costs_with_peq(&peq, pat_len, text, out_costs)
}

/// Computes semi-global edit distance ending at each `text[j]` using a precomputed `peq`.
pub fn myers64_end_costs_with_peq(
    peq: &[u64; 4],
    pat_len: u8,
    text: &[u8],
    out_costs: &mut [u8],
) -> Result<(), CoreError> {
    if pat_len == 0 || pat_len > 64 {
        return Err(CoreError::InvalidSequence(format!(
            "myers64 pat_len must be in 1..=64, got {pat_len}"
        )));
    }
    if out_costs.len() < text.len() {
        return Err(CoreError::BufferTooSmall {
            expected: text.len(),
            actual: out_costs.len(),
        });
    }
    let shift = u32::from(pat_len - 1);
    let mut pv = u64::MAX;
    let mut mv = 0_u64;
    let mut score = i32::from(pat_len);

    for (dst, &tb) in out_costs.iter_mut().zip(text) {
        let eq = base_to_2bit(tb).map_or(0, |c| peq[c as usize]);
        score += step_myers64(eq, &mut pv, &mut mv, shift, 0);
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "0 <= score <= pat_len <= 64"
        )]
        {
            *dst = score as u8;
        }
    }
    Ok(())
}

fn end_costs_probe64_into(probe: &[u8], read: &[u8], reverse: bool, out: &mut Vec<u8>) -> bool {
    if read.is_empty() {
        return false;
    }
    let Ok(peq) = build_peq64_dir(probe, reverse) else {
        return false;
    };
    #[expect(
        clippy::cast_possible_truncation,
        reason = "build_peq64_dir validated 1 <= probe.len() <= 64"
    )]
    let pat_len = probe.len() as u8;
    let shift = u32::from(pat_len - 1);
    let mut pv = u64::MAX;
    let mut mv = 0_u64;
    let mut score = i32::from(pat_len);
    out.resize(read.len(), 0);

    if reverse {
        for (dst, &tb) in out.iter_mut().rev().zip(read.iter().rev()) {
            let eq = base_to_2bit(tb).map_or(0, |c| peq[c as usize]);
            score += step_myers64(eq, &mut pv, &mut mv, shift, 0);
            #[expect(
                clippy::cast_possible_truncation,
                clippy::cast_sign_loss,
                reason = "0 <= score <= pat_len <= 64"
            )]
            {
                *dst = score as u8;
            }
        }
    } else if myers64_end_costs_with_peq(&peq, pat_len, read, out).is_err() {
        return false;
    }
    true
}

fn traceback_span64(
    peq: &[u64; 4],
    pat_len: u8,
    bytes: impl Iterator<Item = u8>,
    target_cost: u32,
) -> usize {
    let m = usize::from(pat_len);
    let shift = u32::from(pat_len - 1);
    let mut pv = u64::MAX;
    let mut mv = 0_u64;
    let mut score = i32::from(pat_len);
    let mut best_span = 1_usize;
    let mut best_diff = usize::MAX;

    for (step, tb) in bytes.take(m + (target_cost as usize)).enumerate() {
        let eq = base_to_2bit(tb).map_or(0, |c| peq[c as usize]);
        score += step_myers64(eq, &mut pv, &mut mv, shift, 1);
        #[expect(clippy::cast_sign_loss, reason = "edit distance score >= 0")]
        if (score as u32) == target_cost {
            let span = step + 1;
            let diff = span.abs_diff(m);
            if diff < best_diff {
                best_diff = diff;
                best_span = span;
            }
        }
    }
    best_span
}

fn traceback_hit_ending_at(probe: &[u8], read: &[u8], end_pos: usize, cost: u32) -> MyersHit {
    #[expect(clippy::cast_possible_truncation, reason = "probe.len() <= 64")]
    let pat_len = probe.len() as u8;
    let span = build_peq64_dir(probe, true).map_or(1, |rev_peq| {
        traceback_span64(
            &rev_peq,
            pat_len,
            read[..=end_pos].iter().rev().copied(),
            cost,
        )
    });
    MyersHit {
        end_pos,
        start_pos: end_pos + 1 - span,
        cost,
    }
}

fn traceback_hit_starting_at(probe: &[u8], read: &[u8], start_pos: usize, cost: u32) -> MyersHit {
    #[expect(clippy::cast_possible_truncation, reason = "probe.len() <= 64")]
    let pat_len = probe.len() as u8;
    let span = build_peq64_dir(probe, false).map_or(1, |peq| {
        traceback_span64(&peq, pat_len, read[start_pos..].iter().copied(), cost)
    });
    MyersHit {
        end_pos: start_pos + span - 1,
        start_pos,
        cost,
    }
}

fn best_ordered_pair(
    left_costs: &[u8],
    right_start_costs: &[u8],
    max_left: u32,
    max_right: u32,
) -> Option<(usize, u32, usize, u32)> {
    let n = left_costs.len();
    let mut pref_best_j: Option<(usize, u32)> = None;
    let mut best_pair: Option<(usize, u32, usize, u32)> = None;

    for i in 1..n {
        let lc = u32::from(left_costs[i - 1]);
        if lc <= max_left && pref_best_j.is_none_or(|(_, prev_c)| lc < prev_c) {
            pref_best_j = Some((i - 1, lc));
        }
        let rc = u32::from(right_start_costs[i]);
        if rc <= max_right
            && let Some((j, best_lc)) = pref_best_j
        {
            let total = best_lc + rc;
            if best_pair.is_none_or(|(_, c1, _, c2)| total < c1 + c2) {
                best_pair = Some((j, best_lc, i, rc));
            }
        }
    }
    best_pair
}

/// The positions from `from` on whose end cost stays `c`.
fn tied_run(costs: &[u8], from: usize, c: u32) -> impl Iterator<Item = usize> + '_ {
    (from..costs.len()).take_while(move |&k| u32::from(costs[k]) == c)
}

/// Among the junction pairs tied with `(j, c_l, i, c_r)`, the one whose tract keeps the reference
/// tract's `(length, period)` phase, then the one closest to its length, else `(j, i)`: the flank
/// edits cost the same, so the pair that changes the tract least is the parsimonious one. A flank
/// SNV that makes the first flank base the next motif base (#105, `(AT)8|T>A`) ties the
/// substitution with a junction indel moving a tract base into the flank: the leftmost tie sized
/// one haplotype a base short. A flank indel inside a periodic flank stretch also fits as
/// substitutions a whole unit into the tract (`chr20:23073559` `AGT>A` beside `(GT)15`): a
/// gapless-fit preference read that haplotype a unit short.
fn tied_pair_in_phase(
    (lc, rc): (&[u8], &[u8]),
    (j, c_l, i, c_r): (usize, u32, usize, u32),
    (ref_len, period): (usize, usize),
) -> (usize, usize) {
    let p = period.max(1);
    let mut best = ((true, usize::MAX), (j, i));
    for ri in tied_run(rc, i, c_r) {
        for lj in tied_run(lc, j, c_l).take_while(|&lj| lj < ri) {
            let delta = (ri - lj - 1).abs_diff(ref_len);
            let key = (delta % p != 0, delta);
            if key < best.0 {
                best = (key, (lj, ri));
                if delta == 0 {
                    return best.1;
                }
            }
        }
    }
    best.1
}

/// Locates `left_probe` (5' flank suffix, `1..=64 bp`) and `right_probe` (3' flank prefix, `1..=64 bp`) on `read`.
#[must_use]
pub fn locate_flank_anchors(
    read: &[u8],
    left_probe: &[u8],
    right_probe: &[u8],
    max_err_rate: f64,
) -> FlankAnchors {
    locate_flank_anchors_phased(read, (left_probe, right_probe), max_err_rate, None)
}

fn locate_flank_anchors_with_bufs(
    read: &[u8],
    (left_probe, right_probe): (&[u8], &[u8]),
    (max_left, max_right): (u32, u32),
    tract: Option<(usize, usize)>,
    (lc_buf, rc_buf): (&mut Vec<u8>, &mut Vec<u8>),
) -> FlankAnchors {
    let has_left = end_costs_probe64_into(left_probe, read, false, lc_buf);
    let has_right = end_costs_probe64_into(right_probe, read, true, rc_buf);
    let lc = has_left.then_some(lc_buf.as_slice());
    let rc = has_right.then_some(rc_buf.as_slice());

    if let (Some(lc), Some(rc)) = (lc, rc)
        && let Some((j, c_l, i, c_r)) = best_ordered_pair(lc, rc, max_left, max_right)
    {
        let (j, i) = tract.map_or((j, i), |t| {
            tied_pair_in_phase((lc, rc), (j, c_l, i, c_r), t)
        });
        let left_hit = traceback_hit_ending_at(left_probe, read, j, c_l);
        let right_hit = traceback_hit_starting_at(right_probe, read, i, c_r);
        return FlankAnchors {
            left: Some(left_hit),
            right: Some(right_hit),
            left_end: Some(left_hit.end_exclusive()),
            right_start: Some(right_hit.start_pos),
        };
    }

    let single_left = lc.and_then(|lc| {
        let (j, &c) = lc.iter().enumerate().min_by_key(|&(_, &c)| c)?;
        (u32::from(c) <= max_left)
            .then(|| traceback_hit_ending_at(left_probe, read, j, u32::from(c)))
    });
    let single_right = rc.and_then(|rc| {
        let (i, &c) = rc.iter().enumerate().min_by_key(|&(_, &c)| c)?;
        (u32::from(c) <= max_right)
            .then(|| traceback_hit_starting_at(right_probe, read, i, u32::from(c)))
    });

    match (single_left, single_right) {
        (Some(lh), None) => FlankAnchors {
            left: Some(lh),
            right: None,
            left_end: Some(lh.end_exclusive()),
            right_start: None,
        },
        (None, Some(rh)) => FlankAnchors {
            left: None,
            right: Some(rh),
            left_end: None,
            right_start: Some(rh.start_pos),
        },
        _ => FlankAnchors::EMPTY,
    }
}

/// [`locate_flank_anchors`] that breaks an edit-cost tie between junction pairs by the reference
/// `tract` `(length, period)`: see `tied_pair_in_phase`.
#[must_use]
pub fn locate_flank_anchors_phased(
    read: &[u8],
    probes: (&[u8], &[u8]),
    max_err_rate: f64,
    tract: Option<(usize, usize)>,
) -> FlankAnchors {
    if read.is_empty() || !max_err_rate.is_finite() || max_err_rate < 0.0 {
        return FlankAnchors::EMPTY;
    }
    let max_left = f64_to_u32_clamped((usize_to_f64(probes.0.len()) * max_err_rate).floor());
    let max_right = f64_to_u32_clamped((usize_to_f64(probes.1.len()) * max_err_rate).floor());
    MYERS_COST_SCRATCH.with(|cell| {
        if let Ok(mut guard) = cell.try_borrow_mut() {
            let (lc, rc) = &mut *guard;
            locate_flank_anchors_with_bufs(read, probes, (max_left, max_right), tract, (lc, rc))
        } else {
            let (mut lc, mut rc) = (Vec::new(), Vec::new());
            locate_flank_anchors_with_bufs(
                read,
                probes,
                (max_left, max_right),
                tract,
                (&mut lc, &mut rc),
            )
        }
    })
}
