//! Myers bit-parallel 64-bit alignment, flank anchor localization, and banded global edit distance.

use crate::error::CoreError;
use crate::num::{f64_to_u32_clamped, usize_to_f64};
use crate::seq::{base_to_2bit, iupac_mask};

const STACK_BAND_LEN: usize = 257;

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

fn end_costs_probe64(probe: &[u8], read: &[u8], reverse: bool) -> Option<Vec<u8>> {
    if read.is_empty() {
        return None;
    }
    let peq = build_peq64_dir(probe, reverse).ok()?;
    #[expect(
        clippy::cast_possible_truncation,
        reason = "build_peq64_dir validated 1 <= probe.len() <= 64"
    )]
    let pat_len = probe.len() as u8;
    let shift = u32::from(pat_len - 1);
    let mut pv = u64::MAX;
    let mut mv = 0_u64;
    let mut score = i32::from(pat_len);
    let mut out = vec![0_u8; read.len()];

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
    } else {
        myers64_end_costs_with_peq(&peq, pat_len, read, &mut out).ok()?;
    }
    Some(out)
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

/// Locates `left_probe` (5' flank suffix, `1..=64 bp`) and `right_probe` (3' flank prefix, `1..=64 bp`) on `read`.
#[must_use]
pub fn locate_flank_anchors(
    read: &[u8],
    left_probe: &[u8],
    right_probe: &[u8],
    max_err_rate: f64,
) -> FlankAnchors {
    if read.is_empty() || !max_err_rate.is_finite() || max_err_rate < 0.0 {
        return FlankAnchors::EMPTY;
    }
    let max_left = f64_to_u32_clamped((usize_to_f64(left_probe.len()) * max_err_rate).floor());
    let max_right = f64_to_u32_clamped((usize_to_f64(right_probe.len()) * max_err_rate).floor());

    let left_costs = end_costs_probe64(left_probe, read, false);
    let right_start_costs = end_costs_probe64(right_probe, read, true);

    if let (Some(lc), Some(rc)) = (&left_costs, &right_start_costs)
        && let Some((j, c_l, i, c_r)) = best_ordered_pair(lc, rc, max_left, max_right)
    {
        let left_hit = traceback_hit_ending_at(left_probe, read, j, c_l);
        let right_hit = traceback_hit_starting_at(right_probe, read, i, c_r);
        return FlankAnchors {
            left: Some(left_hit),
            right: Some(right_hit),
            left_end: Some(left_hit.end_exclusive()),
            right_start: Some(right_hit.start_pos),
        };
    }

    let single_left = left_costs.as_ref().and_then(|lc| {
        let (j, &c) = lc.iter().enumerate().min_by_key(|&(_, &c)| c)?;
        (u32::from(c) <= max_left)
            .then(|| traceback_hit_ending_at(left_probe, read, j, u32::from(c)))
    });
    let single_right = right_start_costs.as_ref().and_then(|rc| {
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

#[inline]
fn matches_pat_text(ab: u8, tb: u8) -> bool {
    let mask = iupac_mask(ab);
    if mask == 0 {
        return ab.eq_ignore_ascii_case(&tb);
    }
    base_to_2bit(tb).is_some_and(|c| (mask & (1_u8 << c)) != 0)
}

struct BandWindow {
    lo_prev: usize,
    hi_prev: usize,
    lo: usize,
    hi: usize,
    cap: u32,
}

fn step_banded_column(
    a: &[u8],
    tb: u8,
    col_j: usize,
    win: &BandWindow,
    io: (&[u32], &mut [u32]),
) -> u32 {
    let (prev, curr) = io;
    let mut col_min = win.cap;
    for i in win.lo..=win.hi {
        let idx = i - win.lo;
        let best = if i == 0 {
            u32::try_from(col_j).unwrap_or(win.cap).min(win.cap)
        } else {
            let sub = u32::from(!matches_pat_text(a[i - 1], tb));
            let diag = prev[i - 1 - win.lo_prev].saturating_add(sub);
            let horz = if i <= win.hi_prev {
                prev[i - win.lo_prev].saturating_add(1)
            } else {
                win.cap
            };
            let vert = if i > win.lo {
                curr[idx - 1].saturating_add(1)
            } else {
                win.cap
            };
            diag.min(horz).min(vert).min(win.cap)
        };
        curr[idx] = best;
        if best < col_min {
            col_min = best;
        }
    }
    col_min
}

fn run_banded_buffers<'a>(
    a: &[u8],
    b: &[u8],
    max_dist: u32,
    mut prev: &'a mut [u32],
    mut curr: &'a mut [u32],
) -> u32 {
    let m = a.len();
    let k = max_dist as usize;
    let cap = max_dist.saturating_add(1);
    let mut lo_prev = 0_usize;
    let mut hi_prev = k.min(m);
    for (i, slot) in prev.iter_mut().enumerate().take(hi_prev + 1) {
        *slot = u32::try_from(i).unwrap_or(cap);
    }

    for (j_idx, &tb) in b.iter().enumerate() {
        let col_j = j_idx + 1;
        let win = BandWindow {
            lo_prev,
            hi_prev,
            lo: col_j.saturating_sub(k),
            hi: col_j.saturating_add(k).min(m),
            cap,
        };
        let col_min = step_banded_column(a, tb, col_j, &win, (prev, curr));
        if col_min >= cap {
            return cap;
        }
        std::mem::swap(&mut prev, &mut curr);
        lo_prev = win.lo;
        hi_prev = win.hi;
    }
    prev[m - lo_prev].min(cap)
}

/// Computes global Levenshtein edit distance between `a` and `b` bounded by `max_dist`
/// (returns `max_dist.saturating_add(1)` if distance exceeds `max_dist`).
///
/// Uses zero-allocation single-word bit-parallel Myers when `a.len() <= 64`, and banded
/// `Ukkonen`/`Myers` DP with early band termination when `a.len() > 64`.
#[must_use]
pub fn myers_global_edit_distance(a: &[u8], b: &[u8], max_dist: u32) -> u32 {
    let cap = max_dist.saturating_add(1);
    if a.len().abs_diff(b.len()) > max_dist as usize {
        return cap;
    }
    if a.is_empty() {
        return u32::try_from(b.len()).unwrap_or(cap).min(cap);
    }
    if b.is_empty() {
        return u32::try_from(a.len()).unwrap_or(cap).min(cap);
    }
    if a.len() <= 64
        && let Ok(peq) = build_peq64(a)
    {
        #[expect(clippy::cast_possible_truncation, reason = "1 <= a.len() <= 64")]
        let pat_len = a.len() as u8;
        let shift = u32::from(pat_len - 1);
        let mut pv = u64::MAX;
        let mut mv = 0_u64;
        let mut score = i32::from(pat_len);
        for (j, &tb) in b.iter().enumerate() {
            let eq = base_to_2bit(tb).map_or(0, |c| peq[c as usize]);
            score += step_myers64(eq, &mut pv, &mut mv, shift, 1);
            let rem = b.len() - 1 - j;
            #[expect(clippy::cast_sign_loss, reason = "global edit distance >= 0")]
            if (score as usize).saturating_sub(rem) > max_dist as usize {
                return cap;
            }
        }
        #[expect(clippy::cast_sign_loss, reason = "global edit distance >= 0")]
        return (score as u32).min(cap);
    }

    let band_cap = (max_dist as usize)
        .saturating_mul(2)
        .saturating_add(1)
        .min(a.len() + 1);
    if band_cap <= STACK_BAND_LEN {
        let mut s_prev = [0_u32; STACK_BAND_LEN];
        let mut s_curr = [0_u32; STACK_BAND_LEN];
        run_banded_buffers(
            a,
            b,
            max_dist,
            &mut s_prev[..band_cap],
            &mut s_curr[..band_cap],
        )
    } else {
        let mut heap = vec![0_u32; band_cap * 2];
        let (h_prev, h_curr) = heap.split_at_mut(band_cap);
        run_banded_buffers(a, b, max_dist, h_prev, h_curr)
    }
}
