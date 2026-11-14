//! Multi-tier Myers bit-parallel alignment (`AVX-512` -> `AVX2` -> `NEON` -> `Scalar`)
//! and flank anchor localization.

pub mod neon;
pub mod scalar;
pub mod x86;

use crate::error::CoreError;
use crate::num::{f64_to_u32_clamped, usize_to_f64};

/// Maximum pattern length supported by multi-word `myers_semi_global`.
pub const MAX_MYERS_PATTERN_LEN: usize = 256;

/// SIMD execution tier selected at runtime or forced in parity tests.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SimdBackend {
    /// 512-bit `8 x u64` vector kernel (`x86_64` `avx512f`).
    Avx512,
    /// 256-bit `4 x u64` vector kernel (`x86_64` `avx2`).
    Avx2,
    /// 128-bit `2 x u64` vector kernel (`aarch64` `neon`).
    Neon,
    /// Portable 64-bit word kernel.
    Scalar,
}

/// Best semi-global alignment match of a pattern against a target sequence.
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

/// Returns the highest-throughput SIMD backend supported by the host CPU.
#[must_use]
pub fn active_simd_backend() -> SimdBackend {
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx512f") {
            return SimdBackend::Avx512;
        }
        if std::arch::is_x86_feature_detected!("avx2") {
            return SimdBackend::Avx2;
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            return SimdBackend::Neon;
        }
    }
    SimdBackend::Scalar
}

/// Builds the 4-base (`A, C, G, T`) 64-bit equality mask table for an IUPAC `pattern` (`1..=64 bp`).
pub fn build_peq64(pattern: &[u8]) -> Result<[u64; 4], CoreError> {
    scalar::build_peq64(pattern)
}

/// Computes semi-global edit distance of `pattern` (`1..=64 bp`, IUPAC allowed) ending at each `text[j]`.
pub fn myers64_end_costs(
    pattern: &[u8],
    text: &[u8],
    out_costs: &mut [u8],
) -> Result<(), CoreError> {
    let peq = scalar::build_peq64(pattern)?;
    #[expect(
        clippy::cast_possible_truncation,
        reason = "build_peq64 validated 1 <= pattern.len() <= 64"
    )]
    let pat_len = pattern.len() as u8;
    scalar::myers64_end_costs_scalar(&peq, pat_len, text, out_costs)
}

/// Computes semi-global edit distance ending at each `text[j]` using a precomputed `peq`.
pub fn myers64_end_costs_with_peq(
    peq: &[u64; 4],
    pat_len: u8,
    text: &[u8],
    out_costs: &mut [u8],
) -> Result<(), CoreError> {
    scalar::myers64_end_costs_scalar(peq, pat_len, text, out_costs)
}

fn myers64_best_hit(pattern: &[u8], text: &[u8]) -> Option<MyersHit> {
    let peq = scalar::build_peq64(pattern).ok()?;
    #[expect(clippy::cast_possible_truncation, reason = "1 <= pattern.len() <= 64")]
    let pat_len = pattern.len() as u8;
    let shift = u32::from(pat_len - 1);
    let mut pv = u64::MAX;
    let mut mv = 0_u64;
    let mut score = i32::from(pat_len);
    let mut best_cost = u32::MAX;
    let mut best_end = 0_usize;

    for (j, &tb) in text.iter().enumerate() {
        let eq = crate::seq::base_to_2bit(tb).map_or(0, |c| peq[c as usize]);
        let xv = eq | mv;
        let xh = (((eq & pv).wrapping_add(pv)) ^ pv) | eq;
        let ph_raw = mv | !(xh | pv);
        let mh_raw = pv & xh;
        score += (((ph_raw >> shift) & 1) as i32) - (((mh_raw >> shift) & 1) as i32);
        let ph = ph_raw << 1;
        let mh = mh_raw << 1;
        pv = mh | !(xv | ph);
        mv = ph & xv;

        #[expect(clippy::cast_sign_loss, reason = "edit distance >= 0")]
        let c = score as u32;
        if c < best_cost {
            best_cost = c;
            best_end = j;
        }
    }

    let rev_pat: Vec<u8> = pattern.iter().rev().copied().collect();
    let rev_peq = scalar::build_peq64(&rev_pat).ok()?;
    let start_pos = scalar::traceback_start64(&rev_peq, pat_len, text, best_end, best_cost);
    Some(MyersHit {
        end_pos: best_end,
        start_pos,
        cost: best_cost,
    })
}

fn myers256_best_hit(pattern: &[u8], text: &[u8]) -> Option<MyersHit> {
    let peq = scalar::build_peq256(pattern).ok()?;
    let pat_len = pattern.len();
    let mut state = scalar::MultiwordState::new(pat_len);
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_possible_wrap,
        reason = "pat_len <= 256"
    )]
    let mut score = pat_len as i32;
    let mut best_cost = u32::MAX;
    let mut best_end = 0_usize;

    for (j, &tb) in text.iter().enumerate() {
        score += scalar::step_multiword(&peq, &mut state, tb, 0);
        #[expect(clippy::cast_sign_loss, reason = "edit distance >= 0")]
        let c = score as u32;
        if c < best_cost {
            best_cost = c;
            best_end = j;
        }
    }

    let rev_pat: Vec<u8> = pattern.iter().rev().copied().collect();
    let rev_peq = scalar::build_peq256(&rev_pat).ok()?;
    let start_pos = scalar::traceback_start256(&rev_peq, pat_len, text, best_end, best_cost);
    Some(MyersHit {
        end_pos: best_end,
        start_pos,
        cost: best_cost,
    })
}

/// Finds the minimum-cost semi-global match of `pattern` (`1..=256 bp`, IUPAC allowed) on `text`.
#[must_use]
pub fn myers_semi_global(pattern: &[u8], text: &[u8]) -> Option<MyersHit> {
    if pattern.is_empty() || pattern.len() > MAX_MYERS_PATTERN_LEN || text.is_empty() {
        return None;
    }
    if pattern.len() <= 64 {
        myers64_best_hit(pattern, text)
    } else {
        myers256_best_hit(pattern, text)
    }
}

/// Evaluates minimum semi-global edit distance across `patterns_peq` using runtime SIMD dispatch.
pub fn batch_myers64_min_cost(
    patterns_peq: &[[u64; 4]],
    pat_len: u8,
    text: &[u8],
    out_min_costs: &mut [u8],
) {
    batch_myers64_min_cost_with_backend(
        active_simd_backend(),
        patterns_peq,
        pat_len,
        text,
        out_min_costs,
    );
}

/// Evaluates `batch_myers64_min_cost` on an explicit `backend` (falls back to `Scalar` if unsupported).
pub fn batch_myers64_min_cost_with_backend(
    backend: SimdBackend,
    patterns_peq: &[[u64; 4]],
    pat_len: u8,
    text: &[u8],
    out_min_costs: &mut [u8],
) {
    match backend {
        #[cfg(target_arch = "x86_64")]
        SimdBackend::Avx512 => {
            x86::batch_myers64_min_cost_avx512_entry(patterns_peq, pat_len, text, out_min_costs);
        }
        #[cfg(target_arch = "x86_64")]
        SimdBackend::Avx2 => {
            x86::batch_myers64_min_cost_avx2_entry(patterns_peq, pat_len, text, out_min_costs);
        }
        #[cfg(target_arch = "aarch64")]
        SimdBackend::Neon => {
            neon::batch_myers64_min_cost_neon_entry(patterns_peq, pat_len, text, out_min_costs);
        }
        _ => scalar::batch_myers64_min_cost_scalar(patterns_peq, pat_len, text, out_min_costs),
    }
}

fn end_costs_any(probe: &[u8], text: &[u8]) -> Option<Vec<u16>> {
    if probe.is_empty() || probe.len() > MAX_MYERS_PATTERN_LEN || text.is_empty() {
        return None;
    }
    let mut out = vec![0_u16; text.len()];
    if probe.len() <= 64 {
        let mut bytes = vec![0_u8; text.len()];
        myers64_end_costs(probe, text, &mut bytes).ok()?;
        for (d, &b) in out.iter_mut().zip(&bytes) {
            *d = u16::from(b);
        }
    } else {
        let peq = scalar::build_peq256(probe).ok()?;
        scalar::myers256_end_costs_scalar(&peq, probe.len(), text, &mut out);
    }
    Some(out)
}

fn traceback_hit_ending_at(probe: &[u8], text: &[u8], end_pos: usize, cost: u32) -> MyersHit {
    let rev_pat: Vec<u8> = probe.iter().rev().copied().collect();
    let start_pos = if probe.len() <= 64 {
        #[expect(clippy::cast_possible_truncation, reason = "probe.len() <= 64")]
        let pat_len = probe.len() as u8;
        scalar::build_peq64(&rev_pat).map_or(end_pos, |peq| {
            scalar::traceback_start64(&peq, pat_len, text, end_pos, cost)
        })
    } else {
        scalar::build_peq256(&rev_pat).map_or(end_pos, |peq| {
            scalar::traceback_start256(&peq, probe.len(), text, end_pos, cost)
        })
    };
    MyersHit {
        end_pos,
        start_pos,
        cost,
    }
}

fn traceback_hit_starting_at(
    probe: &[u8],
    rev_text: &[u8],
    start_pos: usize,
    cost: u32,
) -> MyersHit {
    let n = rev_text.len();
    let rev_end = n - 1 - start_pos;
    let start_in_rev = if probe.len() <= 64 {
        #[expect(clippy::cast_possible_truncation, reason = "probe.len() <= 64")]
        let pat_len = probe.len() as u8;
        scalar::build_peq64(probe).map_or(rev_end, |peq| {
            scalar::traceback_start64(&peq, pat_len, rev_text, rev_end, cost)
        })
    } else {
        scalar::build_peq256(probe).map_or(rev_end, |peq| {
            scalar::traceback_start256(&peq, probe.len(), rev_text, rev_end, cost)
        })
    };
    let end_pos = n - 1 - start_in_rev;
    MyersHit {
        end_pos,
        start_pos,
        cost,
    }
}

fn best_ordered_pair(
    left_costs: &[u16],
    right_start_costs: &[u16],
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

/// Locates `left_probe` (5' flank suffix) and `right_probe` (3' flank prefix) on `read`.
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

    let left_costs = end_costs_any(left_probe, read);
    let rev_right: Vec<u8> = right_probe.iter().rev().copied().collect();
    let rev_read: Vec<u8> = read.iter().rev().copied().collect();
    let right_start_costs = end_costs_any(&rev_right, &rev_read).map(|mut rc| {
        rc.reverse();
        rc
    });

    if let (Some(lc), Some(rc)) = (&left_costs, &right_start_costs)
        && let Some((j, c_l, i, c_r)) = best_ordered_pair(lc, rc, max_left, max_right)
    {
        let left_hit = traceback_hit_ending_at(left_probe, read, j, c_l);
        let right_hit = traceback_hit_starting_at(right_probe, &rev_read, i, c_r);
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
            .then(|| traceback_hit_starting_at(right_probe, &rev_read, i, u32::from(c)))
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
