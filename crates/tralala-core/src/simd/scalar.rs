//! Scalar reference implementations for single-word and multi-word Myers alignment.

use crate::error::CoreError;
use crate::seq::{base_to_2bit, iupac_mask};

/// Builds the 4-base (`A, C, G, T`) 64-bit equality mask table for `pattern` (`1..=64 bp`).
pub fn build_peq64(pattern: &[u8]) -> Result<[u64; 4], CoreError> {
    if pattern.is_empty() || pattern.len() > 64 {
        return Err(CoreError::InvalidSequence(format!(
            "myers64 pattern length must be in 1..=64, got {}",
            pattern.len()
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
        let bit = 1_u64 << idx;
        for (code, slot) in peq.iter_mut().enumerate() {
            if (mask & (1_u8 << code)) != 0 {
                *slot |= bit;
            }
        }
    }
    Ok(peq)
}

/// Builds the 4-word (`<= 256 bp`) equality mask table `[word][base_code]`.
pub fn build_peq256(pattern: &[u8]) -> Result<[[u64; 4]; 4], CoreError> {
    if pattern.is_empty() || pattern.len() > 256 {
        return Err(CoreError::InvalidSequence(format!(
            "multi-word Myers pattern length must be in 1..=256, got {}",
            pattern.len()
        )));
    }
    let mut peq = [[0_u64; 4]; 4];
    for (idx, &b) in pattern.iter().enumerate() {
        let mask = iupac_mask(b);
        if mask == 0 {
            return Err(CoreError::InvalidSequence(format!(
                "invalid IUPAC byte {:?} in Myers pattern",
                char::from(b)
            )));
        }
        let word = idx >> 6;
        let bit = 1_u64 << (idx & 63);
        for (code, slot) in peq[word].iter_mut().enumerate() {
            if (mask & (1_u8 << code)) != 0 {
                *slot |= bit;
            }
        }
    }
    Ok(peq)
}

#[inline]
fn step_myers64(eq: u64, pv: &mut u64, mv: &mut u64, shift: u32, global_carry: u64) -> i32 {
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

/// Computes per-position semi-global edit distance of `peq` (`1 <= pat_len <= 64`) on `text`.
pub fn myers64_end_costs_scalar(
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

/// Finds `start_pos <= end_pos` on `text` for a `<= 64 bp` pattern via global reverse Myers.
#[must_use]
pub fn traceback_start64(
    rev_peq: &[u64; 4],
    pat_len: u8,
    text: &[u8],
    end_pos: usize,
    target_cost: u32,
) -> usize {
    let m = usize::from(pat_len);
    let max_window = (end_pos + 1).min(m + (target_cost as usize));
    let shift = u32::from(pat_len - 1);
    let mut pv = u64::MAX;
    let mut mv = 0_u64;
    let mut score = i32::from(pat_len);
    let mut best_start = end_pos;
    let mut best_len_diff = usize::MAX;

    for step in 0..max_window {
        let k = end_pos - step;
        let eq = base_to_2bit(text[k]).map_or(0, |c| rev_peq[c as usize]);
        score += step_myers64(eq, &mut pv, &mut mv, shift, 1);
        #[expect(
            clippy::cast_sign_loss,
            reason = "edit distance score is always non-negative"
        )]
        if (score as u32) == target_cost {
            let span_diff = (step + 1).abs_diff(m);
            if span_diff < best_len_diff {
                best_len_diff = span_diff;
                best_start = k;
            }
        }
    }
    best_start
}

/// Mutable 4-word (`<= 256 bp`) Myers DP column state.
#[derive(Debug, Clone, Copy)]
pub struct MultiwordState {
    /// Positive vertical difference bitplanes.
    pub pv: [u64; 4],
    /// Negative vertical difference bitplanes.
    pub mv: [u64; 4],
    /// Active 64-bit word count (`1..=4`).
    pub words: usize,
    /// Bit offset (`0..=63`) of `pat_len - 1` in the final word.
    pub last_shift: u32,
}

impl MultiwordState {
    /// Initializes multi-word state for a pattern of length `pat_len` (`1..=256`).
    #[must_use]
    pub const fn new(pat_len: usize) -> Self {
        #[expect(
            clippy::cast_possible_truncation,
            reason = "((pat_len - 1) & 63) is in 0..=63"
        )]
        let last_shift = ((pat_len - 1) & 63) as u32;
        Self {
            pv: [u64::MAX; 4],
            mv: [0_u64; 4],
            words: (pat_len + 63) >> 6,
            last_shift,
        }
    }
}

/// Steps multi-word (`1..=4` words) Myers state for one text character.
pub fn step_multiword(
    peq: &[[u64; 4]; 4],
    state: &mut MultiwordState,
    tb: u8,
    global_carry: u64,
) -> i32 {
    let code = base_to_2bit(tb);
    let mut in_pos = global_carry;
    let mut in_neg = 0_u64;
    let mut delta = 0_i32;

    for (w, peq_w) in peq.iter().enumerate().take(state.words) {
        let eq = code.map_or(0, |c| peq_w[c as usize]);
        let p = state.pv[w];
        let m = state.mv[w];
        let xv = eq | m;
        let (s1, _) = (eq & p).overflowing_add(p);
        let (s2, _) = s1.overflowing_add(in_neg);
        let xh = (s2 ^ p) | eq;
        let pos_raw = m | !(xh | p);
        let neg_raw = p & xh;
        if w + 1 == state.words {
            delta = (((pos_raw >> state.last_shift) & 1) as i32)
                - (((neg_raw >> state.last_shift) & 1) as i32);
        }
        let carry_pos = pos_raw >> 63;
        let carry_neg = neg_raw >> 63;
        let ph = (pos_raw << 1) | in_pos;
        let mh = (neg_raw << 1) | in_neg;
        state.pv[w] = mh | !(xv | ph);
        state.mv[w] = ph & xv;
        in_pos = carry_pos;
        in_neg = carry_neg;
    }
    delta
}

/// Evaluates per-position semi-global edit distances for any `1..=256 bp` pattern into `out_costs`.
pub fn myers256_end_costs_scalar(
    peq: &[[u64; 4]; 4],
    pat_len: usize,
    text: &[u8],
    out_costs: &mut [u16],
) {
    let mut state = MultiwordState::new(pat_len);
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_possible_wrap,
        reason = "pat_len <= 256"
    )]
    let mut score = pat_len as i32;

    for (dst, &tb) in out_costs.iter_mut().zip(text) {
        score += step_multiword(peq, &mut state, tb, 0);
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "0 <= score <= pat_len <= 256"
        )]
        {
            *dst = score as u16;
        }
    }
}

/// Global reverse traceback for `1..=256 bp` patterns.
#[must_use]
pub fn traceback_start256(
    rev_peq: &[[u64; 4]; 4],
    pat_len: usize,
    text: &[u8],
    end_pos: usize,
    target_cost: u32,
) -> usize {
    let max_window = (end_pos + 1).min(pat_len + (target_cost as usize));
    let mut state = MultiwordState::new(pat_len);
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_possible_wrap,
        reason = "pat_len <= 256"
    )]
    let mut score = pat_len as i32;
    let mut best_start = end_pos;
    let mut best_diff = usize::MAX;

    for step in 0..max_window {
        let k = end_pos - step;
        score += step_multiword(rev_peq, &mut state, text[k], 1);
        #[expect(clippy::cast_sign_loss, reason = "edit distance is >= 0")]
        if (score as u32) == target_cost {
            let diff = (step + 1).abs_diff(pat_len);
            if diff < best_diff {
                best_diff = diff;
                best_start = k;
            }
        }
    }
    best_start
}

/// Evaluates minimum semi-global edit distance across `patterns_peq` at every position in `text`.
pub fn batch_myers64_min_cost_scalar(
    patterns_peq: &[[u64; 4]],
    pat_len: u8,
    text: &[u8],
    out_min_costs: &mut [u8],
) {
    let n = text.len().min(out_min_costs.len());
    out_min_costs[..n].fill(u8::MAX);
    if patterns_peq.is_empty() || pat_len == 0 || pat_len > 64 || n == 0 {
        return;
    }
    let shift = u32::from(pat_len - 1);
    let text_slice = &text[..n];

    for peq in patterns_peq {
        let mut pv = u64::MAX;
        let mut mv = 0_u64;
        let mut score = i32::from(pat_len);
        for (dst, &tb) in out_min_costs[..n].iter_mut().zip(text_slice) {
            let eq = base_to_2bit(tb).map_or(0, |c| peq[c as usize]);
            score += step_myers64(eq, &mut pv, &mut mv, shift, 0);
            #[expect(
                clippy::cast_possible_truncation,
                clippy::cast_sign_loss,
                reason = "0 <= score <= pat_len <= 64"
            )]
            let c = score as u8;
            if c < *dst {
                *dst = c;
            }
        }
    }
}
