//! Where the repeat of a censored tail ends, to the base: the windows of
//! [`super::trimmed_tail_len`] pass with a tenth or more of junk in them, and every junk base
//! kept would count toward a size that is reported as a lower bound.

use super::{Hit, LongCensoredParams};
use crate::num::usize_to_f64;

/// A unit length whose tract repeats at less than this share is too noisy to tell from junk.
const MIN_REPEAT_MATCH: f64 = 0.5;
/// Highest repeat match share assumed: one miscalled base must not end the repeat.
const MAX_REPEAT_MATCH: f64 = 0.98;

/// A tail read outward from its junction, and the [`Hit`] of the k-mer at each base.
pub(super) struct Outward<'a> {
    pub(super) tail: &'a [u8],
    pub(super) at_start: bool,
    pub(super) hits: &'a [Hit],
}

impl Outward<'_> {
    fn base(&self, d: usize) -> u8 {
        let at = if self.at_start {
            d
        } else {
            self.tail.len() - 1 - d
        };
        self.tail[at].to_ascii_uppercase()
    }

    /// Whether the base at `d` repeats the one `period` before it and is neither in a
    /// reverse-strand motif k-mer (a fold-back) nor in a homopolymer that is no motif (a stall).
    fn repeats(&self, d: usize, period: usize, k: usize) -> bool {
        if self.base(d) != self.base(d - period) {
            return false;
        }
        let Some(from) = (d + 1).checked_sub(k) else {
            return true;
        };
        match self.hits.get(from) {
            Some(Hit::Rev) => false,
            Some(Hit::None) => (from..d).any(|i| self.base(i) != self.base(d)),
            _ => true,
        }
    }
}

/// `(log-likelihood gain, end)` of a repeat of `period` over junk in `from..end`: the change
/// point where bases stop repeating at the repeat's own rate (over the first third) and match as
/// junk does. Short of `end`, the earliest one within `trim_end_margin_nats` of the best.
fn change_point(
    t: &Outward<'_>,
    (from, end): (usize, usize),
    period: usize,
    p: LongCensoredParams,
) -> Option<(f64, usize)> {
    let from = from.max(period);
    let len = end.checked_sub(from).filter(|&len| len >= 3 * period)?;
    let same: Vec<bool> = (from..end)
        .map(|d| t.repeats(d, period, p.foldback_kmer_bp))
        .collect();
    let head = &same[..len.div_ceil(3)];
    let rate = usize_to_f64(head.iter().filter(|&&m| m).count()) / usize_to_f64(head.len());
    if rate < MIN_REPEAT_MATCH.max(p.trim_end_junk_match) {
        return None;
    }
    let (rate, junk) = (rate.min(MAX_REPEAT_MATCH), p.trim_end_junk_match);
    let (hit, miss) = ((rate / junk).ln(), ((1.0 - rate) / (1.0 - junk)).ln());
    let gains = (same.iter()).scan(0.0_f64, |sum, &m| {
        *sum += if m { hit } else { miss };
        Some(*sum)
    });
    let sums: Vec<f64> = gains.collect();
    let best = sums.iter().copied().fold(0.0_f64, f64::max);
    if sums.last().is_some_and(|&s| s >= best) {
        return Some((best, end));
    }
    let at = (sums.iter()).position(|&s| s >= best - p.trim_end_margin_nats)?;
    Some((best, from + at + 1))
}

/// The end of the repeat in the first `end` bases of the tail, at the period (1 to
/// `trim_max_period_bp` or a motif's length) that explains its last window best; `end` when the
/// tract is too noisy at every period or `trim_end_junk_match` is `0`.
pub(super) fn repeat_end(
    t: &Outward<'_>,
    end: usize,
    motif_lens: impl Iterator<Item = usize>,
    p: LongCensoredParams,
) -> usize {
    if p.trim_end_junk_match <= 0.0 {
        return end;
    }
    let long = motif_lens.filter(|&m| m > p.trim_max_period_bp);
    let periods = (1..=p.trim_max_period_bp).chain(long);
    let found = periods.filter_map(|k| {
        let from = end.saturating_sub(p.trim_window_bp.max(6 * k));
        change_point(t, (from, end), k, p)
    });
    found
        .reduce(|a, b| if b.0 > a.0 { b } else { a })
        .map_or(end, |(_, at)| at)
}
