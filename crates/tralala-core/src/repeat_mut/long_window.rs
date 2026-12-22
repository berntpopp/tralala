//! The `+/-1` unit window with the most mutant reads of one candidate edit.

use std::collections::{BTreeMap, BTreeSet};

use crate::num::{f64_to_u32_clamped, u32_to_f64, u64_to_f64};

pub(super) struct SpanHit {
    pub(super) read_ord: usize,
    pub(super) is_rev: bool,
    /// Haplotype 0 (`true`) or 1; `None` for a read of neither.
    pub(super) in_h0: Option<bool>,
    pub(super) pos5: u32,
    pub(super) dist3: u32,
}

pub(super) struct WindowSupport {
    pub(super) k_tot: u32,
    pub(super) fwd: u32,
    pub(super) rev: u32,
    pub(super) k_h0: u32,
    pub(super) k_h1: u32,
    pub(super) idx5: u32,
    pub(super) idx3: u32,
}

/// Best `+/-1` unit window over `hits`: each center value in first-seen order, strictly more
/// reads wins. A window counts each read's first in-window hit; that matches a per-center scan
/// skipping repeats of the last kept read because `scan_spanning_mutations` pushes a read's
/// hits contiguously. Sweeping `(pos, read) -> first hit` makes this O(H log H), not O(H^2).
pub(super) fn best_window_for_hits(hits: &[SpanHit], use_dist3: bool) -> WindowSupport {
    let key = |h: &SpanHit| if use_dist3 { h.dist3 } else { h.pos5 };
    let mut first: BTreeMap<(u32, usize), usize> = BTreeMap::new();
    for (i, h) in hits.iter().enumerate() {
        first.entry((key(h), h.read_ord)).or_insert(i);
    }
    let mut best = WindowSupport {
        k_tot: 0,
        fwd: 0,
        rev: 0,
        k_h0: 0,
        k_h1: 0,
        idx5: 1,
        idx3: 0,
    };
    let mut seen = BTreeSet::new();
    let mut chosen: BTreeMap<usize, usize> = BTreeMap::new();
    for center in hits.iter().map(key).filter(|&c| seen.insert(c)) {
        chosen.clear();
        let lo = (center.saturating_sub(1), 0);
        for (&(_, read), &i) in first.range(lo..=(center.saturating_add(1), usize::MAX)) {
            chosen
                .entry(read)
                .and_modify(|j| *j = (*j).min(i))
                .or_insert(i);
        }
        let tot = u32::try_from(chosen.len()).unwrap_or(u32::MAX);
        if tot > best.k_tot {
            best = window_support(chosen.values().map(|&i| &hits[i]), tot);
        }
    }
    best
}

fn window_support<'a>(kept: impl Iterator<Item = &'a SpanHit>, tot: u32) -> WindowSupport {
    let (mut fwd, mut rev, mut h0, mut h1) = (0_u32, 0_u32, 0_u32, 0_u32);
    let (mut sum5, mut sum3) = (0_u64, 0_u64);
    for h in kept {
        fwd += u32::from(!h.is_rev);
        rev += u32::from(h.is_rev);
        h0 += u32::from(h.in_h0 == Some(true));
        h1 += u32::from(h.in_h0 == Some(false));
        sum5 += u64::from(h.pos5);
        sum3 += u64::from(h.dist3);
    }
    WindowSupport {
        k_tot: tot,
        fwd,
        rev,
        k_h0: h0,
        k_h1: h1,
        idx5: f64_to_u32_clamped(u64_to_f64(sum5) / u32_to_f64(tot.max(1))),
        idx3: f64_to_u32_clamped(u64_to_f64(sum3) / u32_to_f64(tot.max(1))),
    }
}

#[cfg(test)]
mod tests {
    use super::{SpanHit, WindowSupport, best_window_for_hits};

    use crate::num::{f64_to_u32_clamped, u32_to_f64, u64_to_f64};

    /// The pre-#30 O(H^2) scan, kept as the parity reference.
    fn best_window_reference(hits: &[SpanHit], use_dist3: bool) -> [u32; 7] {
        let mut best = [0, 0, 0, 0, 0, 1, 0];
        for c_hit in hits {
            let center = if use_dist3 { c_hit.dist3 } else { c_hit.pos5 };
            let (mut tot, mut fwd, mut rev, mut h0, mut h1) = (0_u32, 0_u32, 0_u32, 0_u32, 0_u32);
            let (mut sum5, mut sum3) = (0_u64, 0_u64);
            let mut last_ord: Option<usize> = None;
            for h in hits {
                let pos = if use_dist3 { h.dist3 } else { h.pos5 };
                if pos.abs_diff(center) > 1 || last_ord == Some(h.read_ord) {
                    continue;
                }
                last_ord = Some(h.read_ord);
                tot += 1;
                fwd += u32::from(!h.is_rev);
                rev += u32::from(h.is_rev);
                h0 += u32::from(h.in_h0 == Some(true));
                h1 += u32::from(h.in_h0 == Some(false));
                sum5 += u64::from(h.pos5);
                sum3 += u64::from(h.dist3);
            }
            if tot > best[0] {
                let mean = |s: u64| f64_to_u32_clamped(u64_to_f64(s) / u32_to_f64(tot.max(1)));
                best = [tot, fwd, rev, h0, h1, mean(sum5), mean(sum3)];
            }
        }
        best
    }

    const fn fields(w: &WindowSupport) -> [u32; 7] {
        [w.k_tot, w.fwd, w.rev, w.k_h0, w.k_h1, w.idx5, w.idx3]
    }

    /// #30: the sweep equals the quadratic scan on random buckets whose reads push their hits
    /// contiguously (as `scan_spanning_mutations` does), with repeated and boundary positions.
    #[test]
    fn window_sweep_matches_quadratic_scan() {
        let mut state = 0x0bad_5eed_u32;
        let mut next = |m: u32| {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (state >> 8) % m
        };
        for case in 0..500 {
            let (span, mut hits) = (1 + next(12), Vec::new());
            for read_ord in 0..usize::try_from(next(25)).unwrap_or(0) {
                let (is_rev, in_h0) = (next(2) == 0, next(3) != 0);
                for _ in 0..next(4) {
                    let pos5 = next(span);
                    let dist3 = (span - pos5).saturating_sub(next(2));
                    hits.push(SpanHit {
                        read_ord,
                        is_rev,
                        in_h0: Some(in_h0),
                        pos5,
                        dist3,
                    });
                }
            }
            for use_dist3 in [false, true] {
                assert_eq!(
                    fields(&best_window_for_hits(&hits, use_dist3)),
                    best_window_reference(&hits, use_dist3),
                    "case {case}, dist3 {use_dist3}"
                );
            }
        }
    }
}
