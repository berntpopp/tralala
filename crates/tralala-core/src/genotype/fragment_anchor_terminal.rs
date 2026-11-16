//! Read-end flank pieces too short for the 64 bp probe: Hamming-capped pieces, exact seeds, and
//! (WS-3Q) a base-quality flank-vs-repeat score for pieces a flank SNV puts over the cap.

use serde::{Deserialize, Serialize};

use super::{
    AnchorCtx, FLANK_PROBE_BP, hamming_mismatches, hamming_within, is_non_periodic_flank,
    repeat_flag,
};
use crate::genotype::types::RawReadRecord;
use crate::genotype::weak_anchor::end_side_llrs;

/// Terminal flank anchors (`"terminal_anchor": {"min_llr": 6.9}` turns the WS-3Q score on).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct TerminalAnchorParams {
    /// Least flank-vs-repeat `ln` ratio (the WS-2B weak-anchor model: base qualities, error floor
    /// `weak_anchor_base_err`) at which a read-end piece of `min_short_anchor_bp`+ bases that
    /// fails the `k / 12` mismatch cap still anchors, at its best-scoring length, so a flank SNV
    /// next to the repeat keeps the read's anchor. `None` (default): off. On at `6.9` it fixes
    /// sim flank-SNV rows (RUNX2, FXS t2t) but anchors junk read ends at HG002 dinucleotide
    /// controls (phantom short alleles; 164 -> 160 exact), so it stays opt-in.
    pub min_llr: Option<f64>,
    /// Mismatches such a piece may hold past the `k / 12` cap (`1`: one flank SNV; a
    /// low-quality read ending in an impure repeat next to a CAG-like flank holds more, SCA17).
    pub extra_mismatches: usize,
    /// Longest piece scored (`20`): longer pieces are the boundary and 64 bp probes' job, which
    /// place a junction through indels; a Hamming score there shifts it (HG002 TG control).
    pub max_bp: usize,
}

impl Default for TerminalAnchorParams {
    fn default() -> Self {
        Self {
            min_llr: None,
            extra_mismatches: 1,
            max_bp: 20,
        }
    }
}

impl TerminalAnchorParams {
    /// `validate` rules.
    pub(crate) fn rules(&self) -> [(&'static str, bool); 1] {
        [(
            "terminal_anchor.min_llr >= 0",
            self.min_llr.is_none_or(|m| m >= 0.0),
        )]
    }
}

pub(super) fn short_terminal_anchor(
    (seq, qual): (&[u8], &[u8]),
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
            let coord_ok = coord_agrees(read, k, (locus, contig), is_left);
            if coord_ok || is_non_periodic_flank(f_slice) || (mism == 0 && count_exact() == 1) {
                best = Some((mism, pos, k));
            }
        }
    }
    // Fewest mismatches wins: a longer k with one mismatch swallows a unit into a poly-A flank.
    best.filter(|b| b.2 >= p.min_short_anchor_bp)
        .map(|b| (b.1, b.2))
        .or_else(|| seeded_terminal_anchor(seq, flank, is_left, p.seed_anchor_bp))
        .or_else(|| {
            scored_terminal_anchor(
                (seq, qual),
                (flank, read),
                (locus, p, memo, contig),
                is_left,
            )
        })
}

/// Whether the read's mapped end agrees (within 4 bp) with a `k` bp terminal flank piece.
fn coord_agrees(
    read: &RawReadRecord,
    k: usize,
    (locus, contig): (&crate::catalog::LocusSpec, Option<i32>),
    is_left: bool,
) -> bool {
    let k_i64 = i64::try_from(k).unwrap_or(0);
    !read.is_unmapped()
        && contig.is_none_or(|c| read.ref_id == c)
        && if is_left {
            read.pos0 >= 0
                && (read.pos0 - (i64::try_from(locus.start0).unwrap_or(0) - k_i64)).abs() <= 4
        } else {
            read.end0 > 0
                && (read.end0 - (i64::try_from(locus.end).unwrap_or(0) + k_i64)).abs() <= 4
        }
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

/// The read-end piece length (`>= min_short_anchor_bp`) whose flank-vs-repeat score is best, if
/// it reaches `terminal_anchor.min_llr`, holds at most `extra_mismatches` past the `k / 12` cap,
/// and is trusted as the Hamming path trusts a piece (not locus repeat; mapped end agrees or the
/// flank is non-periodic). Only reached when the mismatch cap and the exact seed both fail.
fn scored_terminal_anchor(
    (seq, qual): (&[u8], &[u8]),
    (flank, read): (&[u8], &RawReadRecord),
    ctx: AnchorCtx<'_>,
    is_left: bool,
) -> Option<(usize, usize)> {
    let (locus, p, _, contig) = ctx;
    let min_llr = p.terminal_anchor.min_llr?;
    let max_k = flank.len().min(p.terminal_anchor.max_bp).min(seq.len());
    if qual.len() != seq.len() || max_k < p.min_short_anchor_bp {
        return None;
    }
    let unit = usize::try_from(locus.primary_motif_len).unwrap_or(1);
    let llrs = end_side_llrs((seq, qual), flank, (unit, max_k, is_left), p);
    let (k, &best) = llrs
        .iter()
        .enumerate()
        .skip(p.min_short_anchor_bp)
        .max_by(|a, b| a.1.total_cmp(b.1))?;
    let (q, f, pos) = if is_left {
        (&seq[..k], &flank[flank.len() - k..], k)
    } else {
        (&seq[seq.len() - k..], &flank[..k], seq.len() - k)
    };
    #[expect(
        clippy::integer_division,
        reason = "the Hamming path's 1 per 12 bp, plus the extra"
    )]
    let cap = k / 12 + p.terminal_anchor.extra_mismatches;
    (best >= min_llr
        && hamming_within(q, f, cap).is_some()
        && !repeat_flag(f, (usize::from(is_left), k), ctx)
        && (coord_agrees(read, k, (locus, contig), is_left) || is_non_periodic_flank(f)))
    .then_some((pos, k))
}

#[cfg(test)]
#[path = "fragment_anchor_terminal_tests.rs"]
mod tests;
