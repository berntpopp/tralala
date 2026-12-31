//! A repeat length read off the flank bases *outside* the tract's edges.
//!
//! The span between an enclosing read's two junctions is often one base off where the flank
//! continues the motif, so a length that is not a whole number of units is believed only when
//! exact flank words some bases away from both junctions show it too (real HG002: 31 of 38
//! part-unit lengths taken from the junctions alone were wrong).

use crate::genotype::mc_split::McSplitParams;
use crate::genotype::types::LocusRefContext;
use crate::num::usize_to_f64;

/// Bases of the exact flank word on each side.
const WORD_BP: usize = 12;
/// Bases between a junction and its flank word: past the reach of a misplaced junction.
const GAP_BP: usize = 5;
/// Farthest a word may lie from where the junction puts it.
const SLACK_BP: usize = 8;

/// The tract length of a read `seq` with junctions `(le, rs)`: the distance of its two flank
/// words less [`GAP_BP`] on each side. `None` when a word is absent, or found twice.
pub(super) fn flank_span_bp(
    seq: &[u8],
    (le, rs): (usize, usize),
    (start0, end): (u64, u64),
    ref_ctx: &LocusRefContext,
) -> Option<u32> {
    let off = |x: u64| usize::try_from(x.checked_sub(ref_ctx.win_start0)?).ok();
    let (ls, re) = (off(start0)?, off(end)?);
    let w = &ref_ctx.ref_window;
    let left = w.get(ls.checked_sub(GAP_BP + WORD_BP)?..ls - GAP_BP)?;
    let right = w.get(re + GAP_BP..re + GAP_BP + WORD_BP)?;
    let l = find_once(seq, left, le.checked_sub(GAP_BP + WORD_BP)?)? + WORD_BP;
    let r = find_once(seq, right, rs + GAP_BP)?;
    u32::try_from(r.checked_sub(l + 2 * GAP_BP)?).ok()
}

/// The only place within [`SLACK_BP`] of `at` where `seq` holds `word`.
fn find_once(seq: &[u8], word: &[u8], at: usize) -> Option<usize> {
    let mut hits = (at.saturating_sub(SLACK_BP)..=at + SLACK_BP)
        .filter(|&i| seq.get(i..i + word.len()).is_some_and(|s| s == word));
    hits.next().filter(|_| hits.next().is_none())
}

/// The flank-confirmed length of each allele called `(branch, units)`, where `votes` of it (its
/// reads' [`flank_span_bp`]) agree: the length most of them show, or for two alleles of one count the two lengths they split
/// into, each with `min_reads` reads and `min_share` of them (shorter first).
pub(crate) fn confirmed_lengths(
    called: &[(usize, u32)],
    votes: impl Fn((usize, u32)) -> Vec<u32>,
    q: &McSplitParams,
) -> Vec<Option<u32>> {
    let at = |i: usize| {
        let slot = called[i];
        let twin = called[..i].iter().filter(|&&s| s == slot).count();
        let shared = called.iter().filter(|&&s| s == slot).count() > 1;
        let modes = modes(votes(slot));
        let total: usize = modes.iter().map(|m| m.1).sum();
        let enough =
            |n: usize| n >= q.min_reads && usize_to_f64(n) >= q.min_share * usize_to_f64(total);
        match modes[..] {
            [(a, _), (b, n), ..] if shared && q.min_reads > 0 && enough(n) => {
                Some(if twin == 0 { a.min(b) } else { a.max(b) })
            }
            [(a, n), ..] if q.min_reads > 0 && n >= q.min_reads && 2 * n > total => Some(a),
            _ => None,
        }
    };
    (0..called.len()).map(at).collect()
}

/// `(length, reads)` of `bp`, most reads first (then shortest).
fn modes(mut bp: Vec<u32>) -> Vec<(u32, usize)> {
    bp.sort_unstable();
    let mut out: Vec<(u32, usize)> = bp
        .chunk_by(|a, b| a == b)
        .map(|c| (c[0], c.len()))
        .collect();
    out.sort_by_key(|&(_, n)| std::cmp::Reverse(n));
    out
}
