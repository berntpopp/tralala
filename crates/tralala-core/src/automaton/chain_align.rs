//! Alignment of motif chains (one symbol per repeat unit): bit-parallel distances for the medoid
//! guide and a banded, exact alignment of a read's chain to that guide.
//!
//! Edit costs: insertion or deletion of a unit `1`; a substitution `3`, or `2` at a `lone` guide
//! slot. A substitution never beats the gap pair (`2`), so the distance of two chains is their
//! indel distance `m + n - 2 LCS`.

use std::collections::BTreeMap;

/// A chain compiled for [`Self::distance`]: per symbol, the bit mask of its positions.
pub(super) struct ChainPattern {
    len: usize,
    words: usize,
    row_of: BTreeMap<u16, usize>,
    /// `words` words per symbol, plus a last all-zero row for symbols the chain lacks.
    masks: Vec<u64>,
}

impl ChainPattern {
    pub(super) fn new(chain: &[u16]) -> Self {
        let words = chain.len().div_ceil(64);
        let mut row_of = BTreeMap::new();
        for &u in chain {
            let next = row_of.len();
            row_of.entry(u).or_insert(next);
        }
        let mut masks = vec![0_u64; (row_of.len() + 1) * words];
        for (i, u) in chain.iter().enumerate() {
            masks[row_of[u] * words + (i >> 6)] |= 1 << (i & 63);
        }
        Self {
            len: chain.len(),
            words,
            row_of,
            masks,
        }
    }

    /// Unit insertions and deletions between the chain and `other`: Hyyro's bit-parallel LCS,
    /// one add-with-carry pass per symbol of `other`. `v` is scratch.
    pub(super) fn distance(&self, other: &[u16], v: &mut Vec<u64>) -> u32 {
        v.clear();
        v.resize(self.words, u64::MAX);
        for u in other {
            let row = self.row_of.get(u).map_or(self.row_of.len(), |&r| r);
            let mask = &self.masks[row * self.words..][..self.words];
            let mut carry = false;
            for (vw, &m) in v.iter_mut().zip(mask) {
                let (sum, c1) = vw.overflowing_add(*vw & m);
                let (sum, c2) = sum.overflowing_add(u64::from(carry));
                carry = c1 || c2;
                *vw = sum | (*vw & !m);
            }
        }
        // Bits past the chain's end never clear: no mask has them.
        let lcs: usize = v.iter().map(|w| w.count_zeros() as usize).sum();
        u32::try_from(self.len + other.len() - 2 * lcs).unwrap_or(u32::MAX)
    }
}

const DIAG: u8 = 0;
const SKIP_READ: u8 = 1;
const SKIP_GUIDE: u8 = 2;

/// Maps read units to guide slots; a substitution costs `3`, or `2` (a gap pair) at a `lone`
/// slot: at `3` all reads gapped around the medoid guide's lone noise unit, leaving its own
/// error the slot's only vote (`FAME1` `TGAAA` in a `TAAAA` tract, #88).
///
/// Only the diagonals an optimal path can touch are filled: with distance `d`, a path that
/// strays `x` diagonals outside those of the two corners costs at least `|n - m| + 2x`. Every
/// cell on an optimal path, and so every tie-break of the traceback, is as in the full table.
pub(super) fn align_chain_to_guide(
    read_chain: &[u16],
    (guide, pattern): (&[u16], &ChainPattern),
    lone: &[bool],
) -> Vec<Option<usize>> {
    let (rows, cols) = (read_chain.len(), guide.len());
    if rows == 0 || cols == 0 {
        return vec![None; rows];
    }
    let dist = pattern.distance(read_chain, &mut Vec::new()) as usize;
    let stray = dist.saturating_sub(rows.abs_diff(cols)) >> 1;
    // Guide columns of row `i`: `i - left ..= i + right`, clipped to `0..=cols`.
    let left = rows.saturating_sub(cols) + stray;
    let right = cols.saturating_sub(rows) + stray;
    let ops = fill_band(read_chain, guide, lone, (left, right));

    let width = left + right + 1;
    let mut mapping = vec![None; rows];
    let (mut i, mut j) = (rows, cols);
    while i > 0 || j > 0 {
        match ops[i * width + j + left - i] {
            DIAG => {
                mapping[i - 1] = Some(j - 1);
                i -= 1;
                j -= 1;
            }
            SKIP_READ => i -= 1,
            _ => j -= 1,
        }
    }
    mapping
}

/// The traceback operations of the band, row by row; cell `(i, j)` sits at column `j - i + left`.
fn fill_band(
    read_chain: &[u16],
    guide: &[u16],
    lone: &[bool],
    (left, right): (usize, usize),
) -> Vec<u8> {
    const OUTSIDE: u32 = u32::MAX >> 1;
    let (rows, cols, width) = (read_chain.len(), guide.len(), left + right + 1);
    let mut ops = vec![SKIP_GUIDE; (rows + 1) * width];
    // `prev[x + 1]` and `cur[x + 1]` hold band column `x`; both ends stay `OUTSIDE`.
    let mut prev = vec![OUTSIDE; width + 2];
    for j in 0..=right.min(cols) {
        prev[j + left + 1] = u32::try_from(j).unwrap_or(OUTSIDE);
    }
    let mut cur = vec![OUTSIDE; width + 2];
    for (i, &ru) in (1_usize..).zip(read_chain) {
        cur.fill(OUTSIDE);
        for j in i.saturating_sub(left)..=(i + right).min(cols) {
            let x = j + left - i;
            // One row down on the same guide column is one band column right.
            let up = prev[x + 2] + 1;
            let gap = cur[x] + 1;
            let diag = match j.checked_sub(1) {
                Some(g) if guide[g] == ru => prev[x + 1],
                Some(g) => prev[x + 1] + if lone.get(g) == Some(&true) { 2 } else { 3 },
                None => OUTSIDE,
            };
            let (cost, op) = if diag <= up && diag <= gap {
                (diag, DIAG)
            } else if up <= gap {
                (up, SKIP_READ)
            } else {
                (gap, SKIP_GUIDE)
            };
            cur[x + 1] = cost;
            ops[i * width + x] = op;
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    ops
}

#[cfg(test)]
#[path = "chain_align_reference.rs"]
pub(super) mod reference;

#[cfg(test)]
#[path = "chain_align_tests.rs"]
mod tests;
