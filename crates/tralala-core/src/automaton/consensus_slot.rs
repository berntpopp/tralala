//! One consensus unit slot: the observed unit slices mapped to it and their base vote.

use crate::catalog::UnitDef;
use crate::num::{f64_to_u32_clamped, usize_to_f64};
use crate::seq::base_to_2bit;

/// Votes of the observed slices of one length.
#[derive(Debug, Clone)]
struct LenVotes {
    len: usize,
    /// Mean-quality weight, to pick the modal unit length.
    weight: f64,
    /// Per position: quality-weighted `A`/`C`/`G`/`T` votes and the best voting quality.
    cols: Vec<([u32; 4], u32)>,
}

#[derive(Debug, Default, Clone)]
pub(super) struct UnitPileupSlot {
    /// Votes per observed slice length, in first-seen order.
    len_votes: Vec<LenVotes>,
    /// Votes per local `UnitDef` index for template tie-breaking.
    unit_votes: Vec<u32>,
}

impl UnitPileupSlot {
    pub(super) fn new(num_units: usize) -> Self {
        Self {
            len_votes: Vec::new(),
            unit_votes: vec![0; num_units],
        }
    }

    pub(super) fn record(&mut self, u_idx: usize, seq: &[u8], quals: &[u8]) {
        if let Some(v) = self.unit_votes.get_mut(u_idx) {
            *v += 1;
        }
        let w_sum: u32 = quals.iter().map(|&q| u32::from(q.max(5))).sum();
        let mean_w = f64::from(w_sum) / usize_to_f64(seq.len().max(1));
        let known = self.len_votes.iter().position(|v| v.len == seq.len());
        let i = known.unwrap_or(self.len_votes.len());
        if known.is_none() {
            self.len_votes.push(LenVotes {
                len: seq.len(),
                weight: 0.0,
                cols: vec![([0; 4], 0); seq.len()],
            });
        }
        let votes = &mut self.len_votes[i];
        votes.weight += mean_w;
        for (pos, (&b, col)) in seq.iter().zip(&mut votes.cols).enumerate() {
            if let Some(bi) = base_to_2bit(b) {
                let q = u32::from(quals.get(pos).copied().unwrap_or(30).max(5));
                col.0[usize::from(bi)] += q;
                col.1 = col.1.max(q);
            }
        }
    }

    /// The slot's unit by quality-weighted base votes. The template base adds `1`; at a lone
    /// long-read noise slot (`tie_to_template`) also the reads of another length and just under
    /// the best vote, so the noise needs a read majority (two-read `CANVAS_RFC1` `AAAGG`, #88).
    pub(super) fn consensus(
        &self,
        units: &[UnitDef],
        fallback_u: usize,
        tie_to_template: bool,
    ) -> (Vec<u8>, Vec<u8>) {
        let mut best_u = fallback_u.min(units.len().saturating_sub(1));
        let mut best_votes = self.unit_votes.get(best_u).copied().unwrap_or(0);
        for (idx, &votes) in self.unit_votes.iter().enumerate() {
            if votes > best_votes {
                best_votes = votes;
                best_u = idx;
            }
        }
        let tmpl = &units[best_u].seq;
        let mut modal_len = tmpl.len();
        let mut best_lw = (-1.0_f64, 0_usize);
        for &LenVotes { len, weight, .. } in &self.len_votes {
            let key = (weight, usize::from(len == tmpl.len()));
            if key
                .0
                .total_cmp(&best_lw.0)
                .then_with(|| key.1.cmp(&best_lw.1))
                .is_gt()
            {
                best_lw = key;
                modal_len = len;
            }
        }

        let off_len = self.len_votes.iter().map(|v| v.weight).sum::<f64>() - best_lw.0.max(0.0);
        let tie = tie_to_template.then(|| f64_to_u32_clamped(off_len));
        (0..modal_len)
            .map(|pos| self.vote_base(pos, (modal_len, tmpl), tie))
            .unzip()
    }

    /// Base and Phred at `pos` of the `modal_len` votes; `tie`: the long-read off-length weight.
    fn vote_base(
        &self,
        pos: usize,
        (modal_len, tmpl): (usize, &[u8]),
        tie: Option<u32>,
    ) -> (u8, u8) {
        let (mut base_w, top_q) = (self.len_votes.iter())
            .find(|v| v.len == modal_len)
            .map_or(([0; 4], 0), |v| v.cols[pos]);
        let tmpl_bi = tmpl
            .get(pos)
            .and_then(|&b| base_to_2bit(b))
            .map(usize::from);
        if let Some(bi) = tmpl_bi {
            base_w[bi] += 1;
        }
        let mut pick_w = base_w;
        if let (Some(bi), Some(off)) = (tmpl_bi, tie) {
            pick_w[bi] += top_q.saturating_sub(2) + off;
        }
        let win_i = argmax_base(pick_w);
        (b"ACGT"[win_i], vote_quality(base_w, win_i))
    }
}

/// Index of the heaviest base (`A`, `C`, `G`, `T`; the first on a tie).
fn argmax_base(w: [u32; 4]) -> usize {
    (1..4).fold(0, |best, i| if w[i] > w[best] { i } else { best })
}

/// Phred of base `i`'s vote margin over the other bases (`10..=93`).
fn vote_quality(weights: [u32; 4], i: usize) -> u8 {
    let runner_up = weights.iter().sum::<u32>().saturating_sub(weights[i]);
    let net_q = weights[i].saturating_sub(runner_up).clamp(10, 93);
    u8::try_from(net_q).unwrap_or(93)
}
