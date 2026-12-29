//! Per-fragment `k`-mer hits of the short-read mutation caller, folded into locus counts.

use rustc_hash::FxHashMap;

use crate::genotype::adapters::AdapterParams;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::types::{AssayMode, RawReadRecord};
use crate::num::usize_to_f64;
use crate::repeat_mut::short_index::{
    NUM_RUN_BUCKETS, RoleOverlay, ShortKmerRole, ShortRepeatMutIndex,
};
use crate::repeat_mut::short_tpl::score_mutant_roles;
use crate::seq::for_each_canonical_kmer;

const MIN_MIN_BASE_QUAL: u8 = 20;

#[derive(Default)]
struct FragTally {
    bnd_max_q: Vec<u8>,
    mut_max_q: Vec<u8>,
    mut_strands: Vec<u8>,
    wt_max_q: Vec<u8>,
    interior_wt_max_q: Vec<u8>,
    wt_strands: Vec<u8>,
    minus_max_q: Vec<u8>,
    ctrl_plus_q: [u8; NUM_RUN_BUCKETS],
    ctrl_wt_q: [u8; NUM_RUN_BUCKETS],
}

impl FragTally {
    fn clear(&mut self) {
        for v in [
            &mut self.bnd_max_q,
            &mut self.mut_max_q,
            &mut self.mut_strands,
            &mut self.wt_max_q,
            &mut self.interior_wt_max_q,
            &mut self.wt_strands,
            &mut self.minus_max_q,
        ] {
            v.fill(0);
        }
        self.ctrl_plus_q = [0; NUM_RUN_BUCKETS];
        self.ctrl_wt_q = [0; NUM_RUN_BUCKETS];
    }

    fn new(n_bnd: usize, n_hyp: usize) -> Self {
        Self {
            bnd_max_q: vec![0; n_bnd],
            mut_max_q: vec![0; n_hyp],
            mut_strands: vec![0; n_hyp],
            wt_max_q: vec![0; n_hyp],
            interior_wt_max_q: vec![0; n_hyp],
            wt_strands: vec![0; n_hyp],
            minus_max_q: vec![0; n_hyp],
            ctrl_plus_q: [0; NUM_RUN_BUCKETS],
            ctrl_wt_q: [0; NUM_RUN_BUCKETS],
        }
    }
}

/// Fragments per hypothesis and boundary, and the library's read length and strand share.
pub(super) struct LocusTallySummary {
    pub(super) bnd_counts: Vec<u32>,
    pub(super) mut_counts: Vec<u32>,
    pub(super) fwd_counts: Vec<u32>,
    pub(super) rev_counts: Vec<u32>,
    pub(super) wt_counts: Vec<u32>,
    pub(super) interior_wt_counts: Vec<u32>,
    pub(super) wt_fwd_counts: Vec<u32>,
    pub(super) wt_rev_counts: Vec<u32>,
    pub(super) minus_counts: Vec<u32>,
    pub(super) ctrl_plus: [u32; NUM_RUN_BUCKETS],
    pub(super) ctrl_wt: [u32; NUM_RUN_BUCKETS],
    pub(super) mean_read_len: f64,
    pub(super) locus_p_fwd: f64,
}

impl LocusTallySummary {
    /// No counts yet: a 150 bp read length and even strands until reads say otherwise.
    fn zeroed(n_bnd: usize, n_hyp: usize) -> Self {
        Self {
            bnd_counts: vec![0; n_bnd],
            mut_counts: vec![0; n_hyp],
            fwd_counts: vec![0; n_hyp],
            rev_counts: vec![0; n_hyp],
            wt_counts: vec![0; n_hyp],
            interior_wt_counts: vec![0; n_hyp],
            wt_fwd_counts: vec![0; n_hyp],
            wt_rev_counts: vec![0; n_hyp],
            minus_counts: vec![0; n_hyp],
            ctrl_plus: [0; NUM_RUN_BUCKETS],
            ctrl_wt: [0; NUM_RUN_BUCKETS],
            mean_read_len: 150.0,
            locus_p_fwd: 0.5,
        }
    }
}

fn trim_adapters<'a>(
    seq: &'a [u8],
    quals: &'a [u8],
    (is_rev, adapters): (bool, &AdapterParams),
) -> (&'a [u8], &'a [u8]) {
    let ((start, _), (end, _)) = adapters.span(seq, is_rev);
    let cs = &seq[start..end];
    let cq = if quals.len() >= end {
        &quals[start..end]
    } else {
        &[]
    };
    (cs, cq)
}

fn fill_window_min_quals(quals: &[u8], seq_len: usize, k: usize, out: &mut Vec<u8>) {
    out.clear();
    if seq_len < k {
        return;
    }
    for start in 0..=(seq_len - k) {
        let min_q = if quals.len() >= seq_len {
            quals[start..start + k].iter().copied().min().unwrap_or(0)
        } else {
            30
        };
        out.push(min_q);
    }
}

fn record_mut_hit(tally: &mut FragTally, hi: usize, q_win: u8, phys_rc: bool) {
    tally.mut_max_q[hi] = tally.mut_max_q[hi].max(q_win);
    if q_win >= MIN_MIN_BASE_QUAL {
        tally.mut_strands[hi] |= if phys_rc { 0b10 } else { 0b01 };
    }
}

fn accumulate_read_kmers(
    (idx, kmer_roles): (&ShortRepeatMutIndex, &RoleOverlay<'_>),
    read_ctx: (&[u8], bool),
    win_quals: &[u8],
    tally: &mut FragTally,
    mut_buf: &mut Vec<(u16, usize, bool)>,
) {
    let (clean_seq, is_rev) = read_ctx;
    for_each_canonical_kmer(clean_seq, idx.k, |pos, km, read_is_rc| {
        let Some(roles) = kmer_roles.get(km) else {
            return;
        };
        let q_win = win_quals.get(pos).copied().unwrap_or(0);
        let bank = (idx.templates.as_slice(), &idx.flanks);
        let best_sc = score_mutant_roles(roles, clean_seq, (pos, idx.k), bank, mut_buf);
        for &(hyp_idx, sc, tpl_rc) in mut_buf.iter() {
            if best_sc.is_none_or(|b| sc >= b) {
                record_mut_hit(tally, usize::from(hyp_idx), q_win, tpl_rc ^ is_rev);
            }
        }
        for &role in roles {
            match role {
                ShortKmerRole::Boundary(g) => {
                    let s = &mut tally.bnd_max_q[usize::from(g)];
                    *s = (*s).max(q_win);
                }
                ShortKmerRole::Mutant { .. } => {}
                ShortKmerRole::HeadMutant { hyp_idx, idx_is_rc } => {
                    let phys_rc = (read_is_rc ^ idx_is_rc) ^ is_rev;
                    record_mut_hit(tally, usize::from(hyp_idx), q_win, phys_rc);
                }
                ShortKmerRole::WildType {
                    hyp_idx,
                    idx_is_rc,
                    interior,
                } => {
                    let hi = usize::from(hyp_idx);
                    tally.wt_max_q[hi] = tally.wt_max_q[hi].max(q_win);
                    if interior {
                        tally.interior_wt_max_q[hi] = tally.interior_wt_max_q[hi].max(q_win);
                    }
                    if q_win >= MIN_MIN_BASE_QUAL {
                        let phys_rc = (read_is_rc ^ idx_is_rc) ^ is_rev;
                        tally.wt_strands[hi] |= if phys_rc { 0b10 } else { 0b01 };
                    }
                }
                ShortKmerRole::MinusSlip(h) => {
                    let s = &mut tally.minus_max_q[usize::from(h)];
                    *s = (*s).max(q_win);
                }
                ShortKmerRole::ControlPlus(b) => {
                    let bi = usize::from(b).min(NUM_RUN_BUCKETS - 1);
                    tally.ctrl_plus_q[bi] = tally.ctrl_plus_q[bi].max(q_win);
                }
                ShortKmerRole::ControlWt(b) => {
                    let bi = usize::from(b).min(NUM_RUN_BUCKETS - 1);
                    tally.ctrl_wt_q[bi] = tally.ctrl_wt_q[bi].max(q_win);
                }
            }
        }
    });
}

/// The retained reads' indices grouped by fragment (`qname`): fragments in first-seen order, each
/// one's reads in input order, plus the fragment number of every entry.
fn reads_by_fragment(reads: &[RawReadRecord], assay: AssayMode, k: usize) -> Vec<(usize, usize)> {
    let mut frag_of: FxHashMap<&[u8], usize> = FxHashMap::default();
    let mut order: Vec<(usize, usize)> = Vec::new();
    for (i, r) in reads.iter().enumerate() {
        if SampleProfile::should_retain_read(r, assay) && !r.is_supplementary() && r.seq.len() >= k
        {
            let next = frag_of.len();
            order.push((*frag_of.entry(r.qname.as_slice()).or_insert(next), i));
        }
    }
    order.sort_unstable();
    order
}

/// Counts each fragment once per hypothesis. A fragment is folded into the counts before the next
/// one starts, so the per-hypothesis scratch (3,355 hypotheses for `MUC1`) exists once, not once
/// per fragment.
pub(super) fn tally_fragments(
    (idx, kmer_roles): (&ShortRepeatMutIndex, &RoleOverlay<'_>),
    reads: &[RawReadRecord],
    (assay, adapters): (AssayMode, &AdapterParams),
) -> LocusTallySummary {
    let n_bnd = idx.num_boundary_groups;
    let n_hyp = idx.hypotheses.len();
    let (mut win_quals, mut mut_buf) = (Vec::new(), Vec::new());
    let mut out = LocusTallySummary::zeroed(n_bnd, n_hyp);
    let (mut total_bp, mut fwd_r, mut rev_r) = (0_usize, 0_usize, 0_usize);
    let mut tally = FragTally::new(n_bnd, n_hyp);

    let order = reads_by_fragment(reads, assay, idx.k);
    for frag in order.chunk_by(|a, b| a.0 == b.0) {
        tally.clear();
        for r in frag.iter().map(|&(_, i)| &reads[i]) {
            // Template (fragment) strand: R2 reads the opposite strand, so overlapping mates of
            // one fragment count once on its strand (#27).
            let tpl_rev = r.is_reverse() ^ r.is_second_in_pair();
            if tpl_rev {
                rev_r += 1;
            } else {
                fwd_r += 1;
            }
            let (seq, quals) = trim_adapters(&r.seq, &r.qual, (r.is_reverse(), adapters));
            total_bp += seq.len();
            fill_window_min_quals(quals, seq.len(), idx.k, &mut win_quals);
            accumulate_read_kmers(
                (idx, kmer_roles),
                (seq, tpl_rev),
                &win_quals,
                &mut tally,
                &mut mut_buf,
            );
        }
        fold_fragment(&tally, &mut out);
    }
    if !order.is_empty() {
        out.mean_read_len = usize_to_f64(total_bp) / usize_to_f64(order.len());
    }
    if fwd_r + rev_r >= 8 {
        out.locus_p_fwd = (usize_to_f64(fwd_r) + 1.0) / (usize_to_f64(fwd_r + rev_r) + 2.0);
    }
    out
}

/// Adds one fragment's hits at `MIN_MIN_BASE_QUAL` or better to the locus counts.
fn fold_fragment(t: &FragTally, out: &mut LocusTallySummary) {
    for (g, &q) in t.bnd_max_q.iter().enumerate() {
        if q >= MIN_MIN_BASE_QUAL {
            out.bnd_counts[g] += 1;
        }
    }
    for h in 0..out.mut_counts.len() {
        if t.mut_max_q[h] >= MIN_MIN_BASE_QUAL {
            out.mut_counts[h] += 1;
            out.fwd_counts[h] += u32::from((t.mut_strands[h] & 0b01) != 0);
            out.rev_counts[h] += u32::from((t.mut_strands[h] & 0b10) != 0);
        }
        if t.wt_max_q[h] >= MIN_MIN_BASE_QUAL {
            out.wt_counts[h] += 1;
            out.wt_fwd_counts[h] += u32::from((t.wt_strands[h] & 0b01) != 0);
            out.wt_rev_counts[h] += u32::from((t.wt_strands[h] & 0b10) != 0);
        }
        if t.interior_wt_max_q[h] >= MIN_MIN_BASE_QUAL {
            out.interior_wt_counts[h] += 1;
        }
        if t.minus_max_q[h] >= MIN_MIN_BASE_QUAL {
            out.minus_counts[h] += 1;
        }
    }
    for b in 0..NUM_RUN_BUCKETS {
        if t.ctrl_plus_q[b] >= MIN_MIN_BASE_QUAL {
            out.ctrl_plus[b] += 1;
        }
        if t.ctrl_wt_q[b] >= MIN_MIN_BASE_QUAL {
            out.ctrl_wt[b] += 1;
        }
    }
}
