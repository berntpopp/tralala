//! Heterozygous flank `SNV`s of the spanning long reads, for the phaser.
//!
//! The pileup is streamed: each read's `CIGAR` is walked once into the per-position counts and
//! once more at the few chosen sites, so no base is held per read (a 10,000-read targeted locus
//! would otherwise hold 16 bytes per flank base of every read).

use super::SpanningLongObs;
use crate::catalog::LocusSpec;
use crate::genotype::types::{LocusRefContext, RawReadRecord};
use crate::num::u32_to_f64;
use crate::seq::base_to_2bit;

const MAX_PHASE_SNVS: usize = 8;
const FLANK_PILEUP_RADIUS_BP: u64 = 20_000;
/// Base quality a flank base needs, and that of a base without one.
const MIN_BASE_Q: u8 = 15;
const MISSING_BASE_Q: u8 = 30;

/// Per-site `(forward, reverse)` read counts indexed by 2-bit base.
type StrandCounts = ([u32; 4], [u32; 4]);

fn is_homopolymer_in_window(gpos: u64, ref_ctx: &LocusRefContext) -> bool {
    if gpos < ref_ctx.win_start0 + 3 || gpos + 4 > ref_ctx.win_end0 {
        return false;
    }
    let idx = usize::try_from(gpos - ref_ctx.win_start0).unwrap_or(0);
    let win = &ref_ctx.ref_window[idx - 3..=idx + 3];
    let center = win[3];
    let left_same = win[..3].iter().rev().take_while(|&&b| b == center).count();
    let right_same = win[4..].iter().take_while(|&&b| b == center).count();
    left_same + 1 + right_same >= 4
}

/// Calls `f(genomic position, 2-bit base)` for each aligned base of `read` of quality at least
/// [`MIN_BASE_Q`] in the window `win` (both ends included) outside the half-open `excl`, in
/// ascending position.
fn for_each_flank_base(
    read: &RawReadRecord,
    (excl_l, excl_r): (u64, u64),
    (min_g, max_g): (u64, u64),
    mut f: impl FnMut(u64, u8),
) {
    if read.is_unmapped() || read.pos0 < 0 {
        return;
    }
    let mut r_cur = u64::try_from(read.pos0).unwrap_or(0);
    let mut q_cur = 0_usize;
    let sides = [
        (min_g, excl_l.min(max_g + 1)),
        (excl_r.max(min_g), max_g + 1),
    ];
    for &raw in &read.cigar_ops {
        let len = (raw >> 4) as usize;
        match raw & 0xF {
            0 | 7 | 8 => {
                let end = r_cur + len as u64;
                for (lo, hi) in sides.map(|(lo, hi)| (lo.max(r_cur), hi.min(end))) {
                    if lo >= hi {
                        continue;
                    }
                    let skip = usize::try_from(lo - r_cur).unwrap_or(usize::MAX);
                    let from = q_cur.saturating_add(skip);
                    let seq = read.seq.get(from..).unwrap_or(&[]);
                    let quals = read.qual.get(from..).unwrap_or(&[]).iter().copied();
                    let quals = quals.chain(std::iter::repeat(MISSING_BASE_Q));
                    for ((gp, &b), q) in (lo..hi).zip(seq).zip(quals) {
                        if q >= MIN_BASE_Q
                            && let Some(b2) = base_to_2bit(b)
                        {
                            f(gp, b2);
                        }
                    }
                }
                r_cur = end;
                q_cur += len;
            }
            1 | 4 => q_cur += len,
            2 | 3 => r_cur += len as u64,
            _ => {}
        }
    }
}

fn select_phase_snv_candidates(
    pileup: impl IntoIterator<Item = (u64, StrandCounts)>,
    ref_ctx: &LocusRefContext,
) -> Vec<(u64, u8, u8, u32)> {
    let mut candidates = Vec::new();
    for (gp, (fwd, rev)) in pileup {
        if is_homopolymer_in_window(gp, ref_ctx) {
            continue;
        }
        let cnts = [
            fwd[0] + rev[0],
            fwd[1] + rev[1],
            fwd[2] + rev[2],
            fwd[3] + rev[3],
        ];
        let mut order = [0_u8, 1, 2, 3];
        order.sort_by_key(|&b| std::cmp::Reverse(cnts[usize::from(b)]));
        let (maj_b, min_b) = (order[0], order[1]);
        let (i_maj, i_min) = (usize::from(maj_b), usize::from(min_b));
        let (c_maj, c_min) = (cnts[i_maj], cnts[i_min]);
        let tot = c_maj + c_min;
        let fwd_tot = fwd[i_maj] + fwd[i_min];
        let rev_tot = rev[i_maj] + rev[i_min];
        let strand_ok = !(fwd_tot >= 2 && rev_tot >= 2) || (fwd[i_min] >= 1 && rev[i_min] >= 1);
        if tot >= 6 && c_min >= 3 && strand_ok {
            let maf = u32_to_f64(c_min) / u32_to_f64(tot);
            if (0.20..=0.80).contains(&maf) {
                candidates.push((gp, maj_b, min_b, c_min));
            }
        }
    }
    candidates.sort_by(|a, b| b.3.cmp(&a.3).then_with(|| a.0.cmp(&b.0)));
    candidates.truncate(MAX_PHASE_SNVS);
    candidates
}

/// The reference span `[start, end)` of a placed read, from its `CIGAR`.
fn placed_span(r: &RawReadRecord) -> Option<(u64, u64)> {
    let start = u64::try_from(r.pos0).ok().filter(|_| !r.is_unmapped())?;
    let on_ref = r
        .cigar_ops
        .iter()
        .filter(|&&c| matches!(c & 0xF, 0 | 2 | 3 | 7 | 8));
    Some((
        start,
        start + on_ref.map(|&c| u64::from(c >> 4)).sum::<u64>(),
    ))
}

/// Dense per-position `(fwd, rev)` base counts from genomic `lo`, over the part of the flank
/// window `win` the observed reads are placed on.
fn dense_strand_pileup(
    reads: &[RawReadRecord],
    obs: &[SpanningLongObs],
    (excl, win): ((u64, u64), (u64, u64)),
) -> (u64, Vec<StrandCounts>) {
    let spans = || obs.iter().filter_map(|o| placed_span(&reads[o.read_idx]));
    let lo = spans().map(|s| s.0).min().unwrap_or(0).max(win.0);
    let hi = spans().map(|s| s.1).max().unwrap_or(0).min(win.1 + 1);
    let span = usize::try_from(hi.saturating_sub(lo)).unwrap_or(0);
    let mut pileup = vec![([0_u32; 4], [0_u32; 4]); span];
    for o in obs {
        let r = &reads[o.read_idx];
        let is_rev = r.is_reverse();
        for_each_flank_base(r, excl, win, |gp, b2| {
            let slot = usize::try_from(gp - lo).ok();
            if let Some(strands) = slot.and_then(|i| pileup.get_mut(i)) {
                let counts = if is_rev {
                    &mut strands.1
                } else {
                    &mut strands.0
                };
                counts[usize::from(b2)] += 1;
            }
        });
    }
    (lo, pileup)
}

/// Identifies up to `8` informative heterozygous flank `SNV`s (`minor >= 3`, `MAF in 0.20..=0.80`,
/// and both-strand minor support when both strands cover the site) and populates `obs[i].snv_calls`.
pub(crate) fn populate_flank_snv_calls(
    reads: &[RawReadRecord],
    obs: &mut [SpanningLongObs],
    locus: &LocusSpec,
    ref_ctx: &LocusRefContext,
) {
    if obs.len() < 6 {
        return;
    }
    let excl = (locus.start0.saturating_sub(30), locus.end + 30);
    let win = (
        locus.start0.saturating_sub(FLANK_PILEUP_RADIUS_BP),
        locus.end + FLANK_PILEUP_RADIUS_BP,
    );
    let (lo, pileup) = dense_strand_pileup(reads, obs, (excl, win));
    // Ascending `gp`, covered sites only.
    let covered = (lo..)
        .zip(pileup)
        .filter(|(_, (f, r))| f.iter().chain(r).any(|&c| c > 0));
    let candidates = select_phase_snv_candidates(covered, ref_ctx);
    for o in obs {
        o.snv_calls = (candidates.iter())
            .map(|&(gp, maj_b, min_b, _)| {
                let mut call = None;
                for_each_flank_base(&reads[o.read_idx], excl, (gp, gp), |_, b| {
                    call = (b == maj_b || b == min_b).then(|| u8::from(b == min_b));
                });
                call
            })
            .collect();
    }
}
