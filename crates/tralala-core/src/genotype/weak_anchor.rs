//! Weak anchors (`WS-2B`): an in-repeat mate's end may hold a flank piece shorter than
//! `min_anchor_bp`. Instead of a hard accept/reject, each end is weighed as flank against repeat
//! by its base likelihoods, so a read with 3 bp of flank and 148 bp of repeat bounds the allele
//! (EH's flanking-read model does the same by alignment).

use crate::catalog::LocusSpec;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::AnchoredIrrFrag;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{LocusRefContext, RawReadRecord};
use crate::num::usize_to_f64;
use crate::seq::{normalize_base, revcomp_bytes};

/// Flank-vs-repeat log-likelihood ratios of a read's ends: `.0[a]` reads its first `a` bases as
/// the left flank's last `a`, `.1[b]` its last `b` as the right flank's first `b`, for
/// `a, b <= max_k`. The repeat alternative is the read's own period `unit`. A read of unknown
/// strand (unplaced, or placed off the locus) gets both strands, which the rate averages.
pub(crate) fn end_flank_llrs(
    (seq, qual): (&[u8], &[u8]),
    flanks: (&[u8], &[u8]),
    (unit, max_k, plus_known): (usize, usize, bool),
    p: &ShortModelParams,
) -> Vec<(Vec<f64>, Vec<f64>)> {
    let mut out = vec![one_strand((seq, qual), flanks, (unit, max_k), p)];
    if !plus_known {
        let rc_qual: Vec<u8> = qual.iter().rev().copied().collect();
        out.push(one_strand(
            (&revcomp_bytes(seq), &rc_qual),
            flanks,
            (unit, max_k),
            p,
        ));
    }
    out
}

/// [`end_flank_llrs`] of an in-repeat mate as `(near, far)` ends relative to its anchored
/// mate's flank (`anchored_left`). A mate mapped in the locus window is on its `+` strand.
pub(crate) fn irr_mate_end_llrs(
    irr: &RawReadRecord,
    anchored_left: bool,
    (locus, ref_ctx): (&LocusSpec, &LocusRefContext),
    p: &ShortModelParams,
) -> Vec<(Vec<f64>, Vec<f64>)> {
    let in_win = |x: i64, w: u64| x.cmp(&i64::try_from(w).unwrap_or(i64::MAX));
    let plus_known = !irr.is_unmapped()
        && in_win(irr.pos0, ref_ctx.win_end0).is_lt()
        && in_win(irr.end0, ref_ctx.win_start0).is_gt();
    let shape = (locus.primary_motif_len as usize, irr.seq.len(), plus_known);
    end_flank_llrs((&irr.seq, &irr.qual), ref_ctx.flanks(locus), shape, p)
        .into_iter()
        .map(|(pre, suf)| {
            if anchored_left {
                (pre, suf)
            } else {
                (suf, pre)
            }
        })
        .collect()
}

fn one_strand(
    (seq, qual): (&[u8], &[u8]),
    (lf, rf): (&[u8], &[u8]),
    (unit, max_k): (usize, usize),
    p: &ShortModelParams,
) -> (Vec<f64>, Vec<f64>) {
    let n = seq.len();
    let k_max = max_k
        .min(n.saturating_sub(unit))
        .min(lf.len())
        .min(rf.len());
    // ln P(base i | flank) - ln P(base i | not flank). Off the flank the base either repeats
    // the read one period away or is a chance base (errors, junk ends): a k bp exact flank
    // piece off the period is worth `chance^-k` (a 4^-k chance match at `chance = 0.25`).
    let base = |i: usize| normalize_base(seq[i]);
    let logs: Vec<(f64, f64, f64)> = (0..n)
        .map(|i| {
            let q = qual
                .get(i)
                .map_or(0.0, |&q| 10.0_f64.powf(-f64::from(q) / 10.0));
            let e = q.max(p.weak_anchor_base_err).min(0.75);
            (
                (1.0 - e).ln(),
                (e / 3.0).ln(),
                (e / 3.0).max(p.weak_anchor_chance_base).ln(),
            )
        })
        .collect();
    let lr = |i: usize, flank: u8, rep: usize| {
        let (hit, miss, chance) = logs[i];
        let on = if base(i) == normalize_base(flank) {
            hit
        } else {
            miss
        };
        on - if base(i) == base(rep) { hit } else { chance }
    };
    let left = (0..=k_max).map(|a| (0..a).map(|i| lr(i, lf[lf.len() - a + i], i + unit)).sum());
    let right = (0..=k_max).map(|b| (n - b..n).map(|i| lr(i, rf[i + b - n], i - unit)).sum());
    (negligible_tail_cut(left), negligible_tail_cut(right))
}

/// Drops overhangs past the last one with a non-negligible weight (`e^-30`, numeric safety):
/// the rate sums placements over the kept ones only.
fn negligible_tail_cut(llrs: impl Iterator<Item = f64>) -> Vec<f64> {
    let mut v: Vec<f64> = llrs.collect();
    let keep = v.iter().rposition(|&x| x > -30.0).map_or(1, |i| i + 1);
    v.truncate(keep);
    v
}

/// Insert mass of an anchored `IRR` for allele length `len`: its in-repeat mate (`read_len` bp)
/// ends `e` bp past the near junction (insert `anchor_dist + e`) and so overhangs
/// `a = read_len - e` near-flank and `b = e - len` far-flank bases, at most `max_k` each (more
/// would anchor it; the kept `end_llrs` lengths bound them). Placements without overhang take
/// the insert mass in bulk; the others are weighed by their end likelihood ratios, averaged
/// over the read's candidate strands.
pub(crate) fn weighted_irr_mass(f: &AnchoredIrrFrag, len: usize, profile: &SampleProfile) -> f64 {
    let (read_len, dist) = (f.read_len as usize, f.anchor_dist_bp as usize);
    let bulk = if len >= read_len {
        profile.insert_mass_range(dist + read_len, dist + len)
    } else {
        0.0
    };
    let n = f.end_llrs.len().max(1);
    let edges: f64 = f
        .end_llrs
        .iter()
        .map(|(near, far)| edge_mass((near, far), (read_len, dist, len), profile))
        .sum();
    bulk + edges / usize_to_f64(n)
}

fn edge_mass(
    (near, far): (&[f64], &[f64]),
    (read_len, dist, len): (usize, usize, usize),
    profile: &SampleProfile,
) -> f64 {
    let (kn, kf) = (near.len().saturating_sub(1), far.len().saturating_sub(1));
    let near_edge = read_len.saturating_sub(kn)..read_len.min(len + kf + 1);
    let far_edge = (len + 1).max(read_len)..=len + kf;
    near_edge
        .chain(far_edge)
        .map(|end| {
            let (over_near, over_far) = (read_len.saturating_sub(end), end.saturating_sub(len));
            if over_far > kf {
                return 0.0;
            }
            let x = i64::try_from(dist + end).unwrap_or(i64::MAX);
            profile.insert_prob(x) * (near[over_near] + far[over_far]).exp()
        })
        .sum()
}
