//! Weak anchors (`WS-2B`): an in-repeat mate's end may hold a flank piece shorter than
//! `min_anchor_bp`. Instead of a hard accept/reject, each end is weighed as flank against repeat
//! by its base likelihoods, so a read with 3 bp of flank and 148 bp of repeat bounds the allele
//! (EH's flanking-read model does the same by alignment).

use crate::catalog::{CompiledSegment, LocusSpec};
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::{AnchoredIrrFrag, ClassifyEnv};
use crate::genotype::fragment_anchor::ReadAnchorHit;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{LocusRefContext, RawReadRecord};
use crate::genotype::unit_kmers::is_exact_periodic_subrepeat;
use crate::num::usize_to_f64;
use crate::seq::{normalize_base, revcomp_bytes};

/// Flank-vs-repeat log-likelihood ratios of a read's ends: `.0[a]` reads its first `a` bases as
/// the left flank's last `a`, `.1[b]` its last `b` as the right flank's first `b`, for
/// `a, b <= max_k`. `bam_plus`: whether `seq` is on the locus `+` strand; unknown (`None`) gives
/// both strands, which the rate averages. `purity`: the read's repeat purity (see [`one_strand`]).
pub(crate) fn end_flank_llrs(
    (seq, qual): (&[u8], &[u8]),
    flanks: (&[u8], &[u8]),
    (unit, max_k): (usize, usize),
    (bam_plus, purity): (Option<bool>, f64),
    p: &ShortModelParams,
) -> Vec<(Vec<f64>, Vec<f64>)> {
    let shape = (unit, max_k, purity);
    let rc = || {
        let rc_qual: Vec<u8> = qual.iter().rev().copied().collect();
        one_strand((&revcomp_bytes(seq), &rc_qual), flanks, shape, p)
    };
    match bam_plus {
        Some(true) => vec![one_strand((seq, qual), flanks, shape, p)],
        Some(false) => vec![rc()],
        None => vec![one_strand((seq, qual), flanks, shape, p), rc()],
    }
}

/// [`end_flank_llrs`] of an in-repeat mate as `(near, far)` ends relative to its anchored
/// mate's flank (`anchored_left`).
pub(crate) fn irr_mate_end_llrs(
    irr: &RawReadRecord,
    (anchored_left, bam_plus, purity): (bool, Option<bool>, f64),
    (locus, ref_ctx): (&LocusSpec, &LocusRefContext),
    p: &ShortModelParams,
) -> Vec<(Vec<f64>, Vec<f64>)> {
    let shape = (locus.primary_motif_len as usize, irr.seq.len());
    let strand = (bam_plus, purity);
    end_flank_llrs(
        (&irr.seq, &irr.qual),
        ref_ctx.flanks(locus),
        shape,
        strand,
        p,
    )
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

/// [`end_flank_llrs`] of a flanking partial's tail (locus `+` strand, from the near junction to
/// the read end) at its far end: `[b]` reads its last `b` bases (first `b` if right-anchored)
/// as the far flank's first (last) `b`, for `b <= partial_far_flank_max_bp`, allowing one flank
/// indel ([`gap`]). Empty when off.
pub(crate) fn partial_far_llrs(
    (tail, qual): (&[u8], &[u8]),
    (anchored_left, purity): (bool, f64),
    env: &ClassifyEnv<'_>,
) -> Vec<f64> {
    let (locus, ref_ctx, p) = (env.locus, env.ref_ctx, &env.p);
    if p.partial_far_flank_max_bp == 0 || qual.len() != tail.len() {
        return Vec::new();
    }
    let (lf, rf) = ref_ctx.flanks(locus);
    let k_max = p
        .partial_far_flank_max_bp
        .min(tail.len())
        .min(lf.len())
        .min(rf.len());
    let sc = EndScorer::new((tail, qual), (locus.primary_motif_len as usize, purity), p);
    let (flank, at_start) = if anchored_left {
        (rf, false)
    } else {
        (lf, true)
    };
    let mut far = side_llrs(&sc, flank, (at_start, k_max));
    if p.far_flank_max_indel_bp > 0 {
        gap::add_flank_indels(&sc, flank, (at_start, &mut far), p);
    }
    negligible_tail_cut(far)
}

/// Weight of a flanking partial's tail (`tail_bp` from the near junction) under an allele of
/// `len` bp: 1 when the allele holds the whole tail, else the far-flank likelihood ratio of the
/// `tail_bp - len` overhanging bases, never below `floor` (the unit bound's too-short weight:
/// one stutter read must not veto the true allele harder than a far-too-short allele is). Not
/// capped above: a single base reading the flank (THAP11 prime3, +7.5) is the evidence.
pub(crate) fn partial_far_weight(far: &[f64], (tail_bp, len): (usize, usize), floor: f64) -> f64 {
    match tail_bp.checked_sub(len) {
        None | Some(0) => 1.0,
        Some(b) => far.get(b).map_or(floor, |&x| x.exp().max(floor)),
    }
}

/// Whether an in-repeat mate's BAM sequence is on the locus `+` strand, from its FR pair: the
/// anchored mate reads toward the repeat (`+` from the left flank, `-` from the right), the
/// in-repeat mate the other way, and a set `0x10` means the BAM holds the reverse complement.
/// `None` when an unmapped read leaves `0x10` meaningless or the pair is not FR.
pub(crate) fn irr_mate_bam_plus(
    (anc, anc_hit): (&RawReadRecord, &ReadAnchorHit),
    irr: &RawReadRecord,
    anchored_left: bool,
) -> Option<bool> {
    let anc_orig_plus = (anc_hit.seq_plus == anc.seq) != anc.is_reverse();
    (!anc.is_unmapped() && !irr.is_unmapped() && anc_orig_plus == anchored_left)
        .then(|| irr.is_reverse() == anc_orig_plus)
}

/// Per end, `ln P(base | flank) - ln P(base | not flank)` summed over the overhang, with `e` the
/// base's own quality error. On the flank: `1 - e` if it matches, else `e / 3`. Off it, the base
/// is at its phase's consensus (the read's most common base at `i mod unit`, so an interruption
/// counts once) with `1 - 3c`, else `c = max(e, off) / 3`, where `off` is the read's own
/// off-period rate (`1 - purity`, or its off-consensus share if larger): an error-heavy read or
/// tail raises the chance that a flank-like base is noise.
fn one_strand(
    (seq, qual): (&[u8], &[u8]),
    (lf, rf): (&[u8], &[u8]),
    (unit, max_k, purity): (usize, usize, f64),
    p: &ShortModelParams,
) -> (Vec<f64>, Vec<f64>) {
    let k_max = max_k.min(seq.len()).min(lf.len()).min(rf.len());
    let sc = EndScorer::new((seq, qual), (unit, purity), p);
    let left = side_llrs(&sc, lf, (true, k_max));
    let right = side_llrs(&sc, rf, (false, k_max));
    (negligible_tail_cut(left), negligible_tail_cut(right))
}

/// One end's flank-vs-repeat ratios ([`side_llrs`], uncut) of `seq` against `flank`, the read
/// taken as fully periodic apart from its own off-consensus bases (`purity` 1).
pub(crate) fn end_side_llrs(
    (seq, qual): (&[u8], &[u8]),
    flank: &[u8],
    (unit, k_max, at_start): (usize, usize, bool),
    p: &ShortModelParams,
) -> Vec<f64> {
    let sc = EndScorer::new((seq, qual), (unit, 1.0), p);
    side_llrs(
        &sc,
        flank,
        (at_start, k_max.min(seq.len()).min(flank.len())),
    )
}

/// One end's gap-free ratios, uncut: `[b]` reads the first `b` bases as the last `b` of
/// `flank` (`at_start`, the left flank) or the last `b` as its first `b`, for `b <= k_max`.
fn side_llrs(sc: &EndScorer, flank: &[u8], (at_start, k_max): (bool, usize)) -> Vec<f64> {
    let (n, l) = (sc.base.len(), flank.len());
    (0..=k_max)
        .map(|b| {
            if at_start {
                (0..b).map(|i| sc.lr(i, flank[l - b + i])).sum()
            } else {
                (n - b..n).map(|i| sc.lr(i, flank[i + b - n])).sum()
            }
        })
        .collect()
}

/// Per-base flank-vs-repeat log-likelihood ratios of a read (see [`one_strand`]).
struct EndScorer {
    base: Vec<u8>,
    cons: Vec<u8>,
    /// Per base: `ln` of a flank hit and miss, a repeat (phase consensus) hit and miss.
    logs: Vec<(f64, f64, f64, f64)>,
}

impl EndScorer {
    fn new(
        (seq, qual): (&[u8], &[u8]),
        (unit, purity): (usize, f64),
        p: &ShortModelParams,
    ) -> Self {
        let n = seq.len();
        let unit = unit.max(1);
        let base: Vec<u8> = seq.iter().map(|&b| normalize_base(b)).collect();
        let cons = phase_consensus(seq, unit);
        let cons: Vec<u8> = (0..n).map(|i| cons[i % unit]).collect();
        let off_cons = (0..n).filter(|&i| base[i] != cons[i]).count();
        let off_rate = (1.0 - purity).max(usize_to_f64(off_cons) / usize_to_f64(n.max(1)));
        let logs = (0..n)
            .map(|i| {
                let q_err = qual
                    .get(i)
                    .map_or(0.0, |&q| 10.0_f64.powf(-f64::from(q) / 10.0));
                let err = q_err
                    .max(p.weak_anchor_base_err)
                    .min(p.weak_anchor_max_base_err);
                let chance = (err.max(off_rate) / 3.0).min(0.25);
                (
                    (1.0 - err).ln(),
                    (err / 3.0).ln(),
                    (1.0 - 3.0 * chance).ln(),
                    chance.ln(),
                )
            })
            .collect();
        Self { base, cons, logs }
    }

    /// `ln P(base | repeat)` of read base `i`.
    fn repeat(&self, i: usize) -> f64 {
        let (_, _, rep_hit, rep_miss) = self.logs[i];
        if self.base[i] == self.cons[i] {
            rep_hit
        } else {
            rep_miss
        }
    }

    /// Read base `i` as flank base `flank` against repeat.
    fn lr(&self, i: usize, flank: u8) -> f64 {
        let (hit, miss, _, _) = self.logs[i];
        let on = if self.base[i] == normalize_base(flank) {
            hit
        } else {
            miss
        };
        on - self.repeat(i)
    }

    /// Read base `i` as a base inserted into the flank (any base, `1/4`) against repeat.
    fn ins(&self, i: usize) -> f64 {
        0.25_f64.ln() - self.repeat(i)
    }
}

/// Most common base at each phase `i mod unit` of `seq` (ties: first in `ACGTN` order).
fn phase_consensus(seq: &[u8], unit: usize) -> Vec<u8> {
    const BASES: [u8; 5] = *b"ACGTN";
    let mut counts = vec![[0_u32; 5]; unit];
    for (i, &b) in seq.iter().enumerate() {
        let k = BASES
            .iter()
            .position(|&x| x == normalize_base(b))
            .unwrap_or(4);
        counts[i % unit][k] += 1;
    }
    counts
        .iter()
        .map(|c| {
            let best = (0..5).fold(0, |m, k| if c[k] > c[m] { k } else { m });
            BASES[best]
        })
        .collect()
}

/// Drops overhangs past the last one with a non-negligible weight (`e^-30`, numeric safety):
/// the rate sums placements over the kept ones only.
fn negligible_tail_cut(mut v: Vec<f64>) -> Vec<f64> {
    let keep = v.iter().rposition(|&x| x > -30.0).map_or(1, |i| i + 1);
    v.truncate(keep);
    v
}

/// Insert mass of an anchored `IRR` for allele length `len`: its in-repeat mate (`read_len` bp)
/// ends `e` bp past the near junction (insert `anchor_dist + e`) and so overhangs
/// `a = read_len - e` near-flank and `b = e - len` far-flank bases, each bounded by its kept
/// `end_llrs` length (the `e^-30` tail cut). Placements without overhang take the insert mass
/// in bulk; the others are weighed by their end likelihood ratios, averaged over the read's
/// candidate strands.
///
/// `(near_w, far_w, pad)`: whether each end is weighed; an unweighed end keeps the purity
/// window instead, flat over `read_len - irr_repeat_bp` near or `pad` far overhang bases.
pub(crate) fn weighted_irr_mass(
    f: &AnchoredIrrFrag,
    len: usize,
    (near_w, far_w, pad): (bool, bool, usize),
    profile: &SampleProfile,
) -> f64 {
    let (read_len, dist) = (f.read_len as usize, f.anchor_dist_bp as usize);
    let near_flat = vec![0.0; read_len.saturating_sub(f.irr_repeat_bp as usize) + 1];
    let far_flat = vec![0.0; pad + 1];
    let bulk = if len >= read_len {
        profile.insert_mass_range(dist + read_len, dist + len)
    } else {
        0.0
    };
    let n = f.end_llrs.len().max(1);
    let edges: f64 = f
        .end_llrs
        .iter()
        .map(|(near, far)| {
            let near = if near_w { near } else { &near_flat };
            let far = if far_w { far } else { &far_flat };
            edge_mass((near, far), (read_len, dist, len), profile)
        })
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

/// Units of the repeat segment next to each flank (`[left, right]`), past empty fixed
/// segments; empty when that segment is not a repeat (`HTT`'s right end is `(CCG)n` after a
/// literal, a `CAG` mate's right end is then not weighed).
pub(crate) fn edge_units(segments: &[CompiledSegment]) -> [Vec<Vec<u8>>; 2] {
    let non_empty =
        |s: &&CompiledSegment| !matches!(s, CompiledSegment::Fixed { seq, .. } if seq.is_empty());
    let units = |s: Option<&CompiledSegment>| match s {
        Some(CompiledSegment::Repeat { units, .. }) => {
            units.iter().map(|u| u.seq.clone()).collect()
        }
        _ => Vec::new(),
    };
    [
        units(segments.iter().find(non_empty)),
        units(segments.iter().rev().find(non_empty)),
    ]
}

/// Whether an in-repeat mate of motif `cm` is weighed at a junction whose adjacent repeat has
/// `units`: its motif family (up to rotation, strand and period) is one of them, e.g. a `CGG`
/// mate next to FMR1's `CGG`/`AGG` body. Otherwise its end may be body, not flank (WS-2D).
pub(crate) fn end_weighted(units: &[Vec<u8>], cm: &[u8]) -> bool {
    units
        .iter()
        .any(|u| is_exact_periodic_subrepeat(cm, u) || is_exact_periodic_subrepeat(u, cm))
}

#[path = "weak_anchor_gap.rs"]
mod gap;

#[cfg(test)]
#[path = "weak_anchor_tests.rs"]
mod tests;
