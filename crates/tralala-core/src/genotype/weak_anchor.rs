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
/// mate's flank (`anchored_left`), with its [`near_phase`] on that strand.
pub(crate) fn irr_mate_end_llrs(
    irr: &RawReadRecord,
    (anchored_left, bam_plus, purity): (bool, Option<bool>, f64),
    (locus, ref_ctx): (&LocusSpec, &LocusRefContext),
    p: &ShortModelParams,
) -> Vec<EndLlrs> {
    let unit = locus.primary_motif_len as usize;
    let rep = ref_ctx
        .ref_bases
        .get(usize::from(ref_ctx.has_pad_base)..)
        .unwrap_or_default();
    // An error-laden mate (indels, a deleted flank) shifts its phase mid-read: it blends into
    // phase-blind placement below `irr_phase_min_purity` (`weighted_irr_mass`).
    // A mixed-unit locus (EIF4A3 18 + 20 bp) has allele lengths off the primary unit's grid:
    // unit phase from the near junction says nothing about the far end, so place phase-blind.
    let one_len = locus.motifs_ref_oriented.iter().all(|m| m.len() == unit);
    let junction = if !one_len {
        None
    } else if anchored_left {
        rep.get(..unit)
    } else {
        rep.len().checked_sub(unit).and_then(|i| rep.get(i..))
    };
    let phased_w = p.irr_robust.phased_weight(purity, p.irr_phase_min_purity);
    // Same strand order as `end_flank_llrs`.
    let rc = || revcomp_bytes(&irr.seq);
    let plus = match bam_plus {
        Some(true) => vec![irr.seq.clone()],
        Some(false) => vec![rc()],
        None => vec![irr.seq.clone(), rc()],
    };
    let mut strands: Vec<EndLlrs> = end_flank_llrs(
        (&irr.seq, &irr.qual),
        ref_ctx.flanks(locus),
        (unit, irr.seq.len()),
        (bam_plus, purity),
        p,
    )
    .into_iter()
    .zip(plus)
    .map(|((pre, suf), seq)| {
        let phase = junction.and_then(|u| near_phase(&seq, u, anchored_left));
        if anchored_left {
            (pre, suf, phase, phased_w)
        } else {
            (suf, pre, phase, phased_w)
        }
    })
    .collect();
    // An unknown strand whose consensus is no rotation of the unit cannot be the read's.
    if strands.iter().any(|s| s.2.is_some()) {
        strands.retain(|s| s.2.is_some());
    }
    strands
}

/// `(near, far, phase, phased weight)` of one candidate strand of an in-repeat mate: the weight
/// of its unit-phased placement against phase-blind (`IrrRobustParams::phased_weight`).
pub(crate) type EndLlrs = (Vec<f64>, Vec<f64>, Option<(usize, usize)>, f64);

/// Unit phase `(r, u)` of an in-repeat mate (locus `+` strand) against the reference unit at its
/// near junction: only a placement whose near overhang `a` (negative inside the repeat) has
/// `a ≡ r (mod u)` puts the read's units on the allele's; the other `u - 1` of each `u` shifts
/// would read a rotated unit. `None` when its phase consensus is no rotation of that unit
/// (another tract's motif, a short unit): placement then stays phase-blind.
fn near_phase(seq: &[u8], unit_seq: &[u8], anchored_left: bool) -> Option<(usize, usize)> {
    let u = unit_seq.len();
    if u < 2 {
        return None;
    }
    let cons = phase_consensus(seq, u);
    let s = (0..u).find(|&s| (0..u).all(|j| cons[(s + j) % u] == normalize_base(unit_seq[j])))?;
    // Right junction: the unit starting at read base `s (mod u)` must end at base `n - 1 - a`.
    let r = if anchored_left {
        s
    } else {
        (seq.len() % u + u - s) % u
    };
    Some((r, u))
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
    let flank = if anchored_left { rf } else { lf };
    let unit = locus.primary_motif_len as usize;
    far_end_llrs(
        (tail, qual),
        (flank, !anchored_left, k_max),
        (unit, purity),
        p,
    )
}

/// [`partial_far_llrs`] of `tail` against `flank` (`at_start`: the left flank, read at the
/// tail's start) for `b <= k_max`, flat for a homolog's read ([`homolog_gate`]).
pub(super) fn far_end_llrs(
    (tail, qual): (&[u8], &[u8]),
    (flank, at_start, k_max): (&[u8], bool, usize),
    (unit, purity): (usize, f64),
    p: &ShortModelParams,
) -> Vec<f64> {
    let sc = EndScorer::new((tail, qual), (unit, purity), p);
    let end = (at_start, k_max);
    let far = flank_llrs(&sc, flank, end, p);
    let homolog = flank_llrs(&sc.diverged(p.flank_max_err), flank, end, p);
    negligible_tail_cut(homolog_gate(far, &homolog, p.partial_far_homolog_margin))
}

/// [`side_llrs`] of one end, each overhang raised to its best one-indel placement ([`gap`]).
fn flank_llrs(sc: &EndScorer, flank: &[u8], end: (bool, usize), p: &ShortModelParams) -> Vec<f64> {
    let mut far = side_llrs(sc, flank, end);
    if p.far_flank_max_indel_bp > 0 {
        gap::add_flank_indels(sc, flank, (end.0, &mut far), p);
    }
    far
}

/// A third hypothesis beside "the far flank follows" and "the repeat continues": the read comes
/// from a homolog sharing the near flank, whose far flank diverged to what the flank probes
/// still accept (`homolog`: `far` with `flank_max_err` of every base replaced by any base).
/// When the read's best homolog placement beats its best placement here by more than `margin`
/// nats, its repeat length says nothing about this allele: every ratio becomes 0 (flat). Else
/// `far` is kept as it is, so a read that fits this locus keeps its full support. HG002
/// chr7:69088306's paralog tails (80% like the far flank, +41 nats for a wrong allele) beat it
/// by 11-26 nats; reads of the locus, clean or with a few errors (CHM chr1:27489453's
/// duplicated flank), by at most 9.5.
fn homolog_gate(far: Vec<f64>, homolog: &[f64], margin: f64) -> Vec<f64> {
    let best = |v: &[f64]| v.iter().copied().fold(0.0, f64::max);
    if best(homolog) - best(&far) > margin {
        vec![0.0; far.len()]
    } else {
        far
    }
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

    /// This read scored against a flank that diverged by `d` a base (any base, `1/4`, in its
    /// place): a homolog's flank as the flank probes still accept it.
    fn diverged(&self, d: f64) -> Self {
        let any = d * 0.25;
        let logs = self
            .logs
            .iter()
            .map(|&(hit, miss, rh, rm)| {
                let hit = ((1.0 - d) * hit.exp() + any).ln();
                let miss = ((1.0 - d) * miss.exp() + any).ln();
                (hit, miss, rh, rm)
            })
            .collect();
        Self {
            base: self.base.clone(),
            cons: self.cons.clone(),
            logs,
        }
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
    let near_flat_k = read_len.saturating_sub(f.irr_repeat_bp as usize);
    let geo = (read_len, dist, len);
    if f.end_llrs.is_empty() {
        return bulk_mass(None, geo, profile);
    }
    let mass: f64 = f
        .end_llrs
        .iter()
        .map(|(near, far, phase, phased_w)| {
            let (n_sl, kn) = if near_w {
                (Some(near.as_slice()), near.len().saturating_sub(1))
            } else {
                (None, near_flat_k)
            };
            let (f_sl, kf) = if far_w {
                (Some(far.as_slice()), far.len().saturating_sub(1))
            } else {
                (None, pad)
            };
            let at = |ph| {
                bulk_mass(ph, geo, profile) + edge_mass((n_sl, f_sl), (kn, kf), ph, geo, profile)
            };
            match phase {
                Some(_) if *phased_w < 1.0 => phased_w * at(*phase) + (1.0 - phased_w) * at(None),
                Some(_) => at(*phase),
                None => at(None),
            }
        })
        .sum();
    mass / usize_to_f64(f.end_llrs.len())
}

/// Insert mass of the placements without overhang (the mate's far end `read_len..=len` bp past
/// the near junction). Phased (WS-6C), only every `u`-th keeps the read's units, each standing
/// for the `u` bp around it: the phase-blind scale, but a 1-unit-longer allele no longer gains
/// `u` placements a read pinned in phase to a flank cannot take (C9orf72 25 vs 26 units).
fn bulk_mass(
    phase: Option<(usize, usize)>,
    (read_len, dist, len): (usize, usize, usize),
    profile: &SampleProfile,
) -> f64 {
    let (r, u) = phase.unwrap_or((0, 1));
    let first = read_len + (u - r) % u;
    if first > len {
        return 0.0;
    }
    let last = len - (len - first) % u;
    let h = (u - 1) >> 1;
    profile.insert_mass_range(dist + first - h, dist + last + u - 1 - h)
}

/// Placements overhanging a flank, weighed by their end ratios (`None` = flat `0.0`); phased,
/// only every `u`-th, `u` times (as [`bulk_mass`]).
fn edge_mass(
    (near, far): (Option<&[f64]>, Option<&[f64]>),
    (kn, kf): (usize, usize),
    phase: Option<(usize, usize)>,
    (read_len, dist, len): (usize, usize, usize),
    profile: &SampleProfile,
) -> f64 {
    let near_edge = read_len.saturating_sub(kn)..read_len.min(len + kf + 1);
    let far_edge = (len + 1).max(read_len)..=len + kf;
    let (r, u) = phase.unwrap_or((0, 1));
    let in_phase = |end: &usize| (end + r) % u == read_len % u;
    let w: f64 = near_edge
        .chain(far_edge)
        .filter(in_phase)
        .map(|end| {
            let (over_near, over_far) = (read_len.saturating_sub(end), end.saturating_sub(len));
            if over_far > kf {
                return 0.0;
            }
            let x = i64::try_from(dist + end).unwrap_or(i64::MAX);
            let ln_n = near.map_or(0.0, |v| v[over_near]);
            let ln_f = far.map_or(0.0, |v| v[over_far]);
            profile.insert_prob(x) * (ln_n + ln_f).exp()
        })
        .sum();
    w * usize_to_f64(u)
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

#[cfg(test)]
#[path = "weak_anchor_homolog_tests.rs"]
mod homolog_tests;
