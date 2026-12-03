//! Flanking partials (`hit.seq_plus` tails anchored in one flank) and enclosing reads, both cut
//! of chance-level read ends (WS-2K).

use std::collections::{BTreeMap, BTreeSet};

use super::{ClassifiedFragments, ClassifyEnv, ClassifySink, EnclosingFrag, in_literal};
use crate::automaton::{DecompScratch, decompose_slice, decompose_slice_with_branches};
use crate::catalog::LocusSpec;
use crate::genotype::edge_chance::shift_far_llrs;
use crate::genotype::fragment_anchor::{ReadAnchorHit, far_llrs_outside_tract};
use crate::genotype::motif_tally::counted_unit_chain;
use crate::genotype::partial_tail::tail_counts;
use crate::genotype::read_evidence::{EvidenceKind, ReadEvidence, of_tract};
use crate::genotype::segment_states::{partial_closes_count, partial_crosses_literal};
use crate::genotype::short_rates::feasible_fit_norm;
use crate::genotype::types::RawReadRecord;
use crate::genotype::weak_anchor::partial_far_llrs;
use crate::num::usize_to_f64;

/// Single-flank anchored read extending `min_units` into the repeat tract.
#[derive(Debug, Clone)]
#[expect(
    clippy::struct_excessive_bools,
    reason = "independent per-read evidence flags, not a state machine"
)]
pub(crate) struct FlankingPartialFrag {
    pub(crate) min_units: u32,
    pub(crate) overhang_bp: u32,
    pub(crate) mapq: u8,
    pub(crate) branch_id: String,
    /// Per-grammar-segment unit counts of the overhang (`segment_states`).
    pub(crate) segments: Vec<u32>,
    /// The tail starts at pack segment 0 (anchored in the 5' flank unless pack space is flipped).
    pub(crate) from_seg0: bool,
    /// [`partial_far_llrs`] of the tail: a few
    /// far-flank bases at its end reveal the repeat end.
    pub(crate) far_llrs: Vec<f64>,
    /// [`partial_closes_count`]: the tail
    /// passes every variable counted repeat, so `min_units` is exact.
    pub(crate) closes_count: bool,
    /// [`partial_crosses_literal`]: the tail closes a non-empty literal of its branch, which a
    /// sibling branch without it cannot explain.
    pub(crate) crosses_literal: bool,
    /// Decode ln-likelihood of the tail on each locus branch (`None`: no fit).
    pub(crate) branch_lns: Vec<Option<f64>>,
    /// Rate factor of the tail on each locus branch where it shows a class difference
    /// ([`crate::genotype::opt_in`]); empty or missing: 1.
    pub(crate) class_fit: Vec<f64>,
    /// Motif index of each decoded unit of the tail in pack order (the decomposition's
    /// `unit_chain`): the per-motif makeup an expanded allele's `MC` is read from.
    pub(crate) units: Vec<u16>,
    /// Its flank piece is unique ([`super::UniqueFlank`]): the locus's own read for `NoReads`.
    pub(crate) unique_anchor: bool,
    /// Its read evidence when enabled ([`crate::genotype::read_evidence`]).
    pub(crate) ev: Option<ReadEvidence>,
}

fn partial_repeat_bounds(
    read: &RawReadRecord,
    hit: &ReadAnchorHit,
    (locus, trim_max): (&LocusSpec, i64),
) -> Option<(usize, usize)> {
    let start_i = i64::try_from(locus.start0).unwrap_or(0);
    let end_i = i64::try_from(locus.end).unwrap_or(i64::MAX);
    match (hit.left_end, hit.right_start) {
        (Some(le), None) => {
            let end_idx = if !read.is_unmapped()
                && read.trail_soft_clip == 0
                && read.end0 > end_i
                && (read.end0 - end_i) < trim_max
            {
                let over = usize::try_from(read.end0 - end_i).unwrap_or(0);
                hit.seq_plus.len().saturating_sub(over).max(le)
            } else {
                hit.seq_plus.len()
            };
            Some((le, end_idx))
        }
        (None, Some(rs)) => {
            let lead_trim = if !read.is_unmapped()
                && read.lead_soft_clip == 0
                && read.pos0 >= 0
                && read.pos0 < start_i
                && (start_i - read.pos0) < trim_max
            {
                usize::try_from(start_i - read.pos0).unwrap_or(0).min(rs)
            } else {
                0
            };
            Some((lead_trim, rs))
        }
        _ => None,
    }
}

pub(in crate::genotype) fn try_flanking_partial(
    read: &RawReadRecord,
    hit: &ReadAnchorHit,
    mapq: u8,
    env: &ClassifyEnv<'_>,
    scratch: &mut DecompScratch,
) -> Option<FlankingPartialFrag> {
    (!hit.ambiguous_end).then_some(())?; // a dropped ambiguous anchor sizes nothing
    let full = partial_repeat_bounds(read, hit, (env.locus, env.p.partial_trim_max_bp))?;
    // Adapter read-through past the insert end is neither repeat nor prefix: the tail stops there.
    let (lo, hi) = if hit.seq_plus == read.seq {
        read.insert_span(&env.p.adapters)
    } else {
        (0, hit.seq_plus.len())
    };
    let kept = (full.0.max(lo), full.1.min(hi.max(full.0)));
    let left = hit.left_end.is_some();
    let mut cut = |b| partial_cut(hit, b, (left, mapq), env, scratch);
    if kept == full {
        return cut(full);
    }
    // A clip shortens a read's evidence, never erases the read: an undecoded clipped tail keeps
    // its anchored read as a bare lower bound (the capture `NoReads` gate counts it).
    if kept.0 < kept.1
        && let Some(fp) = cut(kept)
    {
        return Some(fp);
    }
    bare::bare_partial(hit, kept, (left, mapq), env)
}

#[path = "fragment_bare.rs"]
mod bare;

/// [`partial_from_tail`] of `seq_plus[beg..end]` after its chance-level far end is cut.
fn partial_cut(
    hit: &ReadAnchorHit,
    (beg, end): (usize, usize),
    (left, mapq): (bool, u8),
    env: &ClassifyEnv<'_>,
    scratch: &mut DecompScratch,
) -> Option<FlankingPartialFrag> {
    let k = env
        .edge
        .cut_bp(&hit.seq_plus[beg..end], usize::from(left), &env.p);
    let k = if k > 0
        && far_flank_explains(
            hit,
            (beg, end),
            (left, k, env.p.edge_chance_min_llr),
            env,
            scratch,
        ) {
        0
    } else {
        k
    };
    let cut = if left { (beg, end - k) } else { (beg + k, end) };
    partial_from_tail(hit, cut, (left, k, mapq), env, scratch)
}

/// Whether the far flank explains a tail's `k` far bases (to a unit) by `min_llr`: cut
/// chance-level bases then stay for its placement model, a short end piece stays an anchor.
fn far_flank_explains(
    hit: &ReadAnchorHit,
    (beg, end): (usize, usize),
    (left, k, min_llr): (bool, usize, f64),
    env: &ClassifyEnv<'_>,
    scratch: &mut DecompScratch,
) -> bool {
    let full = (
        &hit.seq_plus[beg..end],
        hit.qual_plus.get(beg..end).unwrap_or(&[]),
    );
    let qs = (full.1.len() == full.0.len()).then_some(full.1);
    let purity = decompose_slice(env.locus, full.0, qs, true, scratch).purity;
    let raw = partial_far_llrs(full, (left, purity), env);
    let unit = env.locus.primary_motif_len as usize;
    let flank = raw.get(k.saturating_sub(unit)..).unwrap_or(&[]);
    flank.iter().any(|&x| x >= min_llr)
}

/// Flanking partial of `hit.seq_plus[beg..end]`, whose `k` chance-level far bases were cut: the
/// far flank is weighed on the uncut tail ([`shift_far_llrs`]).
fn partial_from_tail(
    hit: &ReadAnchorHit,
    (beg, end): (usize, usize),
    (left, k, mapq): (bool, usize, u8),
    env: &ClassifyEnv<'_>,
    scratch: &mut DecompScratch,
) -> Option<FlankingPartialFrag> {
    let (locus, p) = (env.locus, &env.p);
    let min_tail = (locus.primary_motif_len as usize).max(p.partial_min_tail_bp);
    if end.saturating_sub(beg) < min_tail {
        return None;
    }
    let tail_s = &hit.seq_plus[beg..end];
    let tail_q = hit.qual_plus.get(beg..end).unwrap_or(&[]);
    let qs_opt = (tail_q.len() == tail_s.len()).then_some(tail_q);
    let (dec, fits) = decompose_slice_with_branches(locus, tail_s, qs_opt, true, scratch);
    let branch_lns = fits.iter().map(|d| d.map(|x| x.1)).collect();
    if dec.repcn == 0 || dec.purity < p.partial_min_purity {
        return None;
    }
    let (fb, fe) = if left { (beg, end + k) } else { (beg - k, end) };
    let full = (
        &hit.seq_plus[fb..fe],
        hit.qual_plus.get(fb..fe).unwrap_or(&[]),
    );
    let raw = partial_far_llrs(full, (left, dec.purity), env);
    let raw = far_llrs_outside_tract(&hit.seq_plus, (fb, fe, raw), left, (env.ref_ctx, locus, p));
    let far = shift_far_llrs(raw, k);
    let from_seg0 = left != locus.orientation_flip;
    let cb = locus.branches.get(dec.branch_idx);
    let (mut counts, extra, ambiguous, into) = cb.map_or_else(
        || (dec.segment_counts.clone(), 0, false, false),
        |cb| tail_counts(cb, &dec, (tail_s, from_seg0), env),
    );
    let segs = (dec.branch_id.as_str(), counts.as_slice());
    let closes_count = partial_closes_count(locus, segs, (from_seg0, into), p.segment_min_run);
    let crosses_literal = partial_crosses_literal(locus, segs, from_seg0, p.segment_min_run);
    if ambiguous {
        counts.clear();
    }
    let units = cb.map_or_else(Vec::new, |cb| {
        counted_unit_chain(cb, &dec.segment_counts, &dec.unit_chain)
    });
    let (kind, tail) = (
        (EvidenceKind::Flanking, dec.repcn, &dec, &[][..]),
        (hit, (beg, end), (left, !left)),
    );
    let ev = of_tract(kind, tail, locus, &p.read_evidence, scratch);
    Some(FlankingPartialFrag {
        ev,
        min_units: dec.repcn + extra,
        overhang_bp: u32::try_from(tail_s.len()).unwrap_or(0),
        mapq,
        branch_id: dec.branch_id,
        segments: counts,
        from_seg0,
        far_llrs: far,
        closes_count,
        crosses_literal,
        branch_lns,
        class_fit: Vec::new(),
        units,
        unique_anchor: env.unique.is_unique(tail_flank(hit, (beg, end), left)),
    })
}

/// The flank piece next to a tail `seq_plus[beg..end]` anchored in the left (else right) flank.
fn tail_flank(hit: &ReadAnchorHit, (beg, end): (usize, usize), left: bool) -> &[u8] {
    if left {
        &hit.seq_plus[..beg]
    } else {
        &hit.seq_plus[end..]
    }
}

/// An enclosing read whose repeat has one chance-level end: trimmed, it is an allele with a
/// non-motif insertion next to that flank; untrimmed-as-partial, a read with junk there.
pub(super) struct EdgeCut {
    /// Cut side and the repeat piece's `edge_insert_key_bp` bases next to that flank.
    pub(super) key: (bool, Vec<u8>),
    /// The template ([`super::molecule_key`]): PCR copies of one junk read are one molecule.
    pub(super) molecule: Vec<u8>,
    pub(super) trimmed: EnclosingFrag,
    partial: Option<FlankingPartialFrag>,
}

/// An enclosing read demoted by a weak read-end piece: its partial from the other end, or none.
pub(super) struct Demoted(pub(super) Option<FlankingPartialFrag>);

/// A read-end flank piece shorter than `min_anchor_bp` anchors only if the WS-2B far-flank
/// model reads its bases as that flank rather than as repeat continuation by
/// `short_anchor_min_llr`. That is decided by the flank sequence as much as by quality: a 5 bp
/// `GGGGC` after a `GCG` tract scores 4.7 even at Q37, which the repeat explains too.
/// `None`: both ends anchor. `Some(fp)`: one fails, a partial from the other end; both fail,
/// nothing (`Some(Demoted(None))`).
fn weak_end_demotion(
    hit: &ReadAnchorHit,
    (le, rs): (usize, usize),
    mapq: u8,
    env: &ClassifyEnv<'_>,
    scratch: &mut DecompScratch,
) -> Option<Demoted> {
    let (n, min_llr) = (hit.seq_plus.len(), env.p.short_anchor_min_llr);
    let short = |bp: usize| bp < env.p.min_anchor_bp;
    let k = (2 * env.p.min_anchor_bp).min(n);
    let fail_l = short(le)
        && (in_literal(&hit.seq_plus[..k], env)
            || !far_flank_explains(hit, (0, rs), (false, le, min_llr), env, scratch));
    let fail_r = short(n - rs)
        && (in_literal(&hit.seq_plus[n - k..], env)
            || !far_flank_explains(hit, (le, n), (true, n - rs, min_llr), env, scratch));
    match (fail_l, fail_r) {
        (false, false) => None,
        (true, true) => Some(Demoted(None)),
        (false, true) => Some(Demoted(partial_cut(
            hit,
            (le, n),
            (true, mapq),
            env,
            scratch,
        ))),
        (true, false) => Some(Demoted(partial_cut(
            hit,
            (0, rs),
            (false, mapq),
            env,
            scratch,
        ))),
    }
}

pub(super) fn build_enclosing_frag(
    hit: &ReadAnchorHit,
    bounds: (usize, usize),
    meta: (u8, Option<i64>),
    env: &ClassifyEnv<'_>,
    scratch: &mut DecompScratch,
) -> EnclosingFrag {
    let ((le, rs), (mapq, outer_ref_span)) = (bounds, meta);
    let rep_seq = hit.seq_plus[le..rs].to_vec();
    let rep_qual = if rs <= hit.qual_plus.len() {
        hit.qual_plus[le..rs].to_vec()
    } else {
        vec![30; rep_seq.len()]
    };
    let (best_decomp, branch_decomps) =
        decompose_slice_with_branches(env.locus, &rep_seq, Some(&rep_qual), false, scratch);
    let min_anc = hit
        .left_anchor_bp
        .min(hit.right_anchor_bp)
        .clamp(env.p.enclosing_min_anchor_bp, env.p.enclosing_max_anchor_bp);
    let kind = (
        EvidenceKind::Spanning,
        best_decomp.repcn,
        &best_decomp,
        &[][..],
    );
    let ev = of_tract(
        kind,
        (hit, bounds, (true, true)),
        env.locus,
        &env.p.read_evidence,
        scratch,
    );
    EnclosingFrag {
        ev,
        repeat_seq: rep_seq,
        repeat_qual: rep_qual,
        eff_read_len: u32::try_from(hit.seq_plus.len()).unwrap_or(150),
        min_anchor_bp: u32::try_from(min_anc).unwrap_or(10),
        mapq,
        outer_ref_span,
        fit_norm_ln: feasible_fit_norm(env.locus, &best_decomp, &branch_decomps),
        best_decomp,
        branch_decomps,
        run_alt: crate::genotype::run_soft::run_alt(hit, bounds, env),
        read_reverse: hit.reverse,
    }
}

/// An enclosing read ([`build_enclosing_frag`]), unless a read-end piece fails as anchor
/// ([`weak_end_demotion`], returned for the caller to place) or its repeat has chance-level ends
/// ([`EdgeChance`](crate::genotype::edge_chance::EdgeChance)): both make it nothing, one an
/// [`EdgeCut`] that [`settle_edge_cuts`] resolves.
pub(super) fn push_enclosing(
    sink: &mut ClassifySink,
    (hit, (le, rs)): (&ReadAnchorHit, (usize, usize)),
    (mapq, span, molecule): (u8, Option<i64>, Vec<u8>),
    env: &ClassifyEnv<'_>,
    scratch: &mut DecompScratch,
) -> Option<Demoted> {
    if let Some(demoted) = weak_end_demotion(hit, (le, rs), mapq, env, scratch) {
        return Some(demoted);
    }
    if let Some(demoted) = slid_anchor_demotion(hit, (le, rs), env) {
        return Some(demoted);
    }
    let rep = &hit.seq_plus[le..rs];
    let (kl, kr) = (
        env.edge.cut_bp(rep, 0, &env.p),
        env.edge.cut_bp(rep, 1, &env.p),
    );
    if kl == 0 && kr == 0 {
        let frag = build_enclosing_frag(hit, (le, rs), (mapq, span), env, scratch);
        sink.frags.enclosing.push(frag);
    } else if kl == 0 || kr == 0 {
        let (right, kb) = (kr > 0, env.p.edge_insert_key_bp.min(rep.len()));
        let bounds = if right { (le, rs - kr) } else { (le + kl, rs) };
        let key = if right {
            &rep[rep.len() - kb..]
        } else {
            &rep[..kb]
        };
        sink.edge_cuts.push(EdgeCut {
            key: (right, key.to_vec()),
            molecule,
            trimmed: build_enclosing_frag(hit, bounds, (mapq, span), env, scratch),
            partial: partial_from_tail(hit, bounds, (right, 0, mapq), env, scratch),
        });
    }
    None
}

/// A read under `slid_anchor_max_tract_frac` of the reference tract whose flank piece is
/// repeat-like and differs from the reference flank next to the tract in
/// `slid_anchor_min_mismatch` of its `min_unique_anchor_bp` junction bases ([`slid_piece`]):
/// that flank was placed inside the tract. It is dropped: its partial from the other end would
/// run on through the repeat-like flank (syn `L362` `TA` 6 units → 38) and size a phantom.
/// `None`: it stays enclosing.
fn slid_anchor_demotion(
    hit: &ReadAnchorHit,
    (le, rs): (usize, usize),
    env: &ClassifyEnv<'_>,
) -> Option<Demoted> {
    let nr = env.p.sink_gate.no_reads;
    let ref_bp = usize::try_from(env.locus.ref_len_bp()).unwrap_or(usize::MAX);
    let short = usize_to_f64(rs - le) < nr.slid_anchor_max_tract_frac * usize_to_f64(ref_bp);
    if !nr.contraction_needs_unique_anchor || !short {
        return None;
    }
    let seq = &hit.seq_plus;
    let bad_l = slid_piece(env, &seq[..le], true);
    let bad_r = slid_piece(env, &seq[rs..], false);
    (bad_l || bad_r).then_some(Demoted(None))
}

/// Whether a read's flank `piece` (`left`: the left flank, its junction at the end) is
/// repeat-like and unlike the reference flank at the junction ([`slid_anchor_demotion`]). One
/// phase only: the best shift within a unit also explains real slides (ws-7p review).
fn slid_piece(env: &ClassifyEnv<'_>, piece: &[u8], left: bool) -> bool {
    let nr = env.p.sink_gate.no_reads;
    let k = nr.min_unique_anchor_bp;
    let w = &env.ref_ctx.ref_window;
    let off = |x: u64| usize::try_from(x.saturating_sub(env.ref_ctx.win_start0)).unwrap_or(0);
    let (ls, re) = (off(env.locus.start0), off(env.locus.end));
    let (read, refr) = if left {
        (
            piece.get(piece.len().saturating_sub(k)..),
            w.get(ls.saturating_sub(k)..ls),
        )
    } else {
        (piece.get(..k), w.get(re..re + k))
    };
    let (Some(read), Some(refr)) = (read, refr) else {
        return false;
    };
    let mism = (read.iter().zip(refr))
        .filter(|(a, b)| !a.eq_ignore_ascii_case(b))
        .count();
    read.len() == k && mism >= nr.slid_anchor_min_mismatch && env.unique.tested_repeat_like(piece)
}

/// A cut seen with the same flank-side bases in `edge_insert_min_reads` molecules is a real
/// insertion, which every read of the allele carries: those stay enclosing, trimmed. A cut of
/// fewer is junk, which may have replaced repeat units: it only bounds from below.
pub(super) fn settle_edge_cuts(cuts: Vec<EdgeCut>, frags: &mut ClassifiedFragments, min: u32) {
    let keys: Vec<_> = cuts
        .iter()
        .map(|c| (&c.key, c.molecule.as_slice()))
        .collect();
    let real = recurring(&keys, min);
    for (c, real) in cuts.into_iter().zip(real) {
        if real {
            frags.enclosing.push(c.trimmed);
        } else {
            frags.flanking_partials.extend(c.partial);
        }
    }
}

/// Per `(key, molecule)`: whether its key is seen in at least `min` distinct molecules.
fn recurring<K: Ord>(keys: &[(K, &[u8])], min: u32) -> Vec<bool> {
    let mut seen: BTreeMap<&K, BTreeSet<&[u8]>> = BTreeMap::new();
    for (k, m) in keys {
        seen.entry(k).or_default().insert(m);
    }
    let min = usize::try_from(min).unwrap_or(usize::MAX);
    keys.iter().map(|(k, _)| seen[k].len() >= min).collect()
}

#[cfg(test)]
#[path = "fragment_flip_tests.rs"]
mod flip_tests;

#[cfg(test)]
mod tests {
    use super::recurring;

    /// A key in two molecules recurs; one molecule's PCR copies or a unique key do not.
    #[test]
    fn cuts_recur_only_across_molecules() {
        let keys = [
            ("ins", &b"m1"[..]),
            ("ins", b"m2"),
            ("pcr", b"m3"),
            ("pcr", b"m3"),
            ("junk", b"m4"),
        ];
        assert_eq!(recurring(&keys, 2), [true, true, false, false, false]);
    }

    /// Enclosing and partial counts of one 150 bp read on a `(GCR)10` locus that ends (`left`:
    /// starts) in the 5 bases of the flank next to the repeat, after (before) `junk`, its 30
    /// bases at that end at `end_q`; `piece` sets those 5 flank bases, else they are random.
    fn classes(junk: &[u8], end_q: u8, piece: Option<&[u8]>, left: bool) -> Option<(usize, usize)> {
        use crate::automaton::DecompScratch;
        use crate::catalog::parse_trgt_catalog;
        use crate::genotype::calibrate::SampleProfile;
        use crate::genotype::fragment::reconcile_and_classify_short;
        use crate::genotype::types::{GenotypeConfig, LocusRefContext, RawReadRecord};
        use crate::rng::RngStream;
        let bed = "chr14\t200\t230\tID=O;MOTIFS=GCR;STRUC=(GCR)n\n";
        let locus = parse_trgt_catalog(bed).ok()?.remove(0);
        let mut rng = RngStream::new(5, "WS2K_SHORT_ANCHOR");
        let mut rnd = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
                .collect()
        };
        let (mut lf, mut rf) = (rnd(200), rnd(200));
        if let Some(x) = piece {
            if left {
                lf[195..].copy_from_slice(x);
            } else {
                rf[..5].copy_from_slice(x);
            }
        }
        let rep = b"GCG".repeat(10);
        let ref_ctx =
            LocusRefContext::from_window(&locus, 0, &[&lf[..], &rep, &rf].concat()).ok()?;
        let lead = 150 - 30 - junk.len() - 5;
        let (seq, pos0) = if left {
            (
                [&lf[195..], junk, &rep, &rf[..lead]].concat(),
                195 - junk.len(),
            )
        } else {
            (
                [&lf[200 - lead..], &rep, junk, &rf[..5]].concat(),
                200 - lead,
            )
        };
        let mut qual = vec![37; 150];
        let tail = if left { 0..30 } else { 120..150 };
        qual[tail].fill(end_q);
        let pos0 = i64::try_from(pos0).ok()?;
        let read = RawReadRecord {
            qname: b"r".to_vec(),
            seq,
            qual,
            pos0,
            end0: pos0 + 150,
            mapq: 60,
            cigar_ops: vec![150 << 4],
            ..RawReadRecord::default()
        };
        let cfg = GenotypeConfig::default();
        let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &cfg);
        let reads = [read];
        let mut scratch = DecompScratch::default();
        let f = reconcile_and_classify_short(&reads, &locus, &ref_ctx, &prof, &mut scratch);
        Some((f.enclosing.len(), f.flanking_partials.len()))
    }

    /// OPMD prime3 harsh: a 5 bp flank match at the end of a Q3 tail is no anchor, the read only
    /// bounds the allele from below. A clean random 5 bp piece at Q37 anchors; a clean `GGGGC`
    /// after the `GCG` tract does not: the repeat explains it too (the sequence decides, not Q).
    /// Mirrored at the left end.
    #[test]
    fn weak_short_anchor_makes_a_partial() {
        for left in [false, true] {
            let side = if left { "left" } else { "right" };
            assert_eq!(
                classes(b"", 37, None, left),
                Some((1, 0)),
                "{side}: clean 5 bp anchor"
            );
            let junk = classes(b"CATCGCCC", 3, None, left);
            assert_eq!(junk, Some((0, 1)), "{side}: Q3 junk and 5 bp match");
            let gggg = if left { b"CGGGG" } else { b"GGGGC" };
            let repeat_like = classes(b"", 37, Some(gggg), left);
            assert_eq!(repeat_like, Some((0, 1)), "{side}: clean repeat-like piece");
        }
    }

    /// Partials of one 150 bp read on `SCA17 (CAG)n CAACAGCAA (CAG)n` whose 50 anchor bases sit
    /// in the 5' (`left`) or 3' flank and whose `tail` runs into the repeat.
    fn sca17_partials(tail: &[u8], left: bool) -> Vec<super::FlankingPartialFrag> {
        use crate::automaton::DecompScratch;
        use crate::catalog::parse_trgt_catalog;
        use crate::genotype::calibrate::SampleProfile;
        use crate::genotype::fragment::reconcile_and_classify_short;
        use crate::genotype::types::{GenotypeConfig, LocusRefContext, RawReadRecord};
        use crate::rng::RngStream;
        let bed = "chr6\t200\t269\tID=SCA17;MOTIFS=CAG;STRUC=(CAG)nCAACAGCAA(CAG)n\n";
        let Some(locus) = parse_trgt_catalog(bed).ok().and_then(|mut v| v.pop()) else {
            return Vec::new();
        };
        let mut rng = RngStream::new(7, "WS6J_SCA17_TAIL");
        let mut rnd = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
                .collect()
        };
        let (lf, rf) = (rnd(200), rnd(200));
        let rep = [b"CAG".repeat(10), b"CAACAGCAA".to_vec(), b"CAG".repeat(10)].concat();
        let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &[&lf[..], &rep, &rf].concat())
        else {
            return Vec::new();
        };
        let (seq, pos0) = if left {
            ([&lf[150..], &tail[..100]].concat(), 150)
        } else {
            ([&tail[tail.len() - 100..], &rf[..50]].concat(), 269 - 100)
        };
        let read = RawReadRecord {
            qname: b"r".to_vec(),
            seq,
            qual: vec![37; 150],
            pos0,
            end0: pos0 + 150,
            mapq: 60,
            cigar_ops: vec![150 << 4],
            ..RawReadRecord::default()
        };
        let cfg = GenotypeConfig::default();
        let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &cfg);
        let mut scratch = DecompScratch::default();
        reconcile_and_classify_short(&[read], &locus, &ref_ctx, &prof, &mut scratch)
            .flanking_partials
    }

    /// Snap, then clear: a 3' pure-`CAG` tail is snapped to the last tract; a 5' tail whose
    /// literal has a 1-base error (`CAACTGCAA`) keeps the strict exact-literal check, so its
    /// per-segment vote is cleared, yet it still votes in the 1-D model (`min_units`), with the
    /// literal flags taken from the snapped counts before the clear and `units` from the
    /// un-snapped decomposition.
    #[test]
    fn sca17_tails_snap_then_clear() {
        let three = sca17_partials(&b"CAG".repeat(40), false);
        assert_eq!(three.len(), 1, "{three:?}");
        let n = three[0].min_units;
        assert_eq!(three[0].segments, [0, 0, n], "{three:?}");
        assert!(!three[0].closes_count && !three[0].crosses_literal);
        assert_eq!(three[0].units.len(), n as usize, "{three:?}");

        let lit = |l: &[u8]| [b"CAG".repeat(12), l.to_vec(), b"CAG".repeat(30)].concat();
        let exact = sca17_partials(&lit(b"CAACAGCAA"), true);
        assert_eq!(exact.len(), 1, "{exact:?}");
        assert_eq!(exact[0].segments.first(), Some(&12), "{exact:?}");
        assert!(exact[0].crosses_literal, "{exact:?}");

        let typo = sca17_partials(&lit(b"CAACTGCAA"), true);
        assert_eq!(typo.len(), 1, "{typo:?}");
        assert!(typo[0].segments.is_empty(), "{typo:?}");
        assert!(typo[0].min_units >= 30, "{typo:?}");
        assert!(typo[0].crosses_literal && !typo[0].closes_count, "{typo:?}");
        assert!(!typo[0].units.is_empty(), "{typo:?}");
    }

    /// One 150 bp read on `(GCC)n` + an 82 bp literal that holds the 5' flank's last 7 bases
    /// 45 bp before its end (`DBQD2_XYLT1` `tail`, ws-16): the read starts at that copy, so
    /// those 7 bases are the literal's, not a short 5' anchor of a 0-unit enclosing allele.
    #[test]
    fn a_short_flank_piece_inside_a_literal_is_no_anchor() {
        use crate::automaton::DecompScratch;
        use crate::catalog::parse_trgt_catalog;
        use crate::genotype::calibrate::SampleProfile;
        use crate::genotype::fragment::reconcile_and_classify_short;
        use crate::genotype::types::{GenotypeConfig, LocusRefContext, RawReadRecord};
        use crate::rng::RngStream;
        let mut rng = RngStream::new(16, "WS16_LITERAL_ANCHOR");
        let mut rnd = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
                .collect()
        };
        let (lf, rf) = (rnd(200), rnd(200));
        let lit = [&rnd(30)[..], &lf[193..], &rnd(45)].concat();
        let lit_s = String::from_utf8_lossy(&lit);
        let bed = format!("chr1\t200\t312\tID=X;MOTIFS=GCC;STRUC=(GCC)n{lit_s}\n");
        let locus = parse_trgt_catalog(&bed).expect("catalog").remove(0);
        let window = [&lf[..], &b"GCC".repeat(10), &lit, &rf].concat();
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).expect("window");
        let read = RawReadRecord {
            qname: b"r".to_vec(),
            seq: [&lit[30..], &rf[..98]].concat(),
            qual: vec![37; 150],
            pos0: 260,
            end0: 410,
            mapq: 60,
            cigar_ops: vec![150 << 4],
            ..RawReadRecord::default()
        };
        let cfg = GenotypeConfig::default();
        let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &cfg);
        let mut scratch = DecompScratch::default();
        let f = reconcile_and_classify_short(&[read], &locus, &ref_ctx, &prof, &mut scratch);
        assert!(f.enclosing.is_empty(), "{:?}", f.enclosing.len());
    }
}
