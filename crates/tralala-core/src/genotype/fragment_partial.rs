//! Flanking partials (`hit.seq_plus` tails anchored in one flank) and enclosing reads, both cut
//! of chance-level read ends (WS-2K).

use std::collections::{BTreeMap, BTreeSet};

use super::{
    ClassifiedFragments, ClassifyEnv, ClassifySink, EnclosingFrag, FlankingPartialFrag,
    build_enclosing_frag,
};
use crate::automaton::{DecompScratch, decompose_slice};
use crate::catalog::LocusSpec;
use crate::genotype::edge_chance::shift_far_llrs;
use crate::genotype::fragment_anchor::ReadAnchorHit;
use crate::genotype::segment_states::partial_closes_count;
use crate::genotype::types::RawReadRecord;
use crate::genotype::weak_anchor::partial_far_llrs;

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
    let (beg, end) = partial_repeat_bounds(read, hit, (env.locus, env.p.partial_trim_max_bp))?;
    partial_cut(
        hit,
        (beg, end),
        (hit.left_end.is_some(), mapq),
        env,
        scratch,
    )
}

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
    let dec = decompose_slice(locus, tail_s, qs_opt, true, scratch);
    if dec.repcn == 0 || dec.purity < p.partial_min_purity {
        return None;
    }
    let (fb, fe) = if left { (beg, end + k) } else { (beg - k, end) };
    let full = (
        &hit.seq_plus[fb..fe],
        hit.qual_plus.get(fb..fe).unwrap_or(&[]),
    );
    let far = shift_far_llrs(partial_far_llrs(full, (left, dec.purity), env), k);
    let segs = (dec.branch_id.as_str(), dec.segment_counts.as_slice());
    let from_seg0 = left != locus.orientation_flip;
    let closes_count = partial_closes_count(locus, segs, from_seg0, p.segment_min_run);
    Some(FlankingPartialFrag {
        min_units: dec.repcn,
        overhang_bp: u32::try_from(tail_s.len()).unwrap_or(0),
        mapq,
        branch_id: dec.branch_id,
        segments: dec.segment_counts,
        from_seg0,
        far_llrs: far,
        closes_count,
    })
}

/// An enclosing read whose repeat has one chance-level end: trimmed, it is an allele with a
/// non-motif insertion next to that flank; untrimmed-as-partial, a read with junk there.
pub(super) struct EdgeCut {
    /// Cut side and the repeat piece's `edge_insert_key_bp` bases next to that flank.
    key: (bool, Vec<u8>),
    /// The template ([`super::molecule_key`]): PCR copies of one junk read are one molecule.
    molecule: Vec<u8>,
    trimmed: EnclosingFrag,
    partial: Option<FlankingPartialFrag>,
}

/// An enclosing read ([`build_enclosing_frag`]), unless its repeat has chance-level ends
/// ([`EdgeChance`](crate::genotype::edge_chance::EdgeChance)): both make it nothing, one an
/// [`EdgeCut`] that [`settle_edge_cuts`] resolves.
pub(super) fn push_enclosing(
    sink: &mut ClassifySink,
    (hit, (le, rs)): (&ReadAnchorHit, (usize, usize)),
    (mapq, span, molecule): (u8, Option<i64>, Vec<u8>),
    env: &ClassifyEnv<'_>,
    scratch: &mut DecompScratch,
) {
    // A flank piece shorter than `min_anchor_bp` at the read end is an anchor only if its bases
    // read as that flank by `short_anchor_min_llr` (WS-2B weak anchor); a 5 bp chance match in a
    // Q2 tail is no repeat end, and the read is a partial whose far flank is weighed instead.
    let n = hit.seq_plus.len();
    let short = |bp: usize| bp < env.p.min_anchor_bp;
    let (short_l, short_r) = (short(le), short(n - rs));
    if short_l != short_r {
        let (bounds, k) = if short_r {
            ((le, n), n - rs)
        } else {
            ((0, rs), le)
        };
        if !far_flank_explains(
            hit,
            bounds,
            (short_r, k, env.p.short_anchor_min_llr),
            env,
            scratch,
        ) {
            let fp = partial_cut(hit, bounds, (short_r, mapq), env, scratch);
            sink.frags.flanking_partials.extend(fp);
            return;
        }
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

    /// Enclosing and partial counts of one 150 bp read ending in the right flank's first 5 bases
    /// after `junk` (its last 30 bases at `tail_q`) on a `(GCR)10` locus.
    fn classes(junk: &[u8], tail_q: u8) -> Option<(usize, usize)> {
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
        let (left, right) = (rnd(200), rnd(200));
        let window = [&left[..], &b"GCG".repeat(10), &right].concat();
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).ok()?;
        let lead = 150 - 30 - junk.len() - 5;
        let seq = [&left[200 - lead..], &b"GCG".repeat(10), junk, &right[..5]].concat();
        let mut qual = vec![37; 120];
        qual.resize(150, tail_q);
        let read = RawReadRecord {
            qname: b"r".to_vec(),
            seq,
            qual,
            pos0: i64::try_from(200 - lead).ok()?,
            end0: 350,
            mapq: 60,
            cigar_ops: vec![150 << 4],
            ..RawReadRecord::default()
        };
        let cfg = GenotypeConfig::default();
        let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &cfg);
        let reads = [read];
        let f = reconcile_and_classify_short(
            &reads,
            &locus,
            &ref_ctx,
            &prof,
            &mut DecompScratch::default(),
        );
        Some((f.enclosing.len(), f.flanking_partials.len()))
    }

    /// OPMD prime3 harsh: a 5 bp flank match at the end of a Q3 tail is no anchor, the read only
    /// bounds the allele from below; the same 5 bases at Q37 still anchor it.
    #[test]
    fn weak_short_anchor_makes_a_partial() {
        assert_eq!(classes(b"", 37), Some((1, 0)), "clean 5 bp anchor");
        assert_eq!(
            classes(b"CATCGCCC", 3),
            Some((0, 1)),
            "Q3 junk and 5 bp match"
        );
    }
}
