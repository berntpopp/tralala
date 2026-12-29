//! Where the bases a read holds of its own template end.

use std::borrow::Cow;

use super::adapters::AdapterSeq;
use super::fragment::ClassifyEnv;
use super::fragment_anchor::{ReadAnchorHit, hamming_mismatches, hamming_within};
use super::params::ShortModelParams;
use super::types::{LocusRefContext, RawReadRecord};
use crate::catalog::LocusSpec;
use crate::num::{f64_to_u32_clamped, usize_to_f64};
use crate::seq::revcomp_bytes;

/// `seq_plus` bounds of the tail of a read anchored in one flank: up to the read end, less the
/// bases its alignment places past the tract (under `trim_max`).
pub(super) fn partial_repeat_bounds(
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

/// Whether the flank piece `[beg, end)` at an end of a fixed-end read, `min_anchor_bp` to twice
/// that long, differs from the flank in more bases than from the read one unit further in.
/// Every read of an allele ends at the same base there, so one repeat piece that passes for flank
/// makes a false allele (`EPM1_CSTB`, 14 bp with 5 wrong: 5/67 called 5/9, `GQ` 99).
pub(super) fn copies_the_repeat(
    seq: &[u8],
    (beg, end): (usize, usize),
    env: &ClassifyEnv<'_>,
) -> bool {
    let (bp, unit) = (end - beg, env.locus.primary_motif_len as usize);
    let (lf, rf) = env.ref_ctx.flanks(env.locus);
    let min_bp = env.p.min_anchor_bp;
    if !env.fixed_ends || !(min_bp..2 * min_bp).contains(&bp) {
        return false;
    }
    let (inner, flank) = if beg == 0 {
        (
            seq.get(unit..end + unit),
            lf.get(lf.len().saturating_sub(bp)..),
        )
    } else {
        (
            beg.checked_sub(unit).and_then(|b| seq.get(b..b + bp)),
            rf.get(..bp),
        )
    };
    let piece = &seq[beg..end];
    (inner.zip(flank))
        .is_some_and(|(i, f)| hamming_mismatches(piece, f) > hamming_mismatches(piece, i))
}

/// First base of the adapter at the end of `seq` (read direction), whose last `clip` bases the
/// aligner left out: the match must reach into them, as in [`RawReadRecord::insert_span`], but may
/// be cut off by the read end (`adapter_min_bp`) and hold a share of errors
/// (`adapter_max_mismatch`), which the exact 13-mer there does not allow. A piece that `genome`
/// (the reference window, read direction) reads as well is no adapter: `SCA3`'s flank
/// `CTG|TCTGAAAC` starts like `CTGTCTCTTATAC`.
fn adapter_start(
    seq: &[u8],
    clip: usize,
    (genome, p): (&[u8], &ShortModelParams),
) -> Option<usize> {
    let n = seq.len();
    let min_bp = p.amplicon.adapter_min_bp.max(1);
    let starts = |a: &[u8], s: usize| {
        let end = s + a.len().min(n - s);
        if end - s < min_bp || end <= n.saturating_sub(clip) {
            return false;
        }
        let allowed = p.amplicon.adapter_max_mismatch * usize_to_f64(end - s);
        let allowed = usize::try_from(f64_to_u32_clamped(allowed)).unwrap_or(0);
        hamming_within(&seq[s..end], a, allowed)
            .is_some_and(|off| !reads_on(genome, &seq[s.saturating_sub(p.min_anchor_bp)..end], off))
    };
    let known: Vec<&[u8]> = (p.adapters.fwd.iter().map(AdapterSeq::as_bytes))
        .filter(|a| !a.is_empty())
        .collect();
    (0..n).find(|&s| known.iter().any(|a| starts(a, s)))
}

/// Whether `genome` holds `piece` with at most `off` mismatches.
fn reads_on(genome: &[u8], piece: &[u8], off: usize) -> bool {
    (genome.windows(piece.len().max(1))).any(|w| hamming_within(w, piece, off).is_some())
}

/// `read` without the last `cut` bases it was sequenced in: its clip, then its alignment, shrink.
fn cut_end(read: &RawReadRecord, cut: usize) -> RawReadRecord {
    let mut r = read.clone();
    let (n, rev) = (r.seq.len(), r.is_reverse());
    let kept = if rev { cut..n } else { 0..n - cut };
    r.seq = r.seq[kept.clone()].to_vec();
    r.qual = r.qual.get(kept).map(<[u8]>::to_vec).unwrap_or_default();
    let cut = u32::try_from(cut).unwrap_or(u32::MAX);
    let ref_bp = i64::from(cut_cigar(&mut r.cigar_ops, cut, rev));
    if rev {
        r.lead_soft_clip = r.lead_soft_clip.saturating_sub(cut);
        r.pos0 += ref_bp;
    } else {
        r.trail_soft_clip = r.trail_soft_clip.saturating_sub(cut);
        r.end0 -= ref_bp;
    }
    r
}

/// Takes `cut` read bases off the end (`at_start`: the start) of `ops`, returning the reference
/// bases that went with them.
fn cut_cigar(ops: &mut Vec<u32>, mut cut: u32, at_start: bool) -> u32 {
    let mut ref_bp = 0;
    while cut > 0 && !ops.is_empty() {
        let at = if at_start { 0 } else { ops.len() - 1 };
        let (len, op) = (ops[at] >> 4, ops[at] & 0xf);
        // Read bases: M I S = X; reference bases: M D N = X.
        let (in_read, in_ref) = (
            matches!(op, 0 | 1 | 4 | 7 | 8),
            matches!(op, 0 | 2 | 3 | 7 | 8),
        );
        let gone = if in_read { len.min(cut) } else { len };
        ref_bp += if in_ref { gone } else { 0 };
        cut -= if in_read { gone } else { 0 };
        if gone == len {
            ops.remove(at);
        } else {
            ops[at] = ((len - gone) << 4) | op;
        }
    }
    ref_bp
}

/// `reads` cut where they run on into the adapter. The reads of a template shorter than they are
/// saw all of it, but their adapter hides the far flank piece next to a flank that looks like the
/// repeat (`OPMD_PABPN1`), and its bases decode as units of a longer allele.
pub(super) fn without_adapters<'a>(
    reads: &'a [RawReadRecord],
    ref_ctx: &LocusRefContext,
    p: &ShortModelParams,
) -> Cow<'a, [RawReadRecord]> {
    let plus = ref_ctx.ref_window.as_slice();
    let minus = revcomp_bytes(plus);
    let end = |r: &RawReadRecord| {
        let clip = match (r.is_unmapped(), r.is_reverse()) {
            (true, _) => r.seq.len(),
            (_, true) => r.lead_soft_clip as usize,
            (_, false) => r.trail_soft_clip as usize,
        };
        let at = if clip == 0 {
            None
        } else if r.is_reverse() {
            adapter_start(&revcomp_bytes(&r.seq), clip, (&minus, p))
        } else {
            adapter_start(&r.seq, clip, (plus, p))
        };
        at.map(|s| r.seq.len() - s)
    };
    let cuts: Vec<Option<usize>> = reads.iter().map(end).collect();
    if cuts.iter().all(Option::is_none) {
        return Cow::Borrowed(reads);
    }
    let cut =
        |(r, c): (&RawReadRecord, &Option<usize>)| c.map_or_else(|| r.clone(), |c| cut_end(r, c));
    Cow::Owned(reads.iter().zip(&cuts).map(cut).collect())
}

#[cfg(test)]
#[path = "read_tail_pack_tests.rs"]
mod pack_tests;

#[cfg(test)]
mod tests {
    use super::{cut_cigar, without_adapters};
    use crate::genotype::params::ShortModelParams;
    use crate::genotype::types::{LocusRefContext, RawReadRecord};

    const FLANK: &[u8] = b"TTGACCTGATTACCATGGTC";

    fn read(tail: &[u8], clip: u32) -> RawReadRecord {
        let seq = [FLANK, tail].concat();
        let n = u32::try_from(seq.len()).unwrap_or(0);
        RawReadRecord {
            qual: vec![30; seq.len()],
            seq,
            ref_id: 0,
            pos0: 100,
            end0: 100 + i64::from(n - clip),
            trail_soft_clip: clip,
            cigar_ops: vec![(n - clip) << 4, (clip << 4) | 4],
            ..RawReadRecord::default()
        }
    }

    fn kept(r: &RawReadRecord) -> RawReadRecord {
        let ref_ctx = LocusRefContext {
            win_start0: 100,
            win_end0: 120,
            ref_window: FLANK.to_vec().into(),
            ref_bases: Vec::new(),
            has_pad_base: false,
        };
        without_adapters(
            std::slice::from_ref(r),
            &ref_ctx,
            &ShortModelParams::default(),
        )[0]
        .clone()
    }

    #[test]
    fn a_read_is_cut_where_its_clipped_end_starts_an_adapter() {
        // Whole, with two wrong bases, and cut off by the read end.
        for tail in [&b"AGATCGGAAGAGCACACG"[..], b"AGCTCGGTAGAGC", b"AGATCGGAA"] {
            let clip = u32::try_from(tail.len()).unwrap_or(0);
            let r = kept(&read(tail, clip));
            assert_eq!((r.seq.as_slice(), r.qual.len()), (FLANK, FLANK.len()));
            assert_eq!((r.end0, r.trail_soft_clip), (120, 0));
            assert_eq!(r.cigar_ops, [20 << 4]);
        }
        // Too short a piece, too many errors, and genome the aligner placed.
        for (tail, clip) in [
            (&b"AGATCGGA"[..], 8),
            (b"AGCTCGGTAGTGC", 13),
            (b"AGATCGGAA", 0),
        ] {
            assert_eq!(kept(&read(tail, clip)).seq.len(), 20 + tail.len());
        }
    }

    /// The aligner placed three adapter bases by chance; on the reverse strand they lead.
    #[test]
    fn a_cut_takes_the_placed_adapter_bases_too() {
        let r = kept(&read(b"AGATCGGAAGAGC", 10));
        assert_eq!((r.end0, r.trail_soft_clip), (120, 0));
        let mut rev = read(b"AGATCGGAAGAGC", 10);
        rev.seq = crate::seq::revcomp_bytes(&rev.seq);
        rev.flag = 0x10;
        (rev.lead_soft_clip, rev.trail_soft_clip) = (10, 0);
        rev.cigar_ops = vec![(10 << 4) | 4, 23 << 4];
        let r = kept(&rev);
        assert_eq!(r.seq, crate::seq::revcomp_bytes(FLANK));
        assert_eq!((r.pos0, r.end0, r.lead_soft_clip), (103, 123, 0));
        assert_eq!(r.cigar_ops, [20 << 4]);
    }

    /// 4S 2I 3D 10M: seven read bases off the start take the deletion and one matched base.
    #[test]
    fn a_cut_counts_read_and_reference_bases_apart() {
        let mut ops = vec![(4 << 4) | 4, (2 << 4) | 1, (3 << 4) | 2, 10 << 4];
        assert_eq!(cut_cigar(&mut ops, 7, true), 4);
        assert_eq!(ops, [9 << 4]);
    }
}
