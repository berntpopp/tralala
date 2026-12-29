//! Background read pairs far from a short-read locus, skipped before flank anchoring.

use std::cmp::Reverse;
use std::collections::BTreeMap;

use crate::catalog::LocusSpec;
use crate::genotype::fragment_anchor::best_irr_motif_purity_with_kmers;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{LocusRefContext, RawReadRecord};
use crate::genotype::unit_kmers::UnitKmers;
use crate::num::usize_to_f64;
use crate::seq::repeat_edits;

/// Most common contig id among mapped reads overlapping the locus (ties: smallest id), if any.
/// A majority, not the first read: a rescued mate on another contig at these coordinates may lead.
pub(crate) fn locus_contig(reads: &[RawReadRecord], locus: &LocusSpec) -> Option<i32> {
    let mapped = reads.iter().filter(|r| !r.is_unmapped());
    majority_contig(mapped.map(|r| (r.ref_id, (r.pos0, r.end0))), locus)
}

/// [`locus_contig`] from the `(contig id, [pos0, end0))` of the mapped reads.
pub(crate) fn majority_contig(
    placed: impl Iterator<Item = (i32, (i64, i64))>,
    locus: &LocusSpec,
) -> Option<i32> {
    let (start, end) = (
        i64::try_from(locus.start0).ok()?,
        i64::try_from(locus.end).ok()?,
    );
    let mut counts: BTreeMap<i32, usize> = BTreeMap::new();
    for (id, _) in placed.filter(|&(_, (pos0, end0))| pos0 < end && end0 > start) {
        *counts.entry(id).or_default() += 1;
    }
    counts
        .into_iter()
        .max_by_key(|&(id, n)| (n, Reverse(id)))
        .map(|(id, _)| id)
}

/// Both mates mapped on the locus contig and, padded by their full length (any soft clip), at
/// least `background_margin_bp` (flank probes are <= 64 bp plus rescue windows) from the repeat on the same side: they hold no flank-adjacent
/// sequence, so only a pair with a repeat-pure mate could count (pure IRR, or an anchored IRR whose
/// in-repeat mate bwa rescued beside the anchor): the pair is skipped only if neither mate is pure. Anchoring such pairs was ~70 % of classification time on +-2 kb windows.
pub(crate) fn is_distant_background(
    (r1, r2): (&RawReadRecord, &RawReadRecord),
    locus: &LocusSpec,
    (contig, unit_kmers): (Option<i32>, Option<&UnitKmers>),
    p: &ShortModelParams,
) -> bool {
    let (Some(contig), Ok(start), Ok(end)) = (
        contig,
        i64::try_from(locus.start0),
        i64::try_from(locus.end),
    ) else {
        return false;
    };
    // `Some(true)`: right of the locus, `Some(false)`: left, `None`: near, unmapped or elsewhere.
    let side = |r: &RawReadRecord| {
        let pad = i64::try_from(r.seq.len()).unwrap_or(i64::MAX >> 2) + p.background_margin_bp;
        if r.is_unmapped() || r.ref_id != contig {
            None
        } else if r.end0 + pad < start {
            Some(false)
        } else if r.pos0 - pad > end {
            Some(true)
        } else {
            None
        }
    };
    let (Some(side1), Some(side2)) = (side(r1), side(r2)) else {
        return false;
    };
    if side1 != side2 {
        return false;
    }
    let min_pur = if unit_kmers.is_some() {
        p.pair_irr_min_purity_kmers
    } else {
        p.pair_irr_min_purity
    };
    let pure = |r: &RawReadRecord| {
        best_irr_motif_purity_with_kmers(&r.seq, locus, unit_kmers, p.purity_phase_window_bp)
            .is_some_and(|(_, p)| p >= min_pur)
    };
    !pure(r1) && !pure(r2)
}

/// Same-side distant background filter for a 1- or 2-read template group before thinning:
/// filters outer-edge `MAPQ >= 10` flank reads whose same-side mate was skipped by `RescuePlan`
/// identically to pairs whose mates were rescued (`P5a`).
pub(crate) fn is_distant_background_group(
    grp: &[&RawReadRecord],
    locus: &LocusSpec,
    ctx: (Option<i32>, Option<&UnitKmers>),
    p: &ShortModelParams,
) -> bool {
    match grp {
        [r1, r2, ..] => is_distant_background((r1, r2), locus, ctx, p),
        [r] => is_distant_background_single(r, locus, ctx, p),
        [] => false,
    }
}

fn is_distant_background_single(
    r: &RawReadRecord,
    locus: &LocusSpec,
    (contig, unit_kmers): (Option<i32>, Option<&UnitKmers>),
    p: &ShortModelParams,
) -> bool {
    let (Some(contig), Ok(start), Ok(end)) = (
        contig,
        i64::try_from(locus.start0),
        i64::try_from(locus.end),
    ) else {
        return false;
    };
    if !r.is_paired()
        || r.is_unmapped()
        || r.is_mate_unmapped()
        || r.mapq < 10
        || r.ref_id != contig
        || r.next_ref_id != contig
        || r.next_pos0 < 0
    {
        return false;
    }
    let len = i64::try_from(r.seq.len()).unwrap_or(i64::MAX >> 2);
    let pad = len + p.background_margin_bp;
    let same_left = r.end0 + pad < start && r.next_pos0 + len + pad < start;
    let same_right = r.pos0 - pad > end && r.next_pos0 - pad > end;
    if !same_left && !same_right {
        return false;
    }
    let min_pur = if unit_kmers.is_some() {
        p.pair_irr_min_purity_kmers
    } else {
        p.pair_irr_min_purity
    };
    !best_irr_motif_purity_with_kmers(&r.seq, locus, unit_kmers, p.purity_phase_window_bp)
        .is_some_and(|(_, pur)| pur >= min_pur)
}

/// Inserted plus deleted bases of `r`'s `CIGAR`.
pub(crate) fn indel_bp(r: &RawReadRecord) -> u32 {
    (r.cigar_ops.iter())
        .filter(|&&op| matches!(op & 0xF, 1 | 2))
        .map(|&op| op >> 4)
        .sum()
}

/// Whether `r`'s own alignment explains it: mapped at `elsewhere_min_mapq`, its clips and indels
/// within `elsewhere_max_clip_bp` and `elsewhere_max_indel_bp` (the rule shared by
/// [`is_placed_elsewhere`] and the tandem-copy junction checks).
pub(crate) fn alignment_explains(r: &RawReadRecord, p: &ShortModelParams) -> bool {
    !r.is_unmapped()
        && r.mapq >= p.elsewhere_min_mapq
        && r.lead_soft_clip + r.trail_soft_clip <= p.elsewhere_max_clip_bp
        && indel_bp(r) <= p.elsewhere_max_indel_bp
}

/// A mapped read off the locus window whose own alignment explains it (`MAPQ`, clip and indel within
/// the `elsewhere_*` limits) and that is not repeat-pure: its flank bases also exist at that site, a
/// paralogous copy, so the tract it carries is that copy's (NOTCH2NL rescued mates, WS-2P). An
/// expanded locus read parked there needs a clip or a long indel and is kept; pure `IRR`s are kept.
pub(crate) fn is_placed_elsewhere(
    r: &RawReadRecord,
    (locus, ref_ctx): (&LocusSpec, &LocusRefContext),
    (contig, unit_kmers): (Option<i32>, Option<&UnitKmers>),
    p: &ShortModelParams,
) -> bool {
    let (Some(contig), Ok(beg), Ok(end)) = (
        contig,
        i64::try_from(ref_ctx.win_start0),
        i64::try_from(ref_ctx.win_end0),
    ) else {
        return false;
    };
    if r.is_unmapped() || r.mapq < p.elsewhere_min_mapq {
        return false;
    }
    if r.ref_id == contig && r.pos0 < end && r.end0 > beg {
        return false;
    }
    alignment_explains(r, p)
        && !best_irr_motif_purity_with_kmers(&r.seq, locus, unit_kmers, p.purity_phase_window_bp)
            .is_some_and(|(_, pur)| pur >= p.anchored_irr_min_purity)
}

/// [`IrrRobustParams::flank_mate_err_ratio`](super::irr_robust::IrrRobustParams): an in-repeat
/// mate aligned (`elsewhere_min_mapq`) in the locus window clear of the tract, whose alignment
/// there costs fewer edits (mismatches, indel and clipped bp) than aligning it to the pure
/// `motif` repeat does ([`repeat_edits`], indels counted as one edit each on both sides), is that
/// flank stretch's read.
pub(crate) fn is_flank_placed(
    r: &RawReadRecord,
    (locus, ref_ctx): (&LocusSpec, &LocusRefContext),
    (contig, motif): (Option<i32>, &[u8]),
    p: &ShortModelParams,
) -> bool {
    let ratio = p.irr_robust.flank_mate_err_ratio;
    let (Ok(win), Ok(start), Ok(end)) = (
        i64::try_from(ref_ctx.win_start0),
        i64::try_from(locus.start0),
        i64::try_from(locus.end),
    ) else {
        return false;
    };
    let placed =
        !r.is_unmapped() && r.mapq >= p.elsewhere_min_mapq && contig.is_none_or(|c| c == r.ref_id);
    let clear = r.end0 <= start || r.pos0 >= end;
    if ratio <= 0.0 || !placed || !clear || r.pos0 < win {
        return false;
    }
    let (edits, compared) = alignment_edits(r, &ref_ctx.ref_window, r.pos0 - win);
    let flank_err = usize_to_f64(edits + r.seq.len().saturating_sub(compared));
    flank_err < ratio * usize_to_f64(repeat_edits(&r.seq, motif))
}

/// `(mismatched aligned plus deleted bp, compared read bases)` of `r`'s alignment against
/// `window` (the read starts at its offset `off`); bases past the window are not compared.
fn alignment_edits(r: &RawReadRecord, window: &[u8], off: i64) -> (usize, usize) {
    let (mut rp, mut qp, mut edits, mut seen) = (off, 0_usize, 0_usize, 0_usize);
    for &op in &r.cigar_ops {
        let n = (op >> 4) as usize;
        match op & 0xF {
            0 | 7 | 8 => {
                for k in 0..n {
                    let w = usize::try_from(rp).ok().and_then(|i| window.get(i + k));
                    if let (Some(w), Some(b)) = (w, r.seq.get(qp + k)) {
                        seen += 1;
                        edits += usize::from(!w.eq_ignore_ascii_case(b));
                    }
                }
                (rp, qp) = (rp + i64::try_from(n).unwrap_or(0), qp + n);
            }
            1 | 4 => qp += n,
            2 | 3 => {
                edits += n;
                rp += i64::try_from(n).unwrap_or(0);
            }
            _ => {}
        }
    }
    (edits, seen)
}

#[cfg(test)]
mod tests {
    use super::{is_distant_background, is_placed_elsewhere, locus_contig, repeat_edits};
    use crate::catalog::parse_trgt_catalog;
    use crate::genotype::params::ShortModelParams;
    use crate::genotype::types::{LocusRefContext, RawReadRecord};

    fn read(ref_id: i32, pos0: i64, seq: &[u8]) -> RawReadRecord {
        RawReadRecord {
            seq: seq.to_vec(),
            qual: vec![37; seq.len()],
            ref_id,
            pos0,
            end0: pos0 + i64::try_from(seq.len()).unwrap_or(0),
            mapq: 60,
            cigar_ops: vec![u32::try_from(seq.len()).unwrap_or(0) << 4],
            ..RawReadRecord::default()
        }
    }

    /// Locus at 5000-5030: a pair is background only when both mates sit >= 150 + 200 bp away
    /// on one side of it, on its contig, and neither is repeat-pure.
    #[test]
    fn distant_background_rules() -> Result<(), String> {
        let locus = parse_trgt_catalog("chr1\t5000\t5030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
            .map_err(|e| e.to_string())?
            .remove(0);
        let flank: Vec<u8> = (0..150_usize)
            .map(|i| b"ACGT"[(i * 7 + (i >> 2)) % 4])
            .collect();
        let pure = b"CAG".repeat(50);
        let bg = |a: &RawReadRecord, b: &RawReadRecord| {
            is_distant_background(
                (a, b),
                &locus,
                (Some(0), None),
                &ShortModelParams::default(),
            )
        };
        let (far_l1, far_l2) = (read(0, 1_000, &flank), read(0, 1_300, &flank));
        assert!(bg(&far_l1, &far_l2), "both far left");
        assert!(
            bg(&read(0, 8_000, &flank), &read(0, 8_300, &flank)),
            "both far right"
        );
        assert!(
            !bg(&far_l1, &read(0, 8_000, &flank)),
            "opposite sides span the locus"
        );
        assert!(
            !bg(&far_l1, &read(0, 4_600, &flank)),
            "a mate within pad + margin"
        );
        assert!(
            !bg(&far_l1, &read(1, 1_300, &flank)),
            "a mate on another contig"
        );
        assert!(
            !bg(&read(0, 1_000, &pure), &read(0, 1_300, &pure)),
            "a pure-IRR pair"
        );
        // bwa's mate rescue can park an in-repeat mate beside a distant anchor: an anchored IRR
        // (reseq2 ZIC3 beyond_2x 10/85 called 10/84 while these were skipped).
        assert!(
            !bg(&far_l1, &read(0, 1_300, &pure)),
            "one pure mate is an anchored IRR"
        );
        assert!(
            !is_distant_background(
                (&far_l1, &far_l2),
                &locus,
                (None, None),
                &ShortModelParams::default()
            ),
            "no contig"
        );
        Ok(())
    }

    /// An off-contig read at the locus coordinates listed first does not set the locus contig.
    #[test]
    fn locus_contig_is_the_majority_overlapping_contig() -> Result<(), String> {
        let locus = parse_trgt_catalog("chr1\t5000\t5030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
            .map_err(|e| e.to_string())?
            .remove(0);
        let seq = b"ACGT".repeat(25);
        let on = |id| read(id, 4_990, &seq);
        let reads = [on(7), on(2), read(7, 900, &seq), on(2), on(2)];
        assert_eq!(locus_contig(&reads, &locus), Some(2));
        assert_eq!(
            locus_contig(&[on(7), on(2)], &locus),
            Some(2),
            "tie: smallest id"
        );
        assert_eq!(
            locus_contig(&reads[2..3], &locus),
            None,
            "no overlapping read"
        );
        Ok(())
    }

    /// Locus 5000-5030 in window 0-10000: a clean `MAPQ` >= 5 read placed off the window is the
    /// copy's evidence; a near tie (`MAPQ` < 5), a clipped or long-indel alignment, a read in the window
    /// and a repeat-pure read are kept.
    #[test]
    fn placed_elsewhere_rules() -> Result<(), String> {
        let locus = parse_trgt_catalog("chr1\t5000\t5030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
            .map_err(|e| e.to_string())?
            .remove(0);
        let ctx = LocusRefContext::from_window(&locus, 0, &vec![b'A'; 10_000])
            .map_err(|e| e.to_string())?;
        let flank: Vec<u8> = (0..150_usize)
            .map(|i| b"ACGT"[(i * 7 + (i >> 2)) % 4])
            .collect();
        let p = ShortModelParams::default();
        let f = |r: &RawReadRecord| is_placed_elsewhere(r, (&locus, &ctx), (Some(0), None), &p);
        let mut far = read(0, 900_000, &flank);
        assert!(f(&far), "clean copy placement");
        assert!(f(&read(3, 5_000, &flank)), "another contig");
        assert!(!f(&read(0, 4_900, &flank)), "inside the window");
        assert!(!f(&read(0, 900_000, &b"CAG".repeat(50))), "repeat-pure IRR");
        far.lead_soft_clip = 30;
        assert!(
            !f(&far),
            "clipped: an expanded locus read parked at the copy"
        );
        far.lead_soft_clip = 0;
        far.cigar_ops = vec![60 << 4, (9 << 4) | 1, 81 << 4];
        assert!(!f(&far), "a 9 bp insertion");
        far.cigar_ops = vec![150 << 4];
        far.mapq = 4;
        assert!(!f(&far), "MAPQ 4 nearly ties the locus");
        Ok(())
    }

    /// One inserted, one substituted base cost one edit each, on either strand and any phase.
    #[test]
    fn repeat_edits_count_an_indel_once() {
        let pure = b"CCAT".repeat(38);
        let ins = [&pure[..135], b"G", &pure[135..150]].concat();
        assert_eq!(repeat_edits(&ins, b"ATCC"), 1);
        let mut sub = crate::seq::revcomp_bytes(&pure[2..140]);
        sub[60] = b'C';
        assert_eq!(repeat_edits(&sub, b"ATCC"), 1);
        assert_eq!(repeat_edits(&pure[1..], b"ATCC"), 0);
    }
}
