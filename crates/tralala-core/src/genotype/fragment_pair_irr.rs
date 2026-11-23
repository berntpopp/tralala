//! Pure-repeat (`PairedIrr`) pairs found while classifying one locus, and where they end up.

use super::{AnchoredIrrFrag, ClassifiedFragments, ClassifyEnv, FlankingPartialFrag};
use crate::genotype::fragment_anchor::ReadAnchorHit;
use crate::genotype::types::RawReadRecord;

#[derive(Clone)]
pub(super) struct PendingPairedIrr {
    pub(super) motif: Vec<u8>,
    pub(super) qname: Vec<u8>,
    /// The pair's partial when a weakly mapped read hit a flank: kept local if the locus has
    /// no anchored IRR of the motif (it would get no pool share and lose its deepest bound).
    pub(super) fallback: Option<FlankingPartialFrag>,
}

pub(super) fn try_pure_paired_irr(
    pair: (&RawReadRecord, &RawReadRecord),
    hits: (&ReadAnchorHit, &ReadAnchorHit),
    env: &ClassifyEnv<'_>,
) -> Option<PendingPairedIrr> {
    let (r1, r2) = pair;
    // A flank hit on a read too weakly mapped to anchor an IRR (a pair bwa parked here) places nothing.
    let placed = |r: &RawReadRecord, h: &ReadAnchorHit| {
        (h.left_end.is_some() || h.right_start.is_some())
            && (r.is_unmapped() || r.mapq >= env.p.min_irr_anchor_mapq)
    };
    // Dropped ambiguous anchors (a tandem copy's read) make no in-repeat read.
    if placed(r1, hits.0) || placed(r2, hits.1) || hits.0.ambiguous_end || hits.1.ambiguous_end {
        return None;
    }
    let uk = env.unit_kmers();
    let min_pur = if uk.is_some() {
        env.p.pair_irr_min_purity_kmers
    } else {
        env.p.pair_irr_min_purity
    };
    let (cm1, p1) = env.irr_purity(&r1.seq)?;
    let (cm2, p2) = env.irr_purity(&r2.seq)?;
    let same_vntr = cm1 == cm2
        || (env.locus.canonical_motifs.contains(&cm1) && env.locus.canonical_motifs.contains(&cm2));
    (p1 >= min_pur && p2 >= min_pur && same_vntr).then(|| PendingPairedIrr {
        motif: cm1,
        qname: r1.qname.clone(),
        fallback: None,
    })
}

/// An anchored IRR whose anchor mate reads no more flank than the pool's pure band on its side
/// (`SampleProfile::pure_pad_bp`) is a pure pair, as the rates class it, wherever the aligner
/// put it (ws-42e); any other is the anchored IRR itself.
pub(super) fn push_anchored_irr(
    sink: &mut super::ClassifySink,
    airr: AnchoredIrrFrag,
    qname: &[u8],
    pads: [usize; 2],
) {
    if airr.anchor_dist_bp as usize > pads[usize::from(!airr.anchored_left)] {
        sink.frags.anchored_irrs.push(airr);
        return;
    }
    sink.pending_irrs.push(PendingPairedIrr {
        motif: airr.canonical_motif,
        qname: qname.to_vec(),
        fallback: None,
    });
}

/// Whether either read of a [`try_pure_paired_irr`] pair hit a flank.
pub(super) fn has_flank_hit(hits: (&ReadAnchorHit, &ReadAnchorHit)) -> bool {
    [hits.0, hits.1]
        .iter()
        .any(|h| h.left_end.is_some() || h.right_start.is_some())
}

/// Pools each pair as a local `PairedIrr`, except a weak-flank pair at a locus without an anchored
/// IRR of its motif (an expanded `NOTCH2NLC` behind a paralogous flank), which stays a partial.
pub(super) fn settle_pending_irrs(pending: Vec<PendingPairedIrr>, frags: &mut ClassifiedFragments) {
    for irr in pending {
        let anchored = frags
            .anchored_irrs
            .iter()
            .any(|a| a.canonical_motif == irr.motif);
        match irr.fallback {
            Some(fp) if !anchored => frags.flanking_partials.push(fp),
            _ => {
                let set = frags.local_paired_irrs.entry(irr.motif).or_default();
                set.insert(irr.qname);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::automaton::DecompScratch;
    use crate::catalog::parse_trgt_catalog;
    use crate::degenerate::Families;
    use crate::genotype::types::{LocusRefContext, RawReadRecord};
    use crate::genotype::{GenotypeConfig, LocusHarvestInput, initial_locus_motif_weights};

    fn rec(qname: &str, seq: &[u8], (pos0, flag, mapq): (i64, u16, u8)) -> RawReadRecord {
        RawReadRecord {
            qname: qname.as_bytes().to_vec(),
            seq: seq.to_vec(),
            qual: vec![35; seq.len()],
            pos0,
            end0: pos0 + i64::try_from(seq.len()).unwrap_or(0),
            mapq,
            flag,
            cigar_ops: vec![u32::try_from(seq.len()).unwrap_or(0) << 4],
            ..RawReadRecord::default()
        }
    }

    /// A pure-repeat pair whose only anchor is `k` (12) flank bases on a MAPQ-2 read (GLS
    /// `.c2.1:338` parked at the locus, its mate on another CAG tract), beside a confident pair
    /// anchored 30 bp, past this flank's 27 bp pooled band (ws-42e). Returns (in the pool, as a
    /// partial).
    fn weak_pair_fate(
        (anchor_mapq, k): (u8, usize),
        with_anchored_irr: bool,
    ) -> Result<(bool, bool), String> {
        let lf = b"ACGTTGCATGACCTAGGTCA".repeat(30);
        let rf = b"TTGACCGATCAGGTACCATG".repeat(30);
        let locus = parse_trgt_catalog("chr1\t600\t660\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
            .map_err(|e| e.to_string())?
            .remove(0);
        let hap = [lf.as_slice(), &b"CAG".repeat(20), &rf].concat();
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &hap).map_err(|e| e.to_string())?;
        let mut reads = Vec::new();
        for h in (0..hap.len() - 400).step_by(7) {
            let (p1, p2) = (
                i64::try_from(h).unwrap_or(0),
                i64::try_from(h + 250).unwrap_or(0),
            );
            let q = format!("bg{h}");
            reads.push(rec(&q, &hap[h..h + 150], (p1, 0x63, 60)));
            reads.push(rec(&q, &hap[h + 250..h + 400], (p2, 0x93, 60)));
        }
        let cag = b"CAG".repeat(50);
        let pure = cag.clone();
        let mut pair = |q: &str, (mapq, k): (u8, usize)| {
            let anchored = [&lf[600 - k..], &cag[..150 - k]].concat();
            let pos = i64::try_from(600 - k).unwrap_or(0);
            let a = RawReadRecord {
                next_ref_id: 1,
                ..rec(q, &anchored, (pos, 0x41, mapq))
            };
            let b = RawReadRecord {
                ref_id: 1,
                ..rec(q, &pure, (9_000, 0x81, 7))
            };
            reads.extend([a, b]);
        };
        pair("weak", (anchor_mapq, k));
        if with_anchored_irr {
            pair("conf", (60, 30));
        }
        let inp = LocusHarvestInput {
            locus: &locus,
            ref_ctx: &ref_ctx,
            reads: &reads,
        };
        let mut cfg = GenotypeConfig::default();
        // A WGS sample with its own GC curve: the pooled band applies (ws-36c r6).
        cfg.short_model.gc_dropout.sample_survival = Some(0.70);
        let (_, locals, _, prep) =
            initial_locus_motif_weights(&inp, &cfg, &mut DecompScratch::new(), &Families::new());
        let pooled = locals.values().any(|s| s.contains(b"weak".as_slice()));
        let deep = prep.is_some_and(|p| {
            p.frags
                .flanking_partials
                .iter()
                .any(|f| f.overhang_bp >= 130)
        });
        Ok((pooled, deep))
    }

    #[test]
    fn a_weakly_anchored_pure_pair_is_pooled_beside_an_anchored_irr() -> Result<(), String> {
        assert_eq!(weak_pair_fate((2, 12), true)?, (true, false));
        // MAPQ 60 places it past the pooled band: an anchored IRR, not a paired one; within the
        // band it is a pure pair either way (ws-42e).
        assert!(!weak_pair_fate((60, 28), true)?.0);
        assert!(weak_pair_fate((60, 12), true)?.0);
        Ok(())
    }

    #[test]
    fn without_an_anchored_irr_a_weakly_anchored_pair_stays_a_partial() -> Result<(), String> {
        // No pool share would come back (0 anchored IRRs): keep the long allele's deepest bound.
        assert_eq!(weak_pair_fate((2, 12), false)?, (false, true));
        Ok(())
    }

    /// The classes of a pair whose in-repeat mate reads `k` flank bases and whose other mate
    /// is placed elsewhere (`inner`: the in-repeat mate's far end, its mate anchored 30 bp in the
    /// near flank, past its 27 bp pooled band; else the pair's only flank bases, at one mate's
    /// outer end). Returns (pooled, anchored IRRs).
    fn flank_piece_fate(k: usize, inner: bool) -> Result<(bool, usize), String> {
        let lf = b"ACGTTGCATGACCTAGGTCA".repeat(30);
        let rf = b"TTGACCGATCAGGTACCATG".repeat(30);
        let locus = parse_trgt_catalog("chr1\t600\t660\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
            .map_err(|e| e.to_string())?
            .remove(0);
        let hap = [lf.as_slice(), &b"CAG".repeat(20), &rf].concat();
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &hap).map_err(|e| e.to_string())?;
        let cag = b"CAG".repeat(60);
        let (a, b) = if inner {
            let a = [&lf[570..], &cag[..120]].concat();
            (
                rec("q", &a, (570, 0x41, 60)),
                [&cag[..150 - k], &rf[..k]].concat(),
            )
        } else {
            let a = [&lf[600 - k..], &cag[..150 - k]].concat();
            let pos = i64::try_from(600 - k).unwrap_or(0);
            (rec("q", &a, (pos, 0x41, 60)), cag[..150].to_vec())
        };
        let b = RawReadRecord {
            ref_id: 1,
            ..rec("q", &b, (9_000, 0x81, 7))
        };
        let reads = [
            RawReadRecord {
                next_ref_id: 1,
                ..a
            },
            b,
        ];
        let inp = LocusHarvestInput {
            locus: &locus,
            ref_ctx: &ref_ctx,
            reads: &reads,
        };
        let mut cfg = GenotypeConfig::default();
        // A WGS sample with its own GC curve: the pooled band applies (ws-36c r6).
        cfg.short_model.gc_dropout.sample_survival = Some(0.70);
        let (_, locals, _, prep) =
            initial_locus_motif_weights(&inp, &cfg, &mut DecompScratch::new(), &Families::new());
        let pooled = locals.values().any(|s| s.contains(b"q".as_slice()));
        Ok((pooled, prep.map_or(0, |p| p.frags.anchored_irrs.len())))
    }

    /// A mate reading fewer than `min_anchor_bp` flank bases at a read end is unanchored, so the
    /// rates must class it as in-repeat (ws-29): a pure pair at its outer end, an anchored IRR's
    /// in-repeat mate at its far end. At the outer end the pooled band (27 bp of this left flank,
    /// ws-42e) stays a pure pair too.
    #[test]
    fn mates_reading_under_min_anchor_flank_bases_stay_in_repeat() -> Result<(), String> {
        let a = GenotypeConfig::default().short_model.min_anchor_bp;
        for k in 5..a {
            assert_eq!(flank_piece_fate(k, false)?, (true, 0), "outer {k}");
            assert_eq!(flank_piece_fate(k, true)?, (false, 1), "inner {k}");
        }
        assert_eq!(flank_piece_fate(27, false)?, (true, 0), "outer 27");
        // It then anchors the pair as an anchored IRR, or as a spanning pair at the far end.
        assert_eq!(flank_piece_fate(28, false)?, (false, 1), "outer 28");
        assert_eq!(flank_piece_fate(a, true)?, (false, 0), "inner {a}");
        Ok(())
    }
}
