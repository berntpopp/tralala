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

/// Whether `locus` with `n_jobs` templates should parallelize classification across `rayon`.
/// Kept to genuinely large long-unit VNTRs so outer locus parallelism does not thrash.
pub(super) fn should_parallelize(locus: &crate::catalog::LocusSpec, n_jobs: usize) -> bool {
    locus.primary_motif_len >= 20 && n_jobs >= 512 && rayon::current_num_threads() > 1
}

/// Classifies prepared `(group, dup)` templates into `sink`, parallelizing large VNTR loci
/// ([`should_parallelize`]) in coarse `rayon` chunks while merging in order.
pub(super) fn run_template_classifications(
    jobs: &[(Vec<&RawReadRecord>, bool)],
    env: &ClassifyEnv<'_>,
    scratch: &mut crate::automaton::DecompScratch,
    sink: &mut super::ClassifySink,
) {
    use rayon::prelude::*;
    let threads = rayon::current_num_threads();
    if should_parallelize(env.locus, jobs.len()) {
        let chunk_len = jobs.len().div_ceil(threads).max(128);
        let parts: Vec<super::ClassifySink> = jobs
            .par_chunks(chunk_len)
            .map_init(
                || scratch.spawn_config(),
                |sc, chunk| {
                    let mut local = super::ClassifySink::default();
                    for (grp, dup) in chunk {
                        super::classify_template(grp, *dup, (env, sc), &mut local);
                    }
                    local
                },
            )
            .collect();
        for p in parts {
            sink.frags.enclosing.extend(p.frags.enclosing);
            sink.frags.spanning_pairs.extend(p.frags.spanning_pairs);
            sink.frags
                .flanking_partials
                .extend(p.frags.flanking_partials);
            sink.frags.anchored_irrs.extend(p.frags.anchored_irrs);
            for (m, qs) in p.frags.local_paired_irrs {
                sink.frags
                    .local_paired_irrs
                    .entry(m)
                    .or_default()
                    .extend(qs);
            }
            sink.pending_irrs.extend(p.pending_irrs);
            sink.edge_cuts.extend(p.edge_cuts);
        }
    } else {
        for (grp, dup) in jobs {
            super::classify_template(grp, *dup, (env, scratch), sink);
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

    fn push_pair(reads: &mut Vec<RawReadRecord>, q: &str, a: RawReadRecord, b: RawReadRecord) {
        let qn = q.as_bytes();
        reads.push(RawReadRecord {
            qname: qn.to_vec(),
            ..a
        });
        reads.push(RawReadRecord {
            qname: qn.to_vec(),
            ..b
        });
    }

    fn vntr_fixture_reads(unit: &[u8], lf: &[u8], rf: &[u8]) -> Vec<RawReadRecord> {
        let mut reads = Vec::new();
        for i in 0..420_usize {
            let off = i % 30;
            let p0 = i64::try_from(540 + off).unwrap_or(540);
            let seq = [&lf[540 + off..], &unit.repeat(2 + (i % 2)), &rf[..40 + off]].concat();
            reads.push(rec(&format!("enc{i:04}"), &seq, (p0, 0x41, 60)));
        }
        let pure = unit.repeat(8)[..150].to_vec();
        for i in 0..30_usize {
            let off = i % 20;
            let p = |x| i64::try_from(x).unwrap_or(0);
            push_pair(
                &mut reads,
                &format!("spn{i:03}"),
                rec("", &lf[420 + off..540 + off], (p(420 + off), 0x63, 60)),
                rec("", &rf[20 + off..140 + off], (p(683 + off), 0x93, 60)),
            );
            let prt = [&lf[530 + off..], &unit.repeat(4)[..70]].concat();
            reads.push(rec(&format!("prt{i:03}"), &prt, (p(530 + off), 0x41, 60)));
            let anc = [&lf[540 + off..], &pure[..90]].concat();
            let a = RawReadRecord {
                next_ref_id: 1,
                ..rec("", &anc, (p(540 + off), 0x41, 60))
            };
            let b = RawReadRecord {
                ref_id: 1,
                ..rec("", &pure, (9_000, 0x81, 7))
            };
            push_pair(&mut reads, &format!("air{i:03}"), a, b.clone());
            push_pair(
                &mut reads,
                &format!("pir{i:03}"),
                rec("", &pure, (605, 0x41, 7)),
                b,
            );
        }
        for i in 0..12_usize {
            let off = i % 10;
            let p0 = i64::try_from(550 + off).unwrap_or(550);
            let seq = [
                &lf[550 + off..],
                &unit.repeat(2),
                b"GGGGGGGGGGGGGGGGGGGGG",
                &rf[..45 + off],
            ]
            .concat();
            reads.push(rec(&format!("cut{i:03}"), &seq, (p0, 0x41, 60)));
        }
        reads
    }

    fn assert_sink_eq(s1: &super::super::ClassifySink, s4: &super::super::ClassifySink) {
        let cuts1: Vec<_> = s1
            .edge_cuts
            .iter()
            .map(|c| (&c.key, &c.molecule, c.trimmed.repeat_seq.len()))
            .collect();
        let cuts4: Vec<_> = s4
            .edge_cuts
            .iter()
            .map(|c| (&c.key, &c.molecule, c.trimmed.repeat_seq.len()))
            .collect();
        let pend1: Vec<_> = s1
            .pending_irrs
            .iter()
            .map(|p| (&p.motif, &p.qname))
            .collect();
        let pend4: Vec<_> = s4
            .pending_irrs
            .iter()
            .map(|p| (&p.motif, &p.qname))
            .collect();
        assert_eq!(cuts1, cuts4);
        assert_eq!(pend1, pend4);
    }

    fn assert_classified_eq(f1: &super::ClassifiedFragments, f4: &super::ClassifiedFragments) {
        let e1: Vec<_> = f1
            .enclosing
            .iter()
            .map(|e| (&e.repeat_seq, e.eff_read_len, e.best_decomp.repcn))
            .collect();
        let e4: Vec<_> = f4
            .enclosing
            .iter()
            .map(|e| (&e.repeat_seq, e.eff_read_len, e.best_decomp.repcn))
            .collect();
        let s1: Vec<_> = f1
            .spanning_pairs
            .iter()
            .map(|s| (s.obs_ref_span, s.min_repeat_bp, s.mapq))
            .collect();
        let s4: Vec<_> = f4
            .spanning_pairs
            .iter()
            .map(|s| (s.obs_ref_span, s.min_repeat_bp, s.mapq))
            .collect();
        let p1: Vec<_> = f1
            .flanking_partials
            .iter()
            .map(|p| (p.min_units, p.overhang_bp, p.mapq, p.from_seg0))
            .collect();
        let p4: Vec<_> = f4
            .flanking_partials
            .iter()
            .map(|p| (p.min_units, p.overhang_bp, p.mapq, p.from_seg0))
            .collect();
        let a1: Vec<_> = f1
            .anchored_irrs
            .iter()
            .map(|a| {
                (
                    a.anchor_dist_bp,
                    a.irr_repeat_bp,
                    a.anchored_left,
                    &a.canonical_motif,
                )
            })
            .collect();
        let a4: Vec<_> = f4
            .anchored_irrs
            .iter()
            .map(|a| {
                (
                    a.anchor_dist_bp,
                    a.irr_repeat_bp,
                    a.anchored_left,
                    &a.canonical_motif,
                )
            })
            .collect();
        assert_eq!(e1, e4);
        assert_eq!(s1, s4);
        assert_eq!(p1, p4);
        assert_eq!(a1, a4);
        assert_eq!(f1.local_paired_irrs, f4.local_paired_irrs);
    }

    fn vntr_fixture() -> Result<
        (
            crate::catalog::LocusSpec,
            LocusRefContext,
            Vec<RawReadRecord>,
        ),
        String,
    > {
        let unit = b"ACGTTGCATGACCTAGGTCAG";
        let mut rng = crate::rng::RngStream::new(42, "PAR_VNTR_FLANKS");
        let mut rnd = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
                .collect()
        };
        let (lf, rf) = (rnd(600), rnd(600));
        let line = format!(
            "chr1\t600\t663\tID=V;MOTIFS={u};STRUC=({u})n\n",
            u = std::str::from_utf8(unit).map_err(|e| e.to_string())?
        );
        let locus = parse_trgt_catalog(&line)
            .map_err(|e| e.to_string())?
            .remove(0);
        let hap = [lf.as_slice(), &unit.repeat(3), &rf].concat();
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &hap).map_err(|e| e.to_string())?;
        let reads = vntr_fixture_reads(unit, &lf, &rf);
        Ok((locus, ref_ctx, reads))
    }

    #[test]
    fn parallel_vntr_classification_matches_sequential() -> Result<(), String> {
        let (locus, ref_ctx, reads) = vntr_fixture()?;
        let inp = LocusHarvestInput {
            locus: &locus,
            ref_ctx: &ref_ctx,
            reads: &reads,
        };
        let cfg = GenotypeConfig {
            assay: crate::genotype::AssayMode::Wgs,
            ..GenotypeConfig::default()
        };
        let prof =
            crate::genotype::calibrate::SampleProfile::calibrate(&reads, &locus, &ref_ctx, 2, &cfg);
        let env = super::ClassifyEnv::new((&locus, &ref_ctx), &prof, Some(0));
        let mut by_q: std::collections::BTreeMap<&[u8], Vec<&RawReadRecord>> =
            std::collections::BTreeMap::new();
        for r in &reads {
            by_q.entry(r.qname.as_slice()).or_default().push(r);
        }
        let jobs: Vec<_> = by_q.into_values().map(|g| (g, false)).collect();
        assert!(jobs.len() >= 512, "jobs={}", jobs.len());
        let run_raw = |threads: usize| -> Result<_, String> {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .map_err(|e| e.to_string())?;
            Ok(pool.install(|| {
                let mut sink = super::super::ClassifySink::default();
                super::run_template_classifications(
                    &jobs,
                    &env,
                    &mut DecompScratch::new(),
                    &mut sink,
                );
                let (_, locals, _, prep) = initial_locus_motif_weights(
                    &inp,
                    &cfg,
                    &mut DecompScratch::new(),
                    &Families::new(),
                );
                (sink, locals, prep.map(|p| p.frags))
            }))
        };
        let ((s1, l1, f1), (s4, l4, f4)) = (run_raw(1)?, run_raw(4)?);
        let (f1, f4) = (f1.ok_or("missing prep 1")?, f4.ok_or("missing prep 4")?);
        assert_eq!(l1, l4);
        assert!(f1.enclosing.len() >= 200 && !f1.spanning_pairs.is_empty());
        assert!(!f1.flanking_partials.is_empty() && !f1.anchored_irrs.is_empty());
        assert!(!l1.is_empty() && !s1.edge_cuts.is_empty());
        assert_classified_eq(&f1, &f4);
        assert_sink_eq(&s1, &s4);
        Ok(())
    }
}
