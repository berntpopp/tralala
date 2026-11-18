//! In-repeat read-start density over the swept reference sink tracts
//! ([`InRepeatDepthParams`]): starts inside each tract and in its flanks, pooled per motif into
//! the per-sample `eta` of the expected pure-pair term. Fed in sweep order: thread-count
//! invariant.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::io::Write as _;

use tralala_core::genotype::in_repeat_depth::{
    EtaRow, InRepeatDepthMode, InRepeatDepthParams, StartTally, estimate_eta,
};

use tralala_core::catalog::LocusSpec;
use tralala_core::genotype::ReadBag;

use super::SweepRec;
use super::rescue_guard::WindowOrigin;
use crate::bam::{BamHeader, BamRecord, CigarKind};
use crate::harvest::SinkTract;
use crate::harvest::bam_convert::resolve_bam_contig_id;

/// Environment variable naming the opt-in `TSV` report of the estimate.
const TSV_ENV: &str = "TRL_IN_REPEAT_TSV";

/// Unmapped, secondary, `QC`-fail, duplicate, supplementary.
const SKIP_FLAGS: u16 = 0x4 | 0x100 | 0x200 | 0x400 | 0x800;

/// Loci, their read bags, the sink tracts, and the start-density tally (`None`: off).
pub(super) type Swept<'b> = (
    &'b [LocusSpec],
    &'b mut [ReadBag],
    &'b [SinkTract],
    Option<&'b mut StartDensity>,
);

/// `(flank start, tract start, tract end, flank end, tract index)` of one swept tract.
type Span = (u64, u64, u64, u64, usize);

/// Per-tract start tallies of the swept sink tracts.
pub(super) struct StartDensity {
    /// Per `BAM` contig: its tracts' spans, sorted by flank start.
    by_ref: BTreeMap<usize, Vec<Span>>,
    /// Widest flanked span, bounding the backward scan.
    widest: u64,
    tallies: Vec<StartTally>,
    motifs: Vec<Vec<u8>>,
    p: InRepeatDepthParams,
}

impl StartDensity {
    /// `None` when `mode` is `off`. `origins`: the sweep plan's window origins per contig.
    pub(super) fn new(
        origins: &BTreeMap<usize, Vec<WindowOrigin>>,
        sinks: &[SinkTract],
        p: InRepeatDepthParams,
    ) -> Option<Self> {
        if p.mode == InRepeatDepthMode::Off {
            return None;
        }
        let mut s = Self {
            by_ref: BTreeMap::new(),
            widest: 0,
            tallies: Vec::new(),
            motifs: Vec::new(),
            p,
        };
        for (&ref_id, os) in origins {
            let (min_bp, max_bp) = (p.min_tract_bp, p.max_tract_bp);
            for t in os.iter().filter_map(|o| match o {
                WindowOrigin::Sink(i) => sinks.get(*i),
                WindowOrigin::Mate(_) => None,
            }) {
                // Shorter than a read: a read truly starting inside runs out into the flank.
                if !(min_bp..=max_bp).contains(&(t.end - t.start0)) {
                    continue;
                }
                let lo = t.start0.saturating_sub(p.flank_bp);
                let hi = t.end.saturating_add(p.flank_bp);
                let row = (lo, t.start0, t.end, hi, s.tallies.len());
                s.by_ref.entry(ref_id).or_default().push(row);
                s.widest = s.widest.max(hi - lo);
                s.tallies.push(StartTally {
                    tracts: 1,
                    tract_bp: t.end - t.start0,
                    flank_bp: (t.start0 - lo) + p.flank_bp,
                    ..StartTally::default()
                });
                s.motifs.push(t.motif.clone());
            }
        }
        s.by_ref.values_mut().for_each(|v| v.sort_unstable());
        Some(s)
    }

    /// Drops the tracts within `locus_exclusion_bp` of a catalogue locus: its own reads are
    /// no background.
    pub(super) fn without_loci(mut self, loci: &[LocusSpec], header: &BamHeader) -> Self {
        let ids = loci.iter().map(|l| resolve_bam_contig_id(header, &l.chrom));
        let wins: Vec<_> = (ids.zip(loci))
            .filter_map(|(id, l)| Some((id?, l.start0, l.end)))
            .collect();
        self.drop_near(&wins);
        self
    }

    /// [`Self::without_loci`] on resolved `(contig, start0, end)` locus intervals.
    fn drop_near(&mut self, loci: &[(usize, u64, u64)]) {
        let pad = self.p.locus_exclusion_bp;
        for &(id, start0, end) in loci {
            let (lo, hi) = (start0.saturating_sub(pad), end.saturating_add(pad));
            if let Some(v) = self.by_ref.get_mut(&id) {
                v.retain(|s| s.2 <= lo || s.1 >= hi);
            }
        }
    }

    /// Credits `rec`'s start to every tract whose tract or flank holds it.
    pub(super) fn add(&mut self, ref_id: usize, rec: &SweepRec<'_>) {
        // Pool-pure reads are excluded in tracts and flanks alike: an expansion's in-repeat
        // pairs land in its motif's sink tracts and would inflate that motif's `eta`.
        // Soft-clipped likewise: an expansion's error-laden or adapter reads parked there.
        let clipped = rec.clip_bp >= self.p.soft_clip_exclude_bp;
        if (rec.flag & SKIP_FLAGS) != 0 || rec.mapq < self.p.min_mapq || rec.pure || clipped {
            return;
        }
        let (Some(spans), Ok(pos)) = (self.by_ref.get(&ref_id), u64::try_from(rec.pos0)) else {
            return;
        };
        let upto = spans.partition_point(|s| s.0 <= pos);
        for &(lo, start0, end, hi, i) in spans[..upto].iter().rev() {
            if pos >= lo + self.widest {
                break;
            }
            if pos < hi {
                let t = &mut self.tallies[i];
                if (start0..end).contains(&pos) {
                    t.in_starts += 1;
                } else {
                    t.flank_starts += 1;
                }
            }
        }
    }

    /// Per-motif `eta`; writes the `TSV` report when `TRL_IN_REPEAT_TSV` names a path.
    pub(super) fn finish(self) -> BTreeMap<Vec<u8>, f64> {
        let mut by_motif: BTreeMap<Vec<u8>, StartTally> = BTreeMap::new();
        for (m, t) in self.motifs.into_iter().zip(&self.tallies) {
            // A tract without a start lies outside the reads (a sliced `BAM`): its bp would
            // skew the pooled tract/flank bp ratio. Its motif still takes its `GC` bin's `eta`.
            let e = by_motif.entry(m).or_default();
            if t.in_starts + t.flank_starts > 0 {
                e.add(t);
            }
        }
        let (etas, rows) = estimate_eta(&by_motif, &self.p);
        if let Some(path) = std::env::var_os(TSV_ENV)
            && let Err(e) = std::fs::write(&path, tsv(&rows))
        {
            let _ = writeln!(std::io::stderr(), "tralala: warning: {TSV_ENV}: {e}");
        }
        etas
    }
}

/// Soft-clipped bases of `rec`.
pub(super) fn soft_clip_bp(rec: &BamRecord) -> u32 {
    let clips = rec.cigar.iter().filter(|c| c.kind() == CigarKind::SoftClip);
    clips.map(|c| c.len()).sum()
}

/// The report: header, then one row per `GC` bin and motif.
fn tsv(rows: &[EtaRow]) -> String {
    let mut out = String::from(
        "class\teta_raw\teta_shrunk\ttracts\tin_starts\tflank_starts\ttract_bp\tflank_bp\n",
    );
    for r in rows {
        let t = &r.tally;
        let raw = r
            .eta_raw
            .map_or_else(|| "NA".to_owned(), |x| format!("{x:.4}"));
        let _ = writeln!(
            out,
            "{}\t{raw}\t{:.4}\t{}\t{}\t{}\t{}\t{}",
            r.class, r.eta_shrunk, t.tracts, t.in_starts, t.flank_starts, t.tract_bp, t.flank_bp
        );
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(pos0: i32, flag: u16, mapq: u8) -> SweepRec<'static> {
        SweepRec {
            virtual_offset: crate::bgzf::VirtualOffset::default(),
            pos0,
            end0: 0,
            flag,
            mapq,
            pure: false,
            clip_bp: 0,
            kind: super::super::SweepKind::Skip,
        }
    }

    /// `AAG` tracts; the last two are longer than `max_tract_bp` or near a catalogue locus.
    fn sinks() -> Vec<SinkTract> {
        let tract = |start0, end| SinkTract {
            chrom: "1".into(),
            start0,
            end,
            motif: b"AAG".to_vec(),
            long_read: false,
        };
        vec![
            tract(1_000, 1_100),
            tract(20_000, 20_100),
            tract(5_000, 5_050),
            tract(30_000, 30_300),
            tract(40_000, 40_100),
        ]
    }

    #[test]
    fn counts_starts_in_tract_and_flanks_per_motif() {
        let sinks = sinks();
        let origins = BTreeMap::from([(0, (0..5).map(WindowOrigin::Sink).collect())]);
        let p = InRepeatDepthParams {
            mode: InRepeatDepthMode::PerSample,
            prior_starts: 0.0,
            max_eta: 20.0,
            ..InRepeatDepthParams::DEFAULT
        };
        assert!(StartDensity::new(&origins, &sinks, InRepeatDepthParams::DEFAULT).is_none());
        let mut d = StartDensity::new(&origins, &sinks, p).unwrap();
        d.drop_near(&[(0, 40_800, 40_900), (1, 0, 50_000)]);
        for pos in [600, 999, 1_100, 1_599, 4_600, 5_300] {
            d.add(0, &rec(pos, 0x1, 60));
        }
        for pos in [1_000, 1_050, 5_000, 5_010, 5_020, 5_049, 30_010, 40_010] {
            d.add(0, &rec(pos, 0x1, 60));
        }
        // Not counted: past a flank, MAPQ 0, duplicate, pool-pure, other contig.
        d.add(0, &rec(1_600, 0, 60));
        d.add(
            0,
            &SweepRec {
                pure: true,
                ..rec(1_010, 0, 60)
            },
        );
        d.add(0, &rec(1_010, 0, 0));
        d.add(0, &rec(1_010, 0x400, 60));
        d.add(1, &rec(1_010, 0, 60));
        let t0 = d.tallies[0];
        assert_eq!((t0.in_starts, t0.flank_starts, t0.flank_bp), (2, 4, 1_000));
        // 6 flank starts over 2000 bp, 6 in-tract over 150 bp: eta = 0.04 / 0.003. The tract
        // without a start (outside a sliced BAM) adds no bp.
        let etas = d.finish();
        assert!((etas[b"AAG".as_slice()] - 40.0 / 3.0).abs() < 1e-9);
        assert!(tsv(&[]).starts_with("class\teta_raw"));
    }

    /// An expanded `CTG` locus's pure in-repeat reads mapped (`MAPQ` 60) into a same-motif sink
    /// tract must not count: `eta` stays at the background value (`1`).
    #[test]
    fn expansion_pure_reads_in_a_sink_tract_leave_eta_at_background() {
        use super::super::{build_rescue_plan, compile_catalog_motif_table, sift};
        use crate::bam::CigarOp;
        use tralala_core::rng::RngStream;
        let cat = "chr13\t1000\t1075\tID=SCA8;MOTIFS=CTG;STRUC=(CTG)n\n";
        let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap();
        let table = compile_catalog_motif_table(&loci);
        let plan = build_rescue_plan(&[], &[], (2, usize::MAX));
        let sinks = vec![SinkTract {
            chrom: "1".into(),
            start0: 10_000,
            end: 10_060,
            motif: b"AGC".to_vec(),
            long_read: false,
        }];
        let origins = BTreeMap::from([(0, vec![WindowOrigin::Sink(0)])]);
        let p = InRepeatDepthParams {
            mode: InRepeatDepthMode::PerSample,
            prior_starts: 0.0,
            max_eta: 10.0,
            ..InRepeatDepthParams::DEFAULT
        };
        let mut d = StartDensity::new(&origins, &sinks, p).unwrap();
        let mut rng = RngStream::new(7, "ETA_EXPANSION_SINK");
        let mut bam = |pos0: u64, seq: Vec<u8>, clip: u32| BamRecord {
            ref_id: 0,
            pos0: i32::try_from(pos0).unwrap(),
            qname: format!("q{pos0}.{}", rng.below(1 << 30)).into_bytes(),
            qual: vec![30; seq.len()],
            cigar: [
                (CigarKind::SoftClip, clip),
                (CigarKind::Match, 150 - 2 * clip),
            ]
            .into_iter()
            .chain([(CigarKind::SoftClip, clip)])
            .filter(|&(_, n)| n > 0)
            .map(|(k, n)| CigarOp::new(k, n).unwrap())
            .collect(),
            seq,
            flag: 0x41,
            mapq: 60,
            ..BamRecord::default()
        };
        let mut seq_rng = RngStream::new(8, "ETA_BACKGROUND_SEQ");
        let mut recs = Vec::new();
        // Background: one start per 4 bp over the tract and both 500 bp flanks.
        for pos in (9_500..10_560).step_by(4) {
            let seq = (0..150)
                .map(|_| b"ACGT"[usize::try_from(seq_rng.below(4)).unwrap()])
                .collect();
            recs.push(bam(pos, seq, 0));
        }
        // The expansion's pure pairs, placed in the tract; and its error-laden or
        // adapter-bearing reads, soft-clipped there (not pool-pure).
        for k in 0..100 {
            recs.push(bam(10_000 + k % 30, b"CTG".repeat(50), 0));
            let noisy = (0..150).map(|i| if i % 4 == 0 { b'A' } else { b"CTG"[i % 3] });
            recs.push(bam(10_000 + k % 30, noisy.collect(), 30));
        }
        for r in &recs {
            d.add(0, &sift(r, &plan, (&table, None)));
        }
        let eta = d.finish()[b"AGC".as_slice()];
        assert!((eta - 1.0).abs() < 1e-9, "eta {eta}");
    }
}
