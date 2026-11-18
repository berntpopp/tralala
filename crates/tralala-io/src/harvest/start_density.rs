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

use super::SweepRec;
use super::rescue_guard::WindowOrigin;
use crate::harvest::SinkTract;

/// Environment variable naming the opt-in `TSV` report of the estimate.
const TSV_ENV: &str = "TRL_IN_REPEAT_TSV";

/// Unmapped, secondary, `QC`-fail, duplicate, supplementary.
const SKIP_FLAGS: u16 = 0x4 | 0x100 | 0x200 | 0x400 | 0x800;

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
            for t in os.iter().filter_map(|o| match o {
                WindowOrigin::Sink(i) => sinks.get(*i),
                WindowOrigin::Mate(_) => None,
            }) {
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

    /// Credits `rec`'s start to every tract whose tract or flank holds it.
    pub(super) fn add(&mut self, ref_id: usize, rec: &SweepRec<'_>) {
        if (rec.flag & SKIP_FLAGS) != 0 || rec.mapq < self.p.min_mapq {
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
            kind: super::super::SweepKind::Skip,
        }
    }

    #[test]
    fn counts_starts_in_tract_and_flanks_per_motif() {
        let sinks = vec![
            SinkTract {
                chrom: "1".into(),
                start0: 1_000,
                end: 1_100,
                motif: b"AAG".to_vec(),
                long_read: false,
            },
            SinkTract {
                chrom: "1".into(),
                start0: 20_000,
                end: 20_100,
                motif: b"AAG".to_vec(),
                long_read: false,
            },
            SinkTract {
                chrom: "1".into(),
                start0: 5_000,
                end: 5_200,
                motif: b"AAG".to_vec(),
                long_read: false,
            },
        ];
        let origins = BTreeMap::from([(0, (0..3).map(WindowOrigin::Sink).collect())]);
        let p = InRepeatDepthParams {
            mode: InRepeatDepthMode::PerSample,
            prior_starts: 0.0,
            max_eta: 10.0,
            ..InRepeatDepthParams::DEFAULT
        };
        assert!(StartDensity::new(&origins, &sinks, InRepeatDepthParams::DEFAULT).is_none());
        let mut d = StartDensity::new(&origins, &sinks, p).unwrap();
        for pos in [600, 999, 1_100, 1_599, 4_600, 5_300] {
            d.add(0, &rec(pos, 0x1, 60));
        }
        for pos in [1_000, 1_050, 5_000, 5_100, 5_150, 5_199] {
            d.add(0, &rec(pos, 0x1, 60));
        }
        // Not counted: past a flank, MAPQ 0, duplicate, other contig.
        d.add(0, &rec(1_600, 0, 60));
        d.add(0, &rec(1_010, 0, 0));
        d.add(0, &rec(1_010, 0x400, 60));
        d.add(1, &rec(1_010, 0, 60));
        let t0 = d.tallies[0];
        assert_eq!((t0.in_starts, t0.flank_starts, t0.flank_bp), (2, 4, 1_000));
        // 6 flank starts over 2000 bp, 6 in-tract over 300 bp: eta = 0.02 / 0.003. The tract
        // without a start (outside a sliced BAM) adds no bp.
        let etas = d.finish();
        assert!((etas[b"AAG".as_slice()] - 20.0 / 3.0).abs() < 1e-9);
        assert!(tsv(&[]).starts_with("class\teta_raw"));
    }
}
