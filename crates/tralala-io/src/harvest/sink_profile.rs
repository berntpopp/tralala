//! `TRL_DBG` sink-sweep profile: records decoded per reference sink tract and per merged sweep
//! window (with why it was planned), to find what dominates the sweep. Off unless `TRL_DBG` is set; never changes output.

use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;

use tralala_core::catalog::LocusSpec;

use crate::bam::{BamHeader, BamRecord};
use crate::harvest::SinkTract;
use crate::harvest::bam_convert::resolve_bam_contig_id;
use crate::harvest::sink::coalesce_genomic_intervals;

/// Tracts (and windows) listed in the profile.
const TOP_TRACTS: usize = 20;
/// Loci named per window line.
const TOP_LOCI: usize = 5;

/// Records per sink tract (padded by `pad` bp, as fetched); the rest are rescue-window records.
pub(crate) struct TractTally<'a> {
    sinks: &'a [SinkTract],
    /// Per `BAM` contig: `(padded start, padded end, tract index)` sorted by start.
    by_ref: BTreeMap<usize, Vec<(u64, u64, usize)>>,
    counts: Vec<u64>,
    other: u64,
}

impl<'a> TractTally<'a> {
    /// `None` unless `TRL_DBG` is set.
    pub(crate) fn new(sinks: &'a [SinkTract], header: &BamHeader, pad: u64) -> Option<Self> {
        std::env::var_os("TRL_DBG")?;
        let mut by_ref: BTreeMap<usize, Vec<(u64, u64, usize)>> = BTreeMap::new();
        for (i, t) in sinks.iter().enumerate().filter(|(_, t)| !t.long_read) {
            if let Some(id) = resolve_bam_contig_id(header, &t.chrom) {
                let iv = (t.start0.saturating_sub(pad), t.end.saturating_add(pad), i);
                by_ref.entry(id).or_default().push(iv);
            }
        }
        for v in by_ref.values_mut() {
            v.sort_unstable();
        }
        Some(Self {
            sinks,
            by_ref,
            counts: vec![0; sinks.len()],
            other: 0,
        })
    }

    /// Counts each record in the first padded tract holding its start.
    pub(crate) fn add(&mut self, ref_id: usize, records: &[BamRecord]) {
        let ivs = self.by_ref.get(&ref_id).map_or(&[][..], Vec::as_slice);
        for rec in records {
            let pos = u64::try_from(rec.pos0).unwrap_or(0);
            let hi = ivs.partition_point(|iv| iv.0 <= pos);
            match ivs[..hi].iter().find(|iv| pos < iv.1) {
                Some(iv) => self.counts[iv.2] += 1,
                None => self.other += 1,
            }
        }
    }

    /// One `stderr` line per top tract, per motif, and the totals.
    pub(crate) fn log(&self) {
        let mut err = std::io::stderr().lock();
        let total: u64 = self.counts.iter().sum();
        let _ = writeln!(
            err,
            "tralala: dbg: sink_profile tract_records={total} other_records={}",
            self.other
        );
        let mut order: Vec<usize> = (0..self.counts.len()).collect();
        order.sort_by(|&a, &b| self.counts[b].cmp(&self.counts[a]).then(a.cmp(&b)));
        for &i in order
            .iter()
            .take(TOP_TRACTS)
            .filter(|&&i| self.counts[i] > 0)
        {
            let t = &self.sinks[i];
            let _ = writeln!(
                err,
                "tralala: dbg: sink_profile tract {}:{}-{} motif={} records={}",
                t.chrom,
                t.start0,
                t.end,
                String::from_utf8_lossy(&t.motif),
                self.counts[i]
            );
        }
        let mut by_motif: BTreeMap<&[u8], u64> = BTreeMap::new();
        for (t, &c) in self.sinks.iter().zip(&self.counts) {
            *by_motif.entry(t.motif.as_slice()).or_insert(0) += c;
        }
        for (m, c) in by_motif.into_iter().filter(|&(_, c)| c > 0) {
            let m = String::from_utf8_lossy(m);
            let _ = writeln!(err, "tralala: dbg: sink_profile motif={m} records={c}");
        }
    }
}

/// Why a raw sink-sweep window was planned.
#[derive(Clone, Copy)]
pub(crate) enum WindowOrigin {
    /// A wanted mate of this locus (index into the loci) sits here.
    Mate(usize),
    /// A reference sink tract (index into the sinks).
    Sink(usize),
}

/// One merged (coalesced) sweep window and what planned and filled it.
struct SweepWindow {
    ref_id: usize,
    start: u64,
    end: u64,
    /// Wanted mates planned here, per locus index.
    mates: BTreeMap<usize, u32>,
    sinks: Vec<usize>,
    records: u64,
    used: u64,
}

/// Records decoded per merged sweep window, and how many the sweep used (a rescued wanted
/// mate, or a pure `IRR` read handed to the pair tracker).
pub(crate) struct WindowTally {
    windows: Vec<SweepWindow>,
    /// Per `BAM` contig: the index range of its windows in `windows`.
    by_ref: BTreeMap<usize, (usize, usize)>,
    names: Vec<String>,
    other: u64,
}

impl WindowTally {
    /// `None` unless `TRL_DBG` is set.
    pub(crate) fn new(
        intervals: &BTreeMap<usize, Vec<(u64, u64)>>,
        origins: &BTreeMap<usize, Vec<WindowOrigin>>,
        gap_bp: u64,
        header: &BamHeader,
    ) -> Option<Self> {
        std::env::var_os("TRL_DBG")?;
        let names = header.contigs().iter().map(|c| c.name.clone()).collect();
        Some(Self::from_plan(intervals, origins, gap_bp, names))
    }

    /// Merges each contig's raw windows as the sweep does and credits each raw window's origin.
    fn from_plan(
        intervals: &BTreeMap<usize, Vec<(u64, u64)>>,
        origins: &BTreeMap<usize, Vec<WindowOrigin>>,
        gap_bp: u64,
        names: Vec<String>,
    ) -> Self {
        let (mut windows, mut by_ref) = (Vec::new(), BTreeMap::new());
        for (&ref_id, ivs) in intervals {
            let first = windows.len();
            windows.extend(coalesce_genomic_intervals(ivs, gap_bp).into_iter().map(
                |(start, end)| SweepWindow {
                    ref_id,
                    start,
                    end,
                    mates: BTreeMap::new(),
                    sinks: Vec::new(),
                    records: 0,
                    used: 0,
                },
            ));
            let mine = &mut windows[first..];
            let why = origins.get(&ref_id).map_or(&[][..], Vec::as_slice);
            for (&(s, _), &o) in ivs.iter().zip(why) {
                let at = mine.partition_point(|w| w.start <= s);
                if let Some(w) = at.checked_sub(1).and_then(|i| mine.get_mut(i)) {
                    match o {
                        WindowOrigin::Mate(l) => *w.mates.entry(l).or_insert(0) += 1,
                        WindowOrigin::Sink(t) => w.sinks.push(t),
                    }
                }
            }
            by_ref.insert(ref_id, (first, windows.len()));
        }
        Self {
            windows,
            by_ref,
            names,
            other: 0,
        }
    }

    /// Credits `rec` to the window holding its start, else to the next one (it starts in the
    /// gap before it and overlaps it).
    pub(crate) fn add(&mut self, ref_id: usize, rec: &BamRecord, used: bool) {
        let (lo, hi) = self.by_ref.get(&ref_id).copied().unwrap_or((0, 0));
        let mine = &mut self.windows[lo..hi];
        let pos = u64::try_from(rec.pos0).unwrap_or(0);
        let at = mine.partition_point(|w| w.start <= pos);
        let idx = match at.checked_sub(1) {
            Some(i) if pos < mine[i].end => i,
            _ => at,
        };
        match mine.get_mut(idx) {
            Some(w) => {
                w.records += 1;
                w.used += u64::from(used);
            }
            None => self.other += 1,
        }
    }

    /// The summary line, then one `stderr` line per top window by records.
    pub(crate) fn log(&self, loci: &[LocusSpec], sinks: &[SinkTract]) {
        let mut err = std::io::stderr().lock();
        let records: u64 = self.windows.iter().map(|w| w.records).sum();
        let used: u64 = self.windows.iter().map(|w| w.used).sum();
        let h = width_histogram(&self.windows);
        let _ = writeln!(
            err,
            "tralala: dbg: sink_window_summary windows={} records={records} used={used} \
             outside={} width_le2k={} width_le5k={} width_le10k={} width_le50k={} \
             width_gt50k={}",
            self.windows.len(),
            self.other,
            h[0],
            h[1],
            h[2],
            h[3],
            h[4]
        );
        let mut order: Vec<&SweepWindow> = self.windows.iter().collect();
        order.sort_by_key(|w| std::cmp::Reverse(w.records));
        for w in order.into_iter().take(TOP_TRACTS) {
            let _ = writeln!(err, "{}", self.window_line(w, loci, sinks));
        }
    }

    fn window_line(&self, w: &SweepWindow, loci: &[LocusSpec], sinks: &[SinkTract]) -> String {
        let purpose = match (w.mates.is_empty(), w.sinks.is_empty()) {
            (false, false) => "rescue+sink",
            (false, true) => "rescue",
            _ => "sink",
        };
        let mut by_locus: Vec<(&usize, &u32)> = w.mates.iter().collect();
        by_locus.sort_by(|x, y| y.1.cmp(x.1).then(x.0.cmp(y.0)));
        let mut top: Vec<String> = by_locus
            .iter()
            .take(TOP_LOCI)
            .map(|&(&l, n)| format!("{}:{n}", loci.get(l).map_or("?", |x| x.id.as_str())))
            .collect();
        if by_locus.len() > TOP_LOCI {
            top.push(format!("+{}", by_locus.len() - TOP_LOCI));
        }
        let motifs: BTreeSet<String> = w
            .sinks
            .iter()
            .filter_map(|&t| sinks.get(t))
            .map(|t| String::from_utf8_lossy(&t.motif).into_owned())
            .collect();
        format!(
            "tralala: dbg: sink_window {}:{}-{} width={} purpose={purpose} records={} used={} \
             mates={} loci={} sinks={} motifs={}",
            self.names.get(w.ref_id).map_or("?", String::as_str),
            w.start,
            w.end,
            w.end - w.start,
            w.records,
            w.used,
            w.mates.values().sum::<u32>(),
            if top.is_empty() {
                "-".to_owned()
            } else {
                top.join(",")
            },
            w.sinks.len(),
            if motifs.is_empty() {
                "-".to_owned()
            } else {
                motifs.into_iter().collect::<Vec<_>>().join(",")
            },
        )
    }
}

/// Window counts by width: `<= 2 kb` (one raw window), `<= 5 kb`, `<= 10 kb`, `<= 50 kb`, more.
fn width_histogram(windows: &[SweepWindow]) -> [u64; 5] {
    let mut h = [0_u64; 5];
    for w in windows {
        let width = w.end - w.start;
        let bin = [2_000, 5_000, 10_000, 50_000]
            .iter()
            .position(|&edge| width <= edge)
            .unwrap_or(4);
        h[bin] += 1;
    }
    h
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn window_tally_attributes_records_and_origins_to_merged_windows() {
        let ivs = BTreeMap::from([
            (0, vec![(0, 2_000), (1_500, 3_500), (100_000, 102_000)]),
            (1, vec![(5_000, 7_000)]),
        ]);
        let origins = BTreeMap::from([
            (
                0,
                vec![
                    WindowOrigin::Mate(0),
                    WindowOrigin::Mate(1),
                    WindowOrigin::Sink(0),
                ],
            ),
            (1, vec![WindowOrigin::Mate(0)]),
        ]);
        let mut t = WindowTally::from_plan(&ivs, &origins, 2_048, vec![]);
        let rec = |pos0| BamRecord {
            pos0,
            ..BamRecord::default()
        };
        t.add(0, &rec(10), true);
        t.add(0, &rec(3_000), false);
        // Starts in the gap before the sink window and overlaps it.
        t.add(0, &rec(99_990), true);
        t.add(1, &rec(6_000), true);
        t.add(2, &rec(0), false);
        let w = &t.windows;
        assert_eq!(w.len(), 3);
        assert_eq!(
            (w[0].start, w[0].end, w[0].records, w[0].used),
            (0, 3_500, 2, 1)
        );
        assert_eq!(w[0].mates, BTreeMap::from([(0, 1), (1, 1)]));
        assert_eq!(
            (w[1].records, w[1].used, w[1].sinks.clone()),
            (1, 1, vec![0])
        );
        assert_eq!((w[2].ref_id, w[2].records, w[2].used), (1, 1, 1));
        assert_eq!(t.other, 1);
        assert_eq!(width_histogram(w), [2, 1, 0, 0, 0]);
    }
}
