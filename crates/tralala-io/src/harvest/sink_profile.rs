//! `TRL_DBG` sink-sweep profile: records decoded per merged sweep window (with why it was
//! planned), to find what dominates the sweep. Off unless `TRL_DBG` is set; never changes output.

use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;

use tralala_core::catalog::LocusSpec;

use crate::bam::{BamHeader, BamRecord};
use crate::harvest::SinkTract;
use crate::harvest::sink::rescue_guard::{PlanWindow, WindowOrigin, plan_windows};

/// Windows listed in the profile.
const TOP_WINDOWS: usize = 20;
/// Loci named per window line.
const TOP_LOCI: usize = 5;

/// One merged sweep window, what planned it, and what it held.
struct SweepWindow {
    plan: PlanWindow,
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

    /// Merges each contig's raw windows as the sweep (and the rescue guard) does.
    fn from_plan(
        intervals: &BTreeMap<usize, Vec<(u64, u64)>>,
        origins: &BTreeMap<usize, Vec<WindowOrigin>>,
        gap_bp: u64,
        names: Vec<String>,
    ) -> Self {
        let windows: Vec<SweepWindow> = plan_windows(intervals, origins, gap_bp)
            .into_iter()
            .map(|plan| SweepWindow {
                plan,
                records: 0,
                used: 0,
            })
            .collect();
        let mut by_ref = BTreeMap::new();
        for (i, w) in windows.iter().enumerate() {
            by_ref.entry(w.plan.ref_id).or_insert((i, i)).1 = i + 1;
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
        let at = mine.partition_point(|w| w.plan.start <= pos);
        let idx = match at.checked_sub(1) {
            Some(i) if pos < mine[i].plan.end => i,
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
        for w in order.into_iter().take(TOP_WINDOWS) {
            let _ = writeln!(err, "{}", self.window_line(w, loci, sinks));
        }
    }

    fn window_line(&self, w: &SweepWindow, loci: &[LocusSpec], sinks: &[SinkTract]) -> String {
        let p = &w.plan;
        let purpose = match (p.mates() > 0, p.has_sink()) {
            (true, true) => "rescue+sink",
            (true, false) => "rescue",
            _ => "sink",
        };
        let mut mates: BTreeMap<usize, u32> = BTreeMap::new();
        let mut motifs: BTreeSet<String> = BTreeSet::new();
        for &o in &p.origins {
            match o {
                WindowOrigin::Mate(l) => *mates.entry(l).or_insert(0) += 1,
                WindowOrigin::Sink(t) => {
                    motifs.extend(
                        sinks
                            .get(t)
                            .map(|t| String::from_utf8_lossy(&t.motif).into()),
                    );
                }
            }
        }
        let mut by_locus: Vec<(usize, u32)> = mates.into_iter().collect();
        by_locus.sort_by(|x, y| y.1.cmp(&x.1).then(x.0.cmp(&y.0)));
        let mut top: Vec<String> = by_locus
            .iter()
            .take(TOP_LOCI)
            .map(|&(l, n)| format!("{}:{n}", loci.get(l).map_or("?", |x| x.id.as_str())))
            .collect();
        if by_locus.len() > TOP_LOCI {
            top.push(format!("+{}", by_locus.len() - TOP_LOCI));
        }
        let or_dash = |v: Vec<String>| {
            if v.is_empty() {
                "-".to_owned()
            } else {
                v.join(",")
            }
        };
        format!(
            "tralala: dbg: sink_window {}:{}-{} width={} purpose={purpose} records={} used={} \
             mates={} loci={} sinks={} motifs={}",
            self.names.get(p.ref_id).map_or("?", String::as_str),
            p.start,
            p.end,
            p.end - p.start,
            w.records,
            w.used,
            p.mates(),
            or_dash(top),
            p.origins.len() - p.mates(),
            or_dash(motifs.into_iter().collect()),
        )
    }
}

/// Window counts by width: `<= 2 kb` (one raw window), `<= 5 kb`, `<= 10 kb`, `<= 50 kb`, more.
fn width_histogram(windows: &[SweepWindow]) -> [u64; 5] {
    let mut h = [0_u64; 5];
    for w in windows {
        let width = w.plan.end - w.plan.start;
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
        let p = |i: usize| &w[i].plan;
        assert_eq!(
            (p(0).start, p(0).end, w[0].records, w[0].used),
            (0, 3_500, 2, 1)
        );
        assert_eq!(p(0).origins, [WindowOrigin::Mate(0), WindowOrigin::Mate(1)]);
        assert_eq!((w[1].records, w[1].used, p(1).has_sink()), (1, 1, true));
        assert_eq!((p(2).ref_id, w[2].records, w[2].used), (1, 1, 1));
        assert_eq!(t.other, 1);
        assert_eq!(width_histogram(w), [2, 1, 0, 0, 0]);
    }
}
