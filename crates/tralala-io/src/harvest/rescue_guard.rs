//! Mate-rescue density guard: rescue-only sweep windows whose index-estimated records per
//! wanted mate exceed a cap (collapsed pileups: `chrM`, decoys, `rDNA`) are not decoded and
//! their mates are not rescued. Decided from the plan and the index alone: deterministic.

use std::collections::BTreeMap;
use std::io::Write;

use tralala_core::genotype::sink_gate::{RescueGuardMode, RescueGuardParams};
use tralala_core::num::usize_to_f64;

use super::{COALESCE_GAP_BP, RescuePlan, coalesce_genomic_intervals};
use crate::bam::{BamHeader, BamRecord};
use crate::harvest::source::IndexedAlignments;
use crate::io_stats::{self, IoSource};

/// Dropped windows listed in the `TRL_DBG` line.
const TOP_DROPPED: usize = 5;

/// Why a raw sink-sweep window was planned.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum WindowOrigin {
    /// A wanted mate of this locus (index into the loci) sits here.
    Mate(usize),
    /// A reference sink tract (index into the sinks).
    Sink(usize),
}

/// One merged sweep window and the origins of the raw windows merged into it.
pub(crate) struct PlanWindow {
    pub(crate) ref_id: usize,
    pub(crate) start: u64,
    pub(crate) end: u64,
    pub(crate) origins: Vec<WindowOrigin>,
}

impl PlanWindow {
    /// Wanted mates planned in it.
    pub(crate) fn mates(&self) -> usize {
        let is_mate = |o: &&WindowOrigin| matches!(o, WindowOrigin::Mate(_));
        self.origins.iter().filter(is_mate).count()
    }

    pub(crate) fn has_sink(&self) -> bool {
        self.origins.len() > self.mates()
    }
}

/// Merges each contig's raw windows as the sweep does (`gap_bp`) and credits each raw window's
/// origin to the merged window holding its start: the one view the guard and the profile share.
pub(crate) fn plan_windows(
    intervals: &BTreeMap<usize, Vec<(u64, u64)>>,
    origins: &BTreeMap<usize, Vec<WindowOrigin>>,
    gap_bp: u64,
) -> Vec<PlanWindow> {
    let mut out = Vec::new();
    for (&ref_id, ivs) in intervals {
        let first = out.len();
        let merged = coalesce_genomic_intervals(ivs, gap_bp).into_iter();
        out.extend(merged.map(|(start, end)| PlanWindow {
            ref_id,
            start,
            end,
            origins: Vec::new(),
        }));
        let mine = &mut out[first..];
        let why = origins.get(&ref_id).map_or(&[][..], Vec::as_slice);
        for (&(s, _), &o) in ivs.iter().zip(why) {
            let at = mine.partition_point(|w| w.start <= s);
            if let Some(w) = at.checked_sub(1).and_then(|i| mine.get_mut(i)) {
                w.origins.push(o);
            }
        }
    }
    out
}

/// Each contig's sink-tract windows (`WindowOrigin::Sink`), merged: with `irr_from_rescue`
/// off, only records starting in them (or unplaced) feed the pure-pair pool.
pub(super) fn sink_spans(plan: &RescuePlan) -> BTreeMap<usize, Vec<(u64, u64)>> {
    let mut out = BTreeMap::new();
    for (&id, ivs) in &plan.sink_intervals {
        let why = plan.sink_origins.get(&id).map_or(&[][..], Vec::as_slice);
        let is_sink = |(_, o): &(&(u64, u64), &WindowOrigin)| matches!(o, WindowOrigin::Sink(_));
        let tracts: Vec<(u64, u64)> = ivs.iter().zip(why).filter(is_sink).map(|p| *p.0).collect();
        if !tracts.is_empty() {
            out.insert(id, coalesce_genomic_intervals(&tracts, 0));
        }
    }
    out
}

/// Whether `rec` starts inside one of `spans` (merged, sorted); an unplaced record always does.
pub(super) fn in_spans(spans: &BTreeMap<usize, Vec<(u64, u64)>>, rec: &BamRecord) -> bool {
    let (Ok(id), Ok(pos)) = (usize::try_from(rec.ref_id), u64::try_from(rec.pos0)) else {
        return true;
    };
    let v = spans.get(&id).map_or(&[][..], Vec::as_slice);
    let at = v.partition_point(|iv| iv.0 <= pos);
    at.checked_sub(1)
        .and_then(|i| v.get(i))
        .is_some_and(|iv| pos < iv.1)
}

/// One merged sweep window the guard dropped.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct DroppedWindow {
    pub(super) ref_id: usize,
    pub(super) start: u64,
    pub(super) end: u64,
    /// Wanted mates planned in it.
    pub(super) mates: usize,
    pub(super) est_records: f64,
}

/// Applies the guard with `reader`'s index estimates, logs it, and charges the remaining
/// planned intervals (`rescue_windows` of them mate windows before the guard) to `io_stats`.
pub(super) fn guard_plan<R: IndexedAlignments>(
    plan: &mut RescuePlan,
    guard: &RescueGuardParams,
    reader: &R,
    rescue_windows: usize,
) {
    let guard = &reader.calibrated_guard(guard);
    let est = |id, iv| reader.estimate_records(id, iv, guard);
    let dropped = apply_rescue_guard(plan, guard, est);
    let rescue_windows = rescue_windows.saturating_sub(log(&dropped, reader.header()));
    let planned: usize = plan.sink_intervals.values().map(Vec::len).sum();
    io_stats::add_intervals(IoSource::MateRescue, rescue_windows);
    io_stats::add_intervals(IoSource::Sink, planned.saturating_sub(rescue_windows));
    io_stats::set_source(IoSource::Sink);
}

/// Drops from `plan` every merged window with wanted mates (fewer than `keep_min_mates`), no
/// sink tract, and more than `max_records_per_mate` records per mate by `estimate` (`None`:
/// kept), with its mates.
pub(super) fn apply_rescue_guard(
    plan: &mut RescuePlan,
    p: &RescueGuardParams,
    estimate: impl Fn(usize, (u64, u64)) -> Option<f64>,
) -> Vec<DroppedWindow> {
    if p.mode == RescueGuardMode::Off {
        return Vec::new();
    }
    let mut dropped = Vec::new();
    for w in plan_windows(&plan.sink_intervals, &plan.sink_origins, COALESCE_GAP_BP) {
        let mates = w.mates();
        if w.has_sink() || mates == 0 || mates >= p.keep_min_mates {
            continue;
        }
        let Some(est_records) = estimate(w.ref_id, (w.start, w.end)) else {
            continue;
        };
        if est_records > p.max_records_per_mate * usize_to_f64(mates) {
            let (ref_id, start, end) = (w.ref_id, w.start, w.end);
            dropped.push(DroppedWindow {
                ref_id,
                start,
                end,
                mates,
                est_records,
            });
        }
    }
    remove_dropped(plan, &dropped);
    dropped
}

fn in_dropped(dropped: &[DroppedWindow], ref_id: usize, start: u64) -> bool {
    dropped
        .iter()
        .any(|w| w.ref_id == ref_id && (w.start..w.end).contains(&start))
}

/// Removes the dropped windows' intervals and their wanted targets, and counts their
/// near-boundary targets as recovered for capture efficiency (see `RescuePlan`): keeping them
/// out of both terms instead biases it low, as dropped pileups are mostly `IRR` mates.
fn remove_dropped(plan: &mut RescuePlan, dropped: &[DroppedWindow]) {
    if dropped.is_empty() {
        return;
    }
    for (&ref_id, ivs) in &mut plan.sink_intervals {
        let Some(why) = plan.sink_origins.get_mut(&ref_id) else {
            continue;
        };
        let keep: Vec<bool> = ivs
            .iter()
            .map(|iv| !in_dropped(dropped, ref_id, iv.0))
            .collect();
        let mut k = keep.iter();
        ivs.retain(|_| k.next().copied().unwrap_or(true));
        let mut k = keep.iter();
        why.retain(|_| k.next().copied().unwrap_or(true));
    }
    plan.sink_intervals.retain(|_, ivs| !ivs.is_empty());
    plan.sink_origins.retain(|_, why| !why.is_empty());
    let mut lost_near = 0_usize;
    plan.wanted_by_qname.retain(|_, targets| {
        targets.retain(|t| {
            let drop = t.window.is_some_and(|(id, s)| in_dropped(dropped, id, s));
            lost_near += usize::from(drop && t.near_boundary);
            !drop
        });
        !targets.is_empty()
    });
    plan.dropped_near_mates += lost_near;
}

/// With `TRL_DBG` set, one `stderr` line: totals and the top dropped windows by estimated
/// records (`contig:start-end:mates:est_records`). Returns the dropped mate count.
fn log(dropped: &[DroppedWindow], header: &BamHeader) -> usize {
    let mates = dropped.iter().map(|w| w.mates).sum();
    if std::env::var_os("TRL_DBG").is_none() || dropped.is_empty() {
        return mates;
    }
    let saved: f64 = dropped.iter().map(|w| w.est_records).sum();
    let mut top: Vec<&DroppedWindow> = dropped.iter().collect();
    top.sort_by(|a, b| b.est_records.total_cmp(&a.est_records));
    let names = header.contigs();
    let top: Vec<String> = top
        .iter()
        .take(TOP_DROPPED)
        .map(|w| {
            let name = names.get(w.ref_id).map_or("?", |c| c.name.as_str());
            format!(
                "{name}:{}-{}:{}:{:.0}",
                w.start, w.end, w.mates, w.est_records
            )
        })
        .collect();
    let _ = writeln!(
        std::io::stderr().lock(),
        "tralala: dbg: rescue_guard dropped_windows={} dropped_mates={mates} \
         est_records_saved={saved:.0} top={}",
        dropped.len(),
        top.join(",")
    );
    mates
}
