//! Mate-rescue density guard: rescue-only sweep windows whose index-estimated records per
//! wanted mate exceed a cap (collapsed pileups: `chrM`, decoys, `rDNA`) are not decoded and
//! their mates are not rescued. Decided from the plan and the index alone: deterministic.

use std::io::Write;

use tralala_core::genotype::sink_gate::{RescueGuardMode, RescueGuardParams};
use tralala_core::num::usize_to_f64;

use super::{COALESCE_GAP_BP, RescuePlan, WindowOrigin, coalesce_genomic_intervals};
use crate::bam::BamHeader;
use crate::harvest::source::IndexedAlignments;
use crate::io_stats::{self, IoSource};

/// Dropped windows listed in the `TRL_DBG` line.
const TOP_DROPPED: usize = 5;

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
    let est = |id, iv| reader.estimate_records(id, iv, guard);
    let dropped = apply_rescue_guard(plan, guard, est);
    let rescue_windows = rescue_windows.saturating_sub(log(&dropped, reader.header()));
    let planned: usize = plan.sink_intervals.values().map(Vec::len).sum();
    io_stats::add_intervals(IoSource::MateRescue, rescue_windows);
    io_stats::add_intervals(IoSource::Sink, planned.saturating_sub(rescue_windows));
    io_stats::set_source(IoSource::Sink);
}

/// Drops from `plan` every merged window with wanted mates, no sink tract, and more than
/// `max_records_per_mate` records per mate by `estimate` (`None`: kept), with its mates.
pub(super) fn apply_rescue_guard(
    plan: &mut RescuePlan,
    p: &RescueGuardParams,
    estimate: impl Fn(usize, (u64, u64)) -> Option<f64>,
) -> Vec<DroppedWindow> {
    if p.mode == RescueGuardMode::Off {
        return Vec::new();
    }
    let mut dropped = Vec::new();
    for (&ref_id, ivs) in &plan.sink_intervals {
        let why = plan
            .sink_origins
            .get(&ref_id)
            .map_or(&[][..], Vec::as_slice);
        for (start, end) in coalesce_genomic_intervals(ivs, COALESCE_GAP_BP) {
            let members = ivs
                .iter()
                .zip(why)
                .filter(|((s, _), _)| (start..end).contains(s));
            let (mut mates, mut sink) = (0_usize, false);
            for (_, o) in members {
                match o {
                    WindowOrigin::Mate(_) => mates += 1,
                    WindowOrigin::Sink(_) => sink = true,
                }
            }
            let Some(est_records) = estimate(ref_id, (start, end)) else {
                continue;
            };
            if !sink && mates > 0 && est_records > p.max_records_per_mate * usize_to_f64(mates) {
                dropped.push(DroppedWindow {
                    ref_id,
                    start,
                    end,
                    mates,
                    est_records,
                });
            }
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

/// Removes the dropped windows' intervals and their wanted targets (and the targets' share of
/// the capture-efficiency denominator, so an unrescued mate does not count as a missed one).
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
    plan.expected_irr_mates = plan.expected_irr_mates.saturating_sub(lost_near);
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
