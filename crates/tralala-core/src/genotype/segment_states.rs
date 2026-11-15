//! Per-segment candidate states for motif-switch catalogue loci (`DM2 (CAGG)n(CAGA)n(CCTG)n`).
//!
//! A total repeat count `c` is split into a segment vector; reads that complete a segment vote
//! for its count, so the grid only holds observed per-segment values `± radius`. Not yet wired
//! into `short.rs`: these are the tested building blocks (output-neutral).
#![cfg_attr(
    not(test),
    expect(
        dead_code,
        reason = "WS-1C-b building blocks, wired into short.rs next"
    )
)]

use std::collections::BTreeMap;

use crate::catalog::types::CompiledSegment;
use crate::genotype::fragment::FlankingPartialFrag;
use crate::genotype::params::ShortModelParams;

/// Observed per-segment counts kept as cluster centres, by read support.
const MAX_VALUES_PER_SEGMENT: usize = 4;

/// Grammar segment shape as seen by the eligibility rule.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum SegShape {
    /// Pure single-motif repeat `(M)n`.
    Repeat(Vec<u8>),
    /// Repeat with more than one unit (interrupted, e.g. `FMR1` `CGG/AGG`).
    Mixed,
    /// Fixed literal of this many bp (choices count as their longest option).
    Literal(usize),
}

pub(crate) fn shapes_from_segments(segs: &[CompiledSegment]) -> Vec<SegShape> {
    segs.iter()
        .map(|s| match s {
            CompiledSegment::Repeat { units, .. } if units.len() == 1 => {
                SegShape::Repeat(units.first().map(|u| u.seq.clone()).unwrap_or_default())
            }
            CompiledSegment::Fixed { seq, .. } => SegShape::Literal(seq.len()),
            CompiledSegment::Choice { options, .. } => {
                SegShape::Literal(options.iter().map(|o| o.0.len()).max().unwrap_or(0))
            }
            _ => SegShape::Mixed,
        })
        .collect()
}

/// Catalogue locus (`pack_gene` None), >= 2 adjacent distinct-motif `(M)n` groups, no long literal,
/// no interrupted repeat, and every repeat segment contiguous in enough of the reads showing it.
pub(crate) fn is_eligible(
    shapes: &[SegShape],
    is_catalogue: bool,
    contiguity: &[f64],
    p: &ShortModelParams,
) -> bool {
    if !is_catalogue || shapes.contains(&SegShape::Mixed) {
        return false;
    }
    if shapes
        .iter()
        .any(|s| matches!(s, SegShape::Literal(n) if *n >= p.split_literal_bp))
    {
        return false;
    }
    let adjacent_switch = shapes.windows(2).any(|w| match (&w[0], &w[1]) {
        (SegShape::Repeat(a), SegShape::Repeat(b)) => a != b,
        _ => false,
    });
    adjacent_switch && contiguity.iter().all(|&f| f >= p.segment_contiguity_min)
}

/// Per-segment observed complete counts with read support.
#[derive(Debug, Clone, Default)]
pub(crate) struct SegmentEvidence {
    pub(crate) complete: Vec<BTreeMap<u32, u32>>,
}

impl SegmentEvidence {
    pub(crate) fn new(n_segments: usize) -> Self {
        Self {
            complete: vec![BTreeMap::new(); n_segments],
        }
    }

    fn vote(&mut self, seg: usize, count: u32) {
        if let Some(m) = self.complete.get_mut(seg) {
            *m.entry(count).or_insert(0) += 1;
        }
    }

    /// An enclosing read completes every segment.
    pub(crate) fn add_enclosing(&mut self, segment_counts: &[u32]) {
        for (i, &c) in segment_counts.iter().enumerate() {
            self.vote(i, c);
        }
    }

    /// A left partial completes the segments before its last non-empty one; a right partial
    /// completes the segments after its first non-empty one.
    pub(crate) fn add_partial(&mut self, f: &FlankingPartialFrag) {
        for i in complete_segments(f) {
            if let Some(&c) = f.segments.get(i) {
                self.vote(i, c);
            }
        }
    }
}

fn complete_segments(f: &FlankingPartialFrag) -> std::ops::Range<usize> {
    let nz = |s: &&u32| **s > 0;
    if f.anchored_left {
        0..f.segments.iter().rposition(|s| nz(&s)).unwrap_or(0)
    } else {
        f.segments
            .iter()
            .position(|s| nz(&s))
            .map_or(0..0, |j| j + 1..f.segments.len())
    }
}

/// Candidate values per segment: the (at most 4) best-supported observed counts `± radius`; a
/// never-completed segment keeps `one_d[i]`. `None` when the state product exceeds the cap.
pub(crate) fn candidate_states(
    ev: &SegmentEvidence,
    one_d: &[(u32, u32)],
    p: &ShortModelParams,
) -> Option<Vec<Vec<u32>>> {
    let mut per_seg = Vec::with_capacity(ev.complete.len());
    for (i, obs) in ev.complete.iter().enumerate() {
        let vals = if obs.is_empty() {
            let (lo, hi) = one_d.get(i).copied()?;
            (lo..=hi).collect()
        } else {
            cluster_values(obs, p.segment_cluster_radius)
        };
        per_seg.push(vals);
    }
    let mut n_states = 1_usize;
    for v in &per_seg {
        n_states = n_states.saturating_mul(v.len());
        if n_states > p.segment_state_cap || v.is_empty() {
            return None;
        }
    }
    Some(cartesian(&per_seg))
}

fn cluster_values(obs: &BTreeMap<u32, u32>, radius: u32) -> Vec<u32> {
    let mut ranked: Vec<(u32, u32)> = obs.iter().map(|(&c, &n)| (c, n)).collect();
    ranked.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    let mut out: Vec<u32> = ranked
        .iter()
        .take(MAX_VALUES_PER_SEGMENT)
        .flat_map(|&(c, _)| c.saturating_sub(radius)..=c.saturating_add(radius))
        .collect();
    out.sort_unstable();
    out.dedup();
    out
}

fn cartesian(per_seg: &[Vec<u32>]) -> Vec<Vec<u32>> {
    let mut acc: Vec<Vec<u32>> = vec![Vec::new()];
    for vals in per_seg {
        acc = acc
            .iter()
            .flat_map(|prefix| {
                vals.iter().map(move |&v| {
                    let mut s = prefix.clone();
                    s.push(v);
                    s
                })
            })
            .collect();
    }
    acc
}

/// Enclosing-read factor: product of per-segment stutter weights `stutter(obs, truth)`.
pub(crate) fn enclosing_state_factor(
    obs: &[u32],
    state: &[u32],
    stutter: &dyn Fn(u32, u32) -> f64,
) -> f64 {
    obs.iter()
        .zip(state)
        .map(|(&o, &t)| stutter(o, t))
        .product()
}

/// Partial-read factor: stutter on each completed segment, partial-step rule on the open one.
pub(crate) fn partial_state_factor(
    f: &FlankingPartialFrag,
    state: &[u32],
    stutter: &dyn Fn(u32, u32) -> f64,
    p: &ShortModelParams,
) -> f64 {
    let done = complete_segments(f);
    let open = if f.anchored_left {
        done.end
    } else {
        done.start.saturating_sub(1)
    };
    let mut factor = 1.0;
    for i in done {
        if let (Some(&o), Some(&t)) = (f.segments.get(i), state.get(i)) {
            factor *= stutter(o, t);
        }
    }
    if let (Some(&need), Some(&have)) = (f.segments.get(open), state.get(open)) {
        factor *= if have >= need {
            1.0
        } else if have + 1 >= need {
            p.partial_step_factor
        } else {
            p.short_floor_eps
        };
    }
    factor
}

#[cfg(test)]
#[path = "segment_states_tests.rs"]
mod tests;
