//! Per-allele lengths of uncounted repeat runs (`HD_HTT (CAG)n CAACAGCCGCCA (CCG)n` counts CAG
//! only).
//!
//! The 1-D map `L(c)` adds one length per branch for each uncounted run (its enclosing reads'
//! median, in practice the short allele's), so where the alleles differ in it the long allele's
//! length evidence moved its count: `(CAG)60(CCG)10` beside `(CAG)18(CCG)7` read the 9 extra
//! CCG bp as 3 CAG (62-63). Each run length that reads completing the run show becomes a latent
//! state `(c, u)` of length `L(c) + (u - u0) x unit`; every grid point (1-D ones at `u0`) scores
//! those reads' run by stutter, so each allele's `u` is fit to the reads only it explains and
//! the count posterior sums over `u`.

use std::collections::{BTreeMap, BTreeSet};

use crate::catalog::LocusSpec;
use crate::catalog::types::{ClassBranch, CompiledSegment, SegmentLengthPrior, UnitDef};
use crate::genotype::fragment::{ClassifiedFragments, FlankingPartialFrag};
use crate::genotype::params::ShortModelParams;
use crate::genotype::segment_states::{cartesian, closed_segments};
use crate::genotype::short_grid::{ActiveBranch, rounded_mean_u32, uncounted_repeat_modal_units};
use crate::num::usize_to_f64;

/// An uncounted repeat segment of a branch and the run length each read shows.
#[derive(Debug, Clone)]
pub(crate) struct UncountedRun {
    seg: usize,
    unit_bp: u32,
    /// The length the 1-D geometry (`uncounted_bp`) holds.
    u0: u32,
    /// Per enclosing read / flanking partial: its run length, `None` if it does not complete
    /// the run. Reads decoded on any class with this segment at this place vote (`HD_HTT` CCG
    /// tails decoded on `default` for a `loss_of_interruption` allele).
    enclosing_obs: Vec<Option<u32>>,
    partial_obs: Vec<Option<u32>>,
}

/// A branch's uncounted runs and, per flanking partial, the units it shows of the one variable
/// counted repeat when it completes it (any class with that segment at that place; not a
/// branch's own count-closing tail, which `flanking_partial_point_rate` scores by its count).
/// The count side keeps a tail's run tied to its allele: scoring the runs alone let unenclosed
/// alleles swap runs, both counts shifting by the difference (`DM2` 12/40 called 21/30).
#[derive(Debug, Clone, Default)]
pub(crate) struct UncountedRuns {
    runs: Vec<UncountedRun>,
    counted_partial_obs: Vec<Option<u32>>,
}

impl UncountedRuns {
    pub(crate) fn is_empty(&self) -> bool {
        self.runs.is_empty()
    }
}

fn seg_id(cb: &ClassBranch, i: usize) -> Option<&str> {
    match cb.segments.get(i) {
        Some(CompiledSegment::Repeat { id, .. }) => Some(id.as_str()),
        _ => None,
    }
}

/// [`UncountedRuns`] of branch `b_idx`.
pub(crate) fn uncounted_runs(
    locus: &LocusSpec,
    b_idx: usize,
    frags: &ClassifiedFragments,
    p: &ShortModelParams,
) -> UncountedRuns {
    let Some(cb) = locus.branches.get(b_idx) else {
        return UncountedRuns::default();
    };
    let runs = run_obs(locus, cb, b_idx, (frags, p));
    let counted_partial_obs = match variable_counted_segment(cb) {
        Some(var) if !runs.is_empty() => frags
            .flanking_partials
            .iter()
            .map(|f| {
                let own = f.closes_count && f.branch_id == cb.id;
                partial_seg_obs(locus, (cb, var), f, p).filter(|_| !own)
            })
            .collect(),
        _ => Vec::new(),
    };
    UncountedRuns {
        runs,
        counted_partial_obs,
    }
}

/// Units of segment `i` (as on `cb`) a partial shows when it completes it, on any class with that
/// segment at that place.
fn partial_seg_obs(
    locus: &LocusSpec,
    (cb, i): (&ClassBranch, usize),
    f: &FlankingPartialFrag,
    p: &ShortModelParams,
) -> Option<u32> {
    let fb = locus.branches.iter().find(|b| b.id == f.branch_id)?;
    let (done, _) = closed_segments(&f.segments, f.from_seg0, p.segment_min_run);
    let ok = seg_id(fb, i) == seg_id(cb, i) && done.contains(&i);
    f.segments.get(i).copied().filter(|_| ok)
}

fn run_obs(
    locus: &LocusSpec,
    cb: &ClassBranch,
    b_idx: usize,
    (frags, p): (&ClassifiedFragments, &ShortModelParams),
) -> Vec<UncountedRun> {
    let mut out = Vec::new();
    for (i, seg) in cb.segments.iter().enumerate() {
        let CompiledSegment::Repeat {
            units,
            length_prior,
            ..
        } = seg
        else {
            continue;
        };
        if counted(cb, i) {
            continue;
        }
        let same = |o: Option<&ClassBranch>| o.is_some_and(|o| seg_id(o, i) == seg_id(cb, i));
        let enclosing_obs = frags
            .enclosing
            .iter()
            .map(|e| {
                let d = &e.best_decomp;
                let n = locus.branches.get(d.branch_idx).map(|b| b.segments.len());
                let ok = same(locus.branches.get(d.branch_idx))
                    && n == Some(d.segment_counts.len())
                    && d.purity >= p.segment_purity_min;
                d.segment_counts.get(i).copied().filter(|_| ok)
            })
            .collect();
        let partial_obs = frags
            .flanking_partials
            .iter()
            .map(|f| partial_seg_obs(locus, (cb, i), f, p))
            .collect();
        let purity = p.uncounted_min_purity;
        out.push(UncountedRun {
            seg: i,
            unit_bp: unit_bp(units),
            u0: uncounted_repeat_modal_units(i, length_prior, (frags, purity), b_idx),
            enclosing_obs,
            partial_obs,
        });
    }
    out
}

/// Per enclosing read and per flanking partial, the factor `S(o, u) / S(o, o)` of the run lengths
/// `o` it shows at the point's lengths `u` (a segment vector's, else `u0`), times that of the
/// counted repeat units it shows at the point's (`c` less the fixed counted units); `None`
/// without runs. Divided by the read's own best fit, a segment matching the point costs nothing,
/// as a read's unscored segments cost nothing on branches without runs (novel motif branches).
pub(crate) fn run_factors(
    branch: &ActiveBranch,
    (c, seg): (u32, Option<&[u32]>),
    stutter: &dyn Fn(u32, u32) -> f64,
) -> Option<(Vec<f64>, Vec<f64>)> {
    let all = &branch.runs;
    let runs = &all.runs;
    let first = runs.first()?;
    let us: Vec<u32> = runs
        .iter()
        .map(|r| seg.and_then(|s| s.get(r.seg)).copied().unwrap_or(r.u0))
        .collect();
    let ratio = |o: u32, u: u32| stutter(o, u) / stutter(o, o).max(f64::MIN_POSITIVE);
    let factor = |k: usize, pick: fn(&UncountedRun) -> &[Option<u32>]| -> f64 {
        runs.iter()
            .zip(&us)
            .filter_map(|(r, &u)| pick(r).get(k).copied().flatten().map(|o| ratio(o, u)))
            .product()
    };
    let enc = (0..first.enclosing_obs.len())
        .map(|k| factor(k, |r| &r.enclosing_obs))
        .collect();
    let v = c.saturating_sub(branch.min_counted_units);
    let counted = |k: usize| {
        let o = all.counted_partial_obs.get(k).copied().flatten();
        o.map_or(1.0, |o| ratio(o, v))
    };
    let part = (0..first.partial_obs.len())
        .map(|k| factor(k, |r| &r.partial_obs) * counted(k))
        .collect();
    Some((enc, part))
}

/// `(total, segment vector, length bp)` states for the fine totals, every supported run length
/// combination near the coarse posterior (`near`), `u0` elsewhere. `None` keeps the 1-D grid:
/// no run shows a second supported length, the branch has not exactly one variable counted
/// repeat, or the states exceed `segment_state_cap`.
pub(crate) fn uncounted_run_states(
    (cb, branch): (&ClassBranch, &ActiveBranch),
    (near, fine): (&[u32], &[u32]),
    p: &ShortModelParams,
) -> Option<Vec<(u32, Vec<u32>, u32)>> {
    let var = variable_counted_segment(cb)?;
    let runs = &branch.runs.runs;
    let values: Vec<Vec<u32>> = runs.iter().map(|r| supported_values(r, p)).collect();
    if values.iter().all(|v| v.len() < 2) {
        return None;
    }
    let combos = cartesian(&values);
    let one = [runs.iter().map(|r| r.u0).collect::<Vec<_>>()];
    let base: Vec<u32> = cb.segments.iter().map(natural_count).collect();
    let near: BTreeSet<u32> = near.iter().copied().collect();
    let mut out = Vec::new();
    for c in near.iter().chain(fine).copied().collect::<BTreeSet<u32>>() {
        let (Some(len0), Some(v)) = (branch.len_bp(c), c.checked_sub(branch.min_counted_units))
        else {
            continue;
        };
        let us = if near.contains(&c) {
            &combos[..]
        } else {
            &one[..]
        };
        for u in us {
            let mut s = base.clone();
            s[var] = v;
            let mut len = i64::from(len0);
            for (r, &x) in runs.iter().zip(u) {
                s[r.seg] = x;
                len += (i64::from(x) - i64::from(r.u0)) * i64::from(r.unit_bp);
            }
            if let Ok(len) = u32::try_from(len) {
                out.push((c, s, len));
            }
        }
        if out.len() > p.segment_state_cap {
            return None;
        }
    }
    Some(out)
}

fn counted(cb: &ClassBranch, i: usize) -> bool {
    cb.counted_mask.get(i).copied().unwrap_or(false)
}

/// The one counted repeat of variable length, else `None`.
pub(crate) fn variable_counted_segment(cb: &ClassBranch) -> Option<usize> {
    let mut var = cb.segments.iter().enumerate().filter(|&(i, s)| {
        counted(cb, i)
            && matches!(s, CompiledSegment::Repeat { length_prior, .. }
                if !matches!(length_prior, SegmentLengthPrior::Fixed(_)))
    });
    let first = var.next()?.0;
    var.next().is_none().then_some(first)
}

/// `u0` and each run length with `joint_state_min_reads` reads and `joint_state_min_frac` of the
/// reads completing the run.
fn supported_values(r: &UncountedRun, p: &ShortModelParams) -> Vec<u32> {
    let mut votes = BTreeMap::<u32, usize>::new();
    for o in r.enclosing_obs.iter().chain(&r.partial_obs).flatten() {
        *votes.entry(*o).or_insert(0) += 1;
    }
    let need = usize_to_f64(votes.values().sum()) * p.joint_state_min_frac;
    let mut out: BTreeSet<u32> = votes
        .iter()
        .filter(|&(_, &n)| usize_to_f64(n) >= need && n >= p.joint_state_min_reads)
        .map(|(&v, _)| v)
        .collect();
    out.insert(r.u0);
    out.into_iter().collect()
}

/// A segment's unit count in a state vector outside its counted repeat and runs.
fn natural_count(seg: &CompiledSegment) -> u32 {
    match seg {
        CompiledSegment::Fixed { counted_units, .. } => *counted_units,
        CompiledSegment::Repeat {
            length_prior: SegmentLengthPrior::Fixed(n),
            ..
        } => *n,
        CompiledSegment::Array { unit_indices, .. } => {
            u32::try_from(unit_indices.len()).unwrap_or(0)
        }
        _ => 0,
    }
}

/// Unit bp as the 1-D geometry takes it (`accumulate_repeat_geom`).
fn unit_bp(units: &[UnitDef]) -> u32 {
    let lens: Vec<u32> = units
        .iter()
        .map(|u| u32::try_from(u.seq.len()).unwrap_or(1).max(1))
        .collect();
    rounded_mean_u32(&lens, 1)
}
