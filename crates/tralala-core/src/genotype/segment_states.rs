//! Per-segment candidate states for motif-switch catalogue loci (`DM2 (CAGG)n(CAGA)n(CA)n`).
//!
//! A total repeat count `c` is split into a segment vector; reads that complete a segment vote
//! for its count, so the grid only holds observed per-segment values `± radius`. At most one
//! segment that partial reads show longer than every vote (an expanded `SCA8` CTG) is free: it
//! takes `c` minus the rest. Catalogue loci only, whose pack orientation is the reference `+`
//! strand, so a 5'-anchored partial starts at segment 0.

use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;

use crate::catalog::LocusSpec;
use crate::catalog::types::{ClassBranch, CompiledSegment, SegmentLengthPrior};
use crate::genotype::fragment::{ClassifiedFragments, EnclosingFrag, FlankingPartialFrag};
use crate::genotype::params::ShortModelParams;
use crate::genotype::short_grid::ActiveBranch;
use crate::genotype::types::CalledAllele;
use crate::genotype::uncounted_states::uncounted_run_states;
use crate::seq::canonical_motif;

/// Grammar segment shape as seen by the eligibility rule.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum SegShape {
    /// Pure single-motif repeat `(M)n`.
    Repeat(Vec<u8>),
    /// Repeat with more than one unit (interrupted, e.g. `FMR1` `CGG/AGG`), and its units.
    Mixed(Vec<Vec<u8>>),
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
            CompiledSegment::Repeat { units, .. } => {
                SegShape::Mixed(units.iter().map(|u| u.seq.clone()).collect())
            }
            _ => SegShape::Mixed(Vec::new()),
        })
        .collect()
}

/// Catalogue locus (`pack_gene` None), >= 2 adjacent distinct-motif `(M)n` groups or a
/// [`short_literal_compound`], no long literal, no other interrupted repeat, and every repeat
/// segment contiguous in enough of the reads showing it.
pub(crate) fn is_eligible(
    shapes: &[SegShape],
    is_catalogue: bool,
    contiguity: &[f64],
    p: &ShortModelParams,
) -> bool {
    let short_literal = short_literal_compound(shapes);
    if !is_catalogue || (shapes.iter().any(|s| matches!(s, SegShape::Mixed(_))) && !short_literal) {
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
    (adjacent_switch || short_literal)
        && shapes
            .iter()
            .zip(contiguity)
            .all(|(s, &f)| matches!(s, SegShape::Literal(_)) || f >= p.segment_contiguity_min)
}

/// Different motif families either side of every short literal (`RUNX2 (CAR)nGAG(GCD)n`, `HTT`):
/// a read through one segment and the literal sizes it (RUNX2 40/51 called 40/45). One family
/// either side (`SCA17 (CAG)nCAACAGCAA(CAG)n`) stays 1-D: partials tie between the tracts.
fn short_literal_compound(shapes: &[SegShape]) -> bool {
    let rep = |s: &SegShape| !matches!(s, SegShape::Literal(_));
    let mut windows = shapes
        .windows(3)
        .filter(|w| rep(&w[0]) && matches!(w[1], SegShape::Literal(n) if n > 0) && rep(&w[2]))
        .peekable();
    windows.peek().is_some() && windows.all(|w| !same_family(&w[0], &w[2]))
}

/// One family: equal canonical unit sets (`CAG`/`AGC`/`CTG`) or a shared unit (`(CAG/CAA)n`).
/// ponytail: not any shared canonical unit: RUNX2 `(CAR)n`/`(GCD)n` share `AGC` out of frame.
fn same_family(a: &SegShape, b: &SegShape) -> bool {
    let units = |s: &SegShape| match s {
        SegShape::Repeat(u) => vec![u.clone()],
        SegShape::Mixed(us) => us.clone(),
        SegShape::Literal(_) => Vec::new(),
    };
    let (ua, ub) = (units(a), units(b));
    let canon = |us: &[Vec<u8>]| {
        us.iter()
            .map(|u| canonical_motif(u))
            .collect::<BTreeSet<_>>()
    };
    ua.iter().any(|u| ub.contains(u)) || canon(&ua) == canon(&ub)
}

/// Per-segment observed complete counts with read support, and the longest open count.
#[derive(Debug, Clone, Default)]
pub(crate) struct SegmentEvidence {
    pub(crate) complete: Vec<BTreeMap<u32, u32>>,
    pub(crate) open_max: Vec<u32>,
}

impl SegmentEvidence {
    pub(crate) fn new(n_segments: usize) -> Self {
        Self {
            complete: vec![BTreeMap::new(); n_segments],
            open_max: vec![0; n_segments],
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

    /// A partial votes for the segments it closes and bounds the one it leaves open.
    pub(crate) fn add_partial(&mut self, f: &FlankingPartialFrag, p: &ShortModelParams) {
        let (done, open) = closed_segments(&f.segments, f.from_seg0, p.segment_min_run);
        for i in done {
            if let Some(&c) = f.segments.get(i) {
                self.vote(i, c);
            }
        }
        if let Some(j) = open
            && let (Some(m), Some(&c)) = (self.open_max.get_mut(j), f.segments.get(j))
        {
            *m = (*m).max(c);
        }
    }

    /// Per segment: share of completing votes showing a run of `>= min_run` units (`FRDA`
    /// `(GAA)n(GAAGGA)n` reads complete the second segment empty). No vote: 0.
    pub(crate) fn contiguity(&self, min_run: u32) -> Vec<f64> {
        self.complete
            .iter()
            .map(|m| {
                let all: u32 = m.values().sum();
                let runs: u32 = m.range(min_run..).map(|(_, &n)| n).sum();
                if all == 0 {
                    0.0
                } else {
                    f64::from(runs) / f64::from(all)
                }
            })
            .collect()
    }
}

/// Segments a partial completes and the one it leaves open. A run shorter than `min_run` at the
/// open end is a clipped unit, not a segment (`DM2 [26, 4, 1]`: the read ends inside CAGA).
pub(crate) fn closed_segments(
    segs: &[u32],
    from_seg0: bool,
    min_run: u32,
) -> (Range<usize>, Option<usize>) {
    let run = |s: &u32| *s >= min_run;
    let n = segs.len();
    if from_seg0 {
        segs.iter()
            .rposition(run)
            .map_or((0..0, None), |j| (0..j, Some(j)))
    } else {
        segs.iter()
            .position(run)
            .map_or((n..n, None), |j| (j + 1..n, Some(j)))
    }
}

/// Whether a partial's tail runs through every variable-length counted repeat into a segment
/// past them (`CCD_RUNX2` polyQ(23) | GAG | polyA read from the 3' flank): it shows the count.
/// A counted fixed-length open segment must show all its units (`RCPS_EIF4A3` 2-unit suffix).
pub(crate) fn partial_closes_count(
    locus: &LocusSpec,
    (branch_id, segs): (&str, &[u32]),
    from_seg0: bool,
    min_run: u32,
) -> bool {
    let Some(cb) = locus.branches.iter().find(|b| b.id == branch_id) else {
        return false;
    };
    let variable = |i: usize| {
        cb.counted_mask.get(i).copied().unwrap_or(false)
            && matches!(cb.segments.get(i), Some(CompiledSegment::Repeat { length_prior, .. })
                if !matches!(length_prior, SegmentLengthPrior::Fixed(_)))
    };
    let fixed_len = |j: usize| match cb.segments.get(j) {
        Some(CompiledSegment::Repeat {
            length_prior: SegmentLengthPrior::Fixed(n),
            ..
        }) => Some(*n),
        Some(CompiledSegment::Fixed { counted_units, .. }) => Some(*counted_units),
        _ => None,
    };
    let counted = |j: usize| cb.counted_mask.get(j).copied().unwrap_or(false);
    let (done, open) = closed_segments(segs, from_seg0, min_run);
    segs.len() == cb.segments.len()
        && open
            .is_some_and(|j| !variable(j) && (!counted(j) || segs.get(j).copied() == fixed_len(j)))
        && done.clone().any(variable)
        && (0..segs.len()).all(|i| !variable(i) || done.contains(&i))
}

/// Whether a tail closes a non-empty literal of a same-shape branch (RUNX2 `GAG`, also via
/// `spacer_lost`, which clears it); FAME1's empty `body2` or DM2's `CAGG`/`CAGA` is not.
pub(crate) fn partial_crosses_literal(
    locus: &LocusSpec,
    (branch_id, segs): (&str, &[u32]),
    from_seg0: bool,
    min_run: u32,
) -> bool {
    let own = locus.branches.iter().find(|b| b.id == branch_id);
    let n = own.map(|b| b.segments.len());
    let literals: Vec<usize> = (locus.branches.iter())
        .filter(|b| Some(b.segments.len()) == n)
        .flat_map(|b| shapes_from_segments(&b.segments).into_iter().enumerate())
        .filter_map(|(i, s)| matches!(s, SegShape::Literal(l) if l > 0).then_some(i))
        .collect();
    closed_segments(segs, from_seg0, min_run)
        .0
        .any(|i| literals.contains(&i))
}

/// Segments that partial reads show longer than every completing vote `+ radius`.
fn free_segments(ev: &SegmentEvidence, r: u32) -> Vec<usize> {
    (0..ev.complete.len())
        .filter(|&i| {
            let top = ev.complete[i].keys().next_back().map(|&m| m + r);
            ev.open_max.get(i).copied().unwrap_or(0) > top.unwrap_or(0)
        })
        .collect()
}

/// Counted segments that may hold an expansion: the free one if partials show it, else those
/// whose motif an anchored or paired `IRR` shows, else every counted segment.
fn excess_sinks(
    ev: &SegmentEvidence,
    cb: &ClassBranch,
    frags: &ClassifiedFragments,
    r: u32,
) -> Vec<usize> {
    let counted = |j: &usize| cb.counted_mask.get(*j).copied().unwrap_or(false);
    if let [j] = free_segments(ev, r)[..] {
        return vec![j];
    }
    let seen = |m: &[u8]| {
        frags.anchored_irrs.iter().any(|a| a.canonical_motif == m)
            || frags.local_paired_irrs.contains_key(m)
    };
    let all: Vec<usize> = (0..cb.segments.len()).filter(counted).collect();
    let irr: Vec<usize> = all
        .iter()
        .copied()
        .filter(|&j| match cb.segments.get(j) {
            Some(CompiledSegment::Repeat { units, .. }) => units
                .first()
                .is_some_and(|u| seen(&canonical_motif(&u.seq))),
            _ => false,
        })
        .collect();
    if irr.is_empty() { all } else { irr }
}

/// Candidate `(total, segment vector)` states for the grid totals: observed counts `± radius`
/// per segment, the free segment (see module docs) set to `c` minus the rest. `None` keeps the
/// 1-D grid: more output states than the cap, or two free segments.
pub(crate) fn candidate_states(
    ev: &SegmentEvidence,
    counted: &[bool],
    totals: &[u32],
    p: &ShortModelParams,
) -> Option<Vec<(u32, Vec<u32>)>> {
    let r = p.segment_cluster_radius;
    let free = free_segments(ev, r);
    if free.len() > 1
        || free
            .iter()
            .any(|&j| !counted.get(j).copied().unwrap_or(false))
    {
        return None;
    }
    let free = free.first().copied();
    let mut per_seg = Vec::with_capacity(ev.complete.len());
    let mut n_states = 1_usize;
    for (i, obs) in ev.complete.iter().enumerate() {
        let vals = if Some(i) == free {
            vec![0]
        } else {
            cluster_values(obs, r, p.segment_max_values)
        };
        n_states = n_states.saturating_mul(vals.len());
        if n_states > p.segment_state_cap || vals.is_empty() {
            return None;
        }
        per_seg.push(vals);
    }
    let mut out = Vec::new();
    for s in cartesian(&per_seg) {
        let base: u32 = s.iter().zip(counted).filter(|t| *t.1).map(|t| *t.0).sum();
        if let Some(j) = free {
            for &c in totals {
                if let Some(v) = c.checked_sub(base) {
                    let mut t = s.clone();
                    t[j] = v;
                    out.push((c, t));
                }
            }
        } else if totals.contains(&base) {
            out.push((base, s));
        }
        if out.len() > p.segment_state_cap {
            return None;
        }
    }
    Some(out)
}

fn cluster_values(obs: &BTreeMap<u32, u32>, radius: u32, max_values: usize) -> Vec<u32> {
    let mut ranked: Vec<(u32, u32)> = obs.iter().map(|(&c, &n)| (c, n)).collect();
    ranked.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    let mut out: Vec<u32> = ranked
        .iter()
        .take(max_values)
        .flat_map(|&(c, _)| c.saturating_sub(radius)..=c.saturating_add(radius))
        .collect();
    out.sort_unstable();
    out.dedup();
    out
}

pub(crate) fn cartesian(per_seg: &[Vec<u32>]) -> Vec<Vec<u32>> {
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

fn votes(e: &EnclosingFrag, b_idx: usize, n: usize, p: &ShortModelParams) -> bool {
    let d = &e.best_decomp;
    d.branch_idx == b_idx && d.segment_counts.len() == n && d.purity >= p.segment_purity_min
}

/// Votes of the enclosing reads and partials decomposed on branch `(index, id, n segments)`.
fn branch_evidence(
    (b_idx, branch_id, n): (usize, &str, usize),
    frags: &ClassifiedFragments,
    p: &ShortModelParams,
) -> SegmentEvidence {
    let mut ev = SegmentEvidence::new(n);
    for e in frags.enclosing.iter().filter(|e| votes(e, b_idx, n, p)) {
        ev.add_enclosing(&e.best_decomp.segment_counts);
    }
    for f in &frags.flanking_partials {
        if f.branch_id == branch_id && f.segments.len() == n {
            ev.add_partial(f, p);
        }
    }
    ev
}

/// `(motif slot, modal count)` of each uncounted repeat segment of branch `b_idx` over the
/// flank tails that close it, on any class with that segment at that place (`HD_HTT` CCG after
/// the counted CAG tract, read on `default` for a `loss_of_interruption` allele). Only tails of
/// more than `floor` counted units vote: they come from an allele longer than any shorter one,
/// whose enclosing reads and tails hold its own CCG run. `None` if a segment has no vote.
pub(crate) fn uncounted_repeat_modes(
    locus: &LocusSpec,
    (b_idx, frags, floor): (usize, &ClassifiedFragments, u32),
    p: &ShortModelParams,
) -> Option<Vec<(usize, u32)>> {
    let cb = locus.branches.get(b_idx)?;
    let seg_id = |b: &ClassBranch, i: usize| match b.segments.get(i) {
        Some(CompiledSegment::Repeat { id, .. }) => Some(id.clone()),
        _ => None,
    };
    let mut out = Vec::new();
    for (i, seg) in cb.segments.iter().enumerate() {
        let CompiledSegment::Repeat { units, .. } = seg else {
            continue;
        };
        if cb.counted_mask.get(i).copied().unwrap_or(true) {
            continue;
        }
        let slot = units
            .first()
            .and_then(|u| locus.motifs_ref_oriented.iter().position(|m| *m == u.seq))?;
        let mut votes = BTreeMap::<u32, u32>::new();
        for f in frags
            .flanking_partials
            .iter()
            .filter(|f| f.min_units > floor)
        {
            let fb = locus.branches.iter().find(|b| b.id == f.branch_id);
            let same = fb.is_some_and(|b| seg_id(b, i) == seg_id(cb, i));
            let (done, _) = closed_segments(&f.segments, f.from_seg0, p.segment_min_run);
            if let Some(&c) = f.segments.get(i).filter(|_| same && done.contains(&i)) {
                *votes.entry(c).or_insert(0) += 1;
            }
        }
        let mode = votes
            .iter()
            .max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(a.0)))?;
        out.push((slot, *mode.0));
    }
    Some(out)
}

/// Per-motif counts of a sequence-less allele of `total` units on a branch whose counted
/// repeat segments carry >= 2 motifs, from the reads that close a segment: the [`candidate_states`] vector whose
/// values the most votes show. A default split put an `SCA37 (AAAAT)n(GAAAT)n` pure-`AAAAT`
/// 200 bp allele at `[1, 40]`. Empty when no state is backed or two tie: the reads cannot split
/// it. `None`: one motif, so the total is the split.
pub(crate) fn evidence_motif_counts(
    locus: &LocusSpec,
    branch: &ActiveBranch,
    frags: &ClassifiedFragments,
    total: u32,
    p: &ShortModelParams,
) -> Option<Vec<u32>> {
    let b_idx = branch.branch_idx?;
    let cb = locus.branches.get(b_idx)?;
    if !needs_read_split(cb) {
        return None;
    }
    let ev = branch_evidence((b_idx, &branch.branch_id, cb.segments.len()), frags, p);
    let states = candidate_states(&ev, &cb.counted_mask, &[total], p).unwrap_or_default();
    let support = |s: &[u32]| -> u32 {
        s.iter()
            .zip(&ev.complete)
            .map(|(v, m)| m.get(v).copied().unwrap_or(0))
            .sum()
    };
    let mut ranked: Vec<(u32, &[u32])> = states.iter().map(|(_, s)| (support(s), &s[..])).collect();
    ranked.sort_by_key(|r| std::cmp::Reverse(r.0));
    Some(match ranked[..] {
        [(top, s), (next, _), ..] if top > next => state_motif_counts(locus, cb, s),
        [(top, s)] if top > 0 => state_motif_counts(locus, cb, s),
        _ => Vec::new(),
    })
}

/// Whether the counted repeat segments carry >= 2 motifs, so a total has a per-motif split
/// (`SCA17 (CAG)nCAACAGCAA(CAG)n` counts one motif in two segments: nothing to split).
fn needs_read_split(cb: &ClassBranch) -> bool {
    let mut motifs = cb
        .segments
        .iter()
        .zip(&cb.counted_mask)
        .filter(|t| *t.1)
        .filter_map(|(s, _)| match s {
            CompiledSegment::Repeat { units, .. } => units.first().map(|u| u.motif_idx),
            _ => None,
        });
    motifs.next().is_some_and(|m| motifs.any(|o| o != m))
}

/// `(total, segment vector, length bp)` grid states of an eligible branch; `None` keeps 1-D.
/// `grid`: totals near the coarse MAP, the coarse MAP totals the states must cover (else an
/// expanded segment no read completes would be unrepresentable), and the fine 1-D totals.
pub(crate) fn branch_segment_states(
    locus: &LocusSpec,
    branch: &ActiveBranch,
    frags: &ClassifiedFragments,
    (totals, map_c, fine): (&[u32], &[u32], &[u32]),
    p: &ShortModelParams,
) -> Option<Vec<(u32, Vec<u32>, u32)>> {
    let b_idx = branch.branch_idx?;
    let cb = locus.branches.get(b_idx)?;
    if !branch.runs.is_empty() {
        return uncounted_run_states((cb, branch), (totals, fine), p);
    }
    let shapes = shapes_from_segments(&cb.segments);
    let ev = branch_evidence((b_idx, &branch.branch_id, shapes.len()), frags, p);
    let contiguity = ev.contiguity(p.segment_min_run);
    if !is_eligible(&shapes, locus.pack_gene.is_none(), &contiguity, p) {
        return None;
    }
    let states = candidate_states(&ev, &cb.counted_mask, totals, p)?;
    let mut out: Vec<(u32, Vec<u32>, u32)> = states
        .into_iter()
        .map(|(c, s)| {
            let len = state_len_bp(&cb.segments, &s);
            (c, s, len)
        })
        .collect();
    let tol = (p.segment_cluster_radius, p.segment_cover_frac);
    if out.is_empty() || !covers_alleles(&out, map_c, tol) {
        return None;
    }
    let sinks = excess_sinks(&ev, cb, frags, p.segment_cluster_radius);
    let top = out.iter().map(|s| s.0).max().unwrap_or(0);
    let grid = (top, out.len(), fine);
    let supra = supra_states(&ev, (&cb.counted_mask, &sinks), grid, p)?;
    out.extend(supra.into_iter().map(|(c, s)| {
        let len = state_len_bp(&cb.segments, &s);
        (c, s, len)
    }));
    Some(out)
}

/// States for the fine 1-D totals beyond the largest state: the modal vote vector with one
/// sink segment (see [`excess_sinks`]) absorbing the excess. Coarse mass on an expansion the
/// votes cannot reach would otherwise vanish into a confident normal call; a plain 1-D point
/// there skips the per-segment stutter the states pay and outscores them. `top`: the largest of
/// the `n_states` vote states. `None` when all states would exceed the cap.
fn supra_states(
    ev: &SegmentEvidence,
    (counted, sinks): (&[bool], &[usize]),
    (top, n_states, fine): (u32, usize, &[u32]),
    p: &ShortModelParams,
) -> Option<Vec<(u32, Vec<u32>)>> {
    let tol = (p.segment_cluster_radius, p.segment_cover_frac);
    let lim = top.saturating_add(cover_tol(top, tol));
    let modal: Vec<u32> = ev
        .complete
        .iter()
        .map(|m| {
            m.iter()
                .max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(a.0)))
                .map_or(0, |t| *t.0)
        })
        .collect();
    let rest: u32 = modal
        .iter()
        .zip(counted)
        .filter(|t| *t.1)
        .map(|t| *t.0)
        .sum();
    let mut out = Vec::new();
    for &c in fine.iter().filter(|&&c| c > lim) {
        for &j in sinks {
            let Some(&m) = modal.get(j) else { continue };
            // Only a sink growing past its mode: a shrunk one duplicates or contradicts a vote.
            if let Some(v) = c.checked_sub(rest.saturating_sub(m)).filter(|&v| v > m) {
                let mut s = modal.clone();
                s[j] = v;
                out.push((c, s));
            }
        }
    }
    (n_states + out.len() <= p.segment_state_cap).then_some(out)
}

fn state_len_bp(segs: &[CompiledSegment], state: &[u32]) -> u32 {
    let lit = |s: &[u8]| u32::try_from(s.len()).unwrap_or(0);
    segs.iter()
        .zip(state)
        .map(|(seg, &v)| match seg {
            CompiledSegment::Repeat { units, .. } => {
                v.saturating_mul(units.first().map_or(0, |u| lit(&u.seq)))
            }
            CompiledSegment::Fixed { seq, .. } => lit(seq),
            CompiledSegment::Choice { options, .. } => {
                options.iter().map(|o| lit(&o.0)).max().unwrap_or(0)
            }
            _ => 0,
        })
        .fold(0, u32::saturating_add)
}

/// Writes a segment-vector MAP state as per-motif counts and its exact length, unless a read
/// consensus already gave the allele its sequence or the reported count moved off the state.
pub(crate) fn write_state_allele(
    allele: &mut CalledAllele,
    locus: &LocusSpec,
    branch: &ActiveBranch,
    (state, len_bp): (Option<&[u32]>, u32),
) {
    let Some((cb, state)) = branch
        .branch_idx
        .and_then(|i| locus.branches.get(i))
        .zip(state)
    else {
        return;
    };
    let total: u32 = state
        .iter()
        .zip(&cb.counted_mask)
        .filter(|t| *t.1)
        .map(|t| *t.0)
        .sum();
    if allele.alt_seq.is_some() || total != allele.repcn {
        return;
    }
    // A segment of several units cannot split its motifs (`DM2` CCTG with CAGA/CAGC units).
    let one_unit = |s: &CompiledSegment| !matches!(s, CompiledSegment::Repeat { units, .. } if units.len() > 1);
    if cb.segments.iter().all(one_unit) {
        allele.motif_counts = state_motif_counts(locus, cb, state);
    }
    allele.allele_bp = len_bp;
}

/// A segment vector as per-motif counts (each repeat segment's unit in the locus motif list).
fn state_motif_counts(locus: &LocusSpec, cb: &ClassBranch, state: &[u32]) -> Vec<u32> {
    let mut mc = vec![0_u32; locus.motifs_ref_oriented.len()];
    for (seg, &v) in cb.segments.iter().zip(state) {
        if let CompiledSegment::Repeat { units, .. } = seg
            && let Some(u) = units.first()
            && let Some(slot) = locus.motifs_ref_oriented.iter().position(|m| *m == u.seq)
        {
            mc[slot] += v;
        }
    }
    mc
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

/// [`enclosing_state_factor`] of a read that votes on branch `b_idx`, else `None`.
pub(crate) fn enclosing_factor(
    e: &EnclosingFrag,
    (b_idx, state): (usize, &[u32]),
    stutter: &dyn Fn(u32, u32) -> f64,
    p: &ShortModelParams,
) -> Option<f64> {
    votes(e, b_idx, state.len(), p)
        .then(|| enclosing_state_factor(&e.best_decomp.segment_counts, state, stutter))
}

/// Partial-read factor: stutter on each completed segment (tempered by `segment_cross_weight`
/// through a literal); the open one is left to the 1-D bp bound. 1 on another branch.
pub(crate) fn partial_state_factor(
    f: &FlankingPartialFrag,
    (branch_id, state): (&str, &[u32]),
    stutter: &dyn Fn(u32, u32) -> f64,
    p: &ShortModelParams,
) -> f64 {
    if f.branch_id != branch_id || f.segments.len() != state.len() {
        return 1.0;
    }
    let w = [1.0, p.segment_cross_weight][usize::from(f.crosses_literal)];
    let (done, _) = closed_segments(&f.segments, f.from_seg0, p.segment_min_run);
    done.map(|i| stutter(f.segments[i], state[i]).powf(w))
        .product()
}

/// True when every coarse 1-D allele total has a state within `max(radius, frac x total)` units:
/// a state set that misses one (an expanded segment no read completes) would drop that allele.
pub(crate) fn covers_alleles(
    states: &[(u32, Vec<u32>, u32)],
    totals: &[u32],
    (radius, frac): (u32, f64),
) -> bool {
    totals.iter().all(|&c| {
        let tol = cover_tol(c, (radius, frac));
        states.iter().any(|s| s.0.abs_diff(c) <= tol)
    })
}

/// `max(radius, frac x total)`: how far a state total may sit from a 1-D total it stands for.
pub(crate) fn cover_tol(total: u32, (radius, frac): (u32, f64)) -> u32 {
    radius.max(crate::num::f64_to_u32_clamped(frac * f64::from(total)))
}

#[cfg(test)]
#[path = "segment_states_tests.rs"]
mod tests;
