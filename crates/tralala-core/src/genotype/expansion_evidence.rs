//! Capture expansion evidence (ws-14): distinct molecules whose read carries a pure repeat tract
//! past the locus's normal band, or anchored `IRR`s once a read is longer than that band. A
//! capture expansion drops out of its own bait, so a carrier's call is thin; such evidence keeps
//! it from the thin-call no-call (`pool_only::capture_not_assessable`).

use std::collections::BTreeSet;

use crate::catalog::{BandMasses, CompiledSegment, LocusSpec, SegmentLengthPrior};
use crate::degenerate::{class_run, degenerate_family};
use crate::genotype::fragment::AnchoredIrrFrag;
use crate::genotype::motif_tally::counted_repeat_units;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{LocusJob, RawReadRecord};
use crate::num::usize_to_f64;

/// `STR_FLAGS` entry of a thin capture call kept on expansion evidence.
pub const EXPANSION_EVIDENCE_FLAG: &str = "EXPANSION_EVIDENCE";

/// `VCF` header line for [`EXPANSION_EVIDENCE_FLAG`] (written when a call carries it).
pub const EXPANSION_EVIDENCE_META: &str = "##tralala_str_flag=<ID=EXPANSION_EVIDENCE,Description=\"Capture: a thin inconclusive call kept (not a no-call) because at least sink_gate.pool_only.capture_min_expansion_molecules distinct molecules carry a pure repeat tract past the normal band (or are anchored in-repeat reads longer than it)\">";

/// Expansion evidence of `job` in molecules: distinct mapped molecules
/// ([`distinct_molecules`]) with a pure tract past the normal band ([`min_tract_units`]), or the
/// [`long_irrs`] among `irrs` when more. An anchored in-repeat read is the evidence that still
/// shows where the tract limit is longer than any read (C9 on 2x100 bp). Where neither can show,
/// the call is not kept: an unconditional keep there made 29 % of real controls inconclusive at
/// `SCA10` (ws-14).
pub(crate) fn evidence(
    job: &LocusJob<'_>,
    irrs: &[AnchoredIrrFrag],
    model: &ShortModelParams,
) -> usize {
    let irr = long_irrs(
        irrs,
        job.locus,
        model.sink_gate.pool_only.capture_irr_tail_max,
    );
    tract_molecules(job, model).map_or(irr, |m| m.len().max(irr))
}

/// One read per distinct mapped molecule ([`distinct_molecules`]) with a pure tract past the
/// normal band ([`min_tract_units`]), with that tract's units and class (a counted unit or its
/// degenerate family); `None` where the locus has no normal band.
pub(crate) fn tract_molecules<'a>(
    job: &LocusJob<'a>,
    model: &ShortModelParams,
) -> Option<Vec<(&'a RawReadRecord, usize, Vec<u8>)>> {
    let classes = classes(job.locus);
    let margin = model.sink_gate.pool_only.capture_expansion_margin;
    let min_units = min_tract_units(job, &classes, margin)?;
    let run = |r: &RawReadRecord| {
        (classes.iter())
            .map(|c| (class_run(&r.seq, c), c))
            .max_by_key(|x| x.0)
    };
    let long = |r: &&RawReadRecord| {
        !r.is_duplicate()
            && !r.is_secondary()
            && !r.is_qc_fail()
            && !r.is_unmapped()
            && r.mapq >= model.min_irr_anchor_mapq
            && run(r).is_some_and(|x| x.0 >= min_units)
    };
    let reads = distinct_molecules(job.reads.iter().filter(long));
    let with_run = |r: &'a RawReadRecord| run(r).map(|(n, c)| (r, n, c.clone()));
    Some(reads.into_iter().filter_map(with_run).collect())
}

/// Whether `job`'s expansion evidence lifts the capture own-read bar (`no_reads::gate`): at
/// least `capture_min_expansion_molecules` molecules at a locus with a population pmf, else
/// `capture_gate_molecules_without_pmf`.
pub(crate) fn lifts_gate(
    job: &LocusJob<'_>,
    irrs: &[AnchoredIrrFrag],
    model: &ShortModelParams,
) -> bool {
    let po = model.sink_gate.pool_only;
    let pmf = job.locus.branches.first().and_then(counted_pmf).is_some();
    let need = if pmf {
        po.capture_min_expansion_molecules
    } else {
        po.capture_gate_molecules_without_pmf
    };
    evidence(job, irrs, model) >= usize::try_from(need).unwrap_or(usize::MAX)
}

/// A counted segment's population pmf and the mass the pack cut from it.
type CountedPmf<'a> = (&'a [(u32, f64)], Option<BandMasses>);

/// The one non-empty population pmf among `branch`'s counted repeat segments, with the mass
/// the pack cut from it.
fn counted_pmf(branch: &crate::catalog::ClassBranch) -> Option<CountedPmf<'_>> {
    let pmfs: Vec<_> = (branch.segments.iter().zip(&branch.counted_mask))
        .filter_map(|(s, &counted)| match s {
            CompiledSegment::Repeat {
                length_prior: SegmentLengthPrior::Empirical { pmf, masses },
                ..
            } if counted => Some((pmf.as_slice(), *masses)),
            _ => None,
        })
        .collect();
    match pmfs.as_slice() {
        [(pmf, masses)] if pmf.iter().any(|e| e.1 > 0.0) => Some((pmf, *masses)),
        _ => None,
    }
}

/// Anchored `IRR`s of `irrs` that are expansion evidence: a unique anchor (the locus's own read,
/// as `NoReads` counts it) and at least [`irr_min_bp`] in-repeat bases.
pub(crate) fn long_irrs(irrs: &[AnchoredIrrFrag], locus: &LocusSpec, tail_max: f64) -> usize {
    irr_min_bp(locus, tail_max).map_or(0, |min| {
        (irrs.iter())
            .filter(|a| a.unique_anchor && a.irr_repeat_bp >= min)
            .count()
    })
}

/// In-repeat bases a normal allele reaches with probability under `tail_max`: the pack's
/// population length pmf of its one counted repeat segment ([`pmf_tail_start`]) times its unit
/// length, else (no pmf, or curation marks its above-band mass an artefact) the normal-band
/// maximum; `None` with neither. Long normal alleles (`SCA3` 40
/// `CAG`) fill a read too, so their `IRR`s are not an expansion's. The uncounted repeat tracts'
/// longest normal bases are added ([`uncounted_bp`]): a `CNBP` read runs on into its `TCTG`
/// tract (ws-14: 9 % of real controls flagged without them).
fn irr_min_bp(locus: &LocusSpec, tail_max: f64) -> Option<u32> {
    let branch = locus.branches.first()?;
    let unit_bp = (counted_repeat_units(branch).flatten())
        .map(|u| u.seq.len())
        .max()?;
    let pmf = counted_pmf(branch).filter(|(_, m)| !m.is_some_and(|m| m.above_artefact));
    let units = match pmf {
        Some((pmf, masses)) => pmf_tail_start(pmf, masses, tail_max, normal_max(locus)),
        None => normal_max(locus)?,
    };
    // ponytail: L follows the population tail, not the band maximum, so a rare long normal near
    // it (CBL 45-52 units against L = 23) can keep an inconclusive call; upgrade if real
    // controls are hit.
    // ponytail: L can exceed the read length (CNBP 186 bp, TBC1D7 180 bp); there no IRR counts
    // and tract reads are the only evidence. Upgrade if such loci lose dropout carriers.
    let counted = units.checked_mul(u32::try_from(unit_bp).ok()?)?;
    Some(counted.saturating_add(uncounted_bp(branch)))
}

/// Longest normal bases of the uncounted repeat segments of `branch` (each prior's maximum
/// times its longest unit; an unbounded prior adds none).
fn uncounted_bp(branch: &crate::catalog::ClassBranch) -> u32 {
    let segs = branch.segments.iter().zip(&branch.counted_mask);
    segs.filter_map(|(s, &counted)| match s {
        CompiledSegment::Repeat {
            units,
            length_prior,
            ..
        } if !counted => {
            let unit = units.iter().map(|u| u.seq.len()).max().unwrap_or(0);
            let max = match length_prior {
                SegmentLengthPrior::Fixed(n) => *n,
                SegmentLengthPrior::Uniform { max, .. }
                | SegmentLengthPrior::TruncatedNormal { max, .. } => *max,
                SegmentLengthPrior::Empirical { pmf, .. } => {
                    pmf.iter().map(|e| e.0).max().unwrap_or(0)
                }
                SegmentLengthPrior::Unbounded => 0,
            };
            Some(max.saturating_mul(u32::try_from(unit).unwrap_or(u32::MAX)))
        }
        _ => None,
    })
    .fold(0, u32::saturating_add)
}

/// The smallest count whose upper tail `P(len >= count)` in the sorted `pmf` is under
/// `tail_max`, at least one past the pmf's mode (a trivial `{N: 1}` pmf, or one keeping little of
/// the population, never puts the limit among its own alleles). With the pack's cut `masses`
/// (sim `docs/locus-pack.md`): `P(len >= x) = above_band_mass + kept * pmf_tail(x)`, `kept = 1 -
/// below - above - dropped`. Without them, the [`phantom`] bound stands in at `band_max`.
fn pmf_tail_start(
    pmf: &[(u32, f64)],
    masses: Option<BandMasses>,
    tail_max: f64,
    band_max: Option<u32>,
) -> u32 {
    let total: f64 = pmf.iter().map(|e| e.1).sum();
    let band = band_max.unwrap_or(0);
    // (tail past every count, weight of a pmf unit, mass placed at `band`)
    let (base, unit, at_band) = if let Some(m) = masses {
        (m.above, m.kept() / total, 0.0)
    } else {
        let ph = phantom(pmf, band);
        (0.0, 1.0 / (total + ph), ph / (total + ph))
    };
    let (lo, hi) = (
        pmf.first().map_or(0, |e| e.0),
        pmf.last().map_or(0, |e| e.0),
    );
    let top = hi.max(band);
    let (mut out, mut tail) = (top.saturating_add(1), base);
    let mut bins = pmf.iter().rev().peekable();
    for count in (lo..=top).rev() {
        while let Some(&(_, p)) = bins.next_if(|e| e.0 >= count) {
            tail += unit * p;
        }
        if count == band {
            tail += at_band;
        }
        if tail >= tail_max {
            break;
        }
        out = count;
    }
    let mode = pmf
        .iter()
        .max_by(|a, b| a.1.total_cmp(&b.1))
        .map_or(0, |e| e.0);
    out.max(mode.saturating_add(1))
}

/// Fallback for packs without cut masses (bins under 5 alleles dropped): each count missing from
/// `pmf` up to `band` may hold 0.8 of the smallest kept bin, all placed at `band` (the worst case
/// for the tail).
fn phantom(pmf: &[(u32, f64)], band: u32) -> f64 {
    let lo = pmf.first().map_or(0, |e| e.0);
    let floor = (pmf.iter().map(|e| e.1).filter(|&p| p > 0.0)).fold(f64::INFINITY, f64::min);
    let missing = (lo..=band)
        .filter(|c| !pmf.iter().any(|e| e.0 == *c))
        .count();
    0.8 * floor * usize_to_f64(missing)
}

/// The normal band's maximum of `locus`'s clinical bands.
fn normal_max(locus: &LocusSpec) -> Option<u32> {
    let spec = locus.clinical.as_ref()?;
    (spec.bands.iter().filter(|b| b.label == "normal"))
        .filter_map(|b| b.max)
        .max()
}

/// Distinct molecules among `reads`, the first read of each: one per qname, and a read starting
/// where an earlier one did on the same strand is its `PCR` copy (unmarked duplicates, `FASTQ`).
fn distinct_molecules<'a>(
    reads: impl Iterator<Item = &'a RawReadRecord>,
) -> Vec<&'a RawReadRecord> {
    let (mut names, mut starts) = (BTreeSet::new(), BTreeSet::new());
    let mut out = Vec::new();
    for r in reads {
        let fresh_name = names.insert(r.qname.as_slice());
        if fresh_name && starts.insert((r.ref_id, r.pos0, r.is_reverse())) {
            out.push(r);
        }
    }
    out
}

/// The shortest pure tract (units) past the normal band: its maximum plus `margin` (stutter of
/// a normal allele reaches one unit past it), capped at the smallest pathogenic band minimum
/// (`COMP` 5 -> 6, `VWA1` 2 -> 3), plus the units the reference window's longest tract has over
/// the locus's own (pure flank codons lengthen every read's tract; a neighbouring longer tract,
/// `HOXA13`'s, reaches the window's reads).
fn min_tract_units(job: &LocusJob<'_>, classes: &[Vec<u8>], margin: u32) -> Option<usize> {
    let normal = normal_max(job.locus)?;
    let pathogenic = (job.locus.clinical.iter().flat_map(|c| &c.bands))
        .filter(|b| b.label == "pathogenic")
        .map(|b| b.min)
        .min();
    let limit = normal
        .saturating_add(margin)
        .min(pathogenic.unwrap_or(u32::MAX));
    let run = |seq: &[u8]| classes.iter().map(|c| class_run(seq, c)).max().unwrap_or(0);
    let (win, w0) = (&job.ref_ctx.ref_window, job.ref_ctx.win_start0);
    let at = |x: u64| usize::try_from(x.saturating_sub(w0)).unwrap_or(usize::MAX);
    let own = win
        .get(at(job.locus.start0)..at(job.locus.end))
        .map_or(0, run);
    let extra = run(win).saturating_sub(own);
    Some(
        usize::try_from(limit)
            .unwrap_or(usize::MAX)
            .saturating_add(extra),
    )
}

/// The classes of the counted repeat segments of `locus` (the units its bands count): a
/// segment's degenerate family (`CNG`), else its units. `RUNX2`'s uncounted polyQ is none.
fn classes(locus: &LocusSpec) -> Vec<Vec<u8>> {
    let mut out = BTreeSet::new();
    for units in locus.branches.iter().flat_map(counted_repeat_units) {
        let seqs: Vec<Vec<u8>> = units.iter().map(|u| u.seq.clone()).collect();
        match degenerate_family(&seqs) {
            Some(family) => {
                out.insert(family);
            }
            None => out.extend(seqs),
        }
    }
    out.into_iter().collect()
}

#[cfg(test)]
#[path = "expansion_evidence_unit_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "expansion_evidence_tests.rs"]
mod e2e_tests;
