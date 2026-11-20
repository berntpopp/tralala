//! Opt-in per-read evidence for the `JSON` report (`"read_evidence"`, ws-22a): what each read
//! showed the caller, for read pileups and per-read size plots. No read names or bases.

use std::cmp::Reverse;
use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::automaton::DecompositionResult;
use crate::automaton::UnitSpanRecord;
use crate::automaton::decomposer::{DecompScratch, decompose_spans_for_branch};
use crate::catalog::LocusSpec;
use crate::degenerate::unit_fits_class;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::expansion_evidence::tract_molecules;
use crate::genotype::fragment::{AnchoredIrrFrag, ClassifiedFragments};
use crate::genotype::fragment_anchor::{FlankRepeatMemo, ReadAnchorHit, locate_read_anchors_memo};
use crate::genotype::short::AllocatedIrrEvidence;
use crate::genotype::types::{AssayMode, CalledAllele, LocusCall, LocusJob, RawReadRecord};
use crate::num::{f64_to_u32_clamped, stride_keep, usize_to_f64};
use crate::seq::{canonical_motif, revcomp_bytes};

/// The `"read_evidence"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ReadEvidenceParams {
    /// Attach per-read evidence to each call (`false`; `tralala call --read-evidence`).
    pub enabled: bool,
    /// Reads kept per locus, allele and kind, evenly spaced over the sorted order (`64`; `0`
    /// keeps all).
    pub max_per_kind: usize,
    /// Flank bp reported per side at most (`60`).
    pub max_flank_bp: u32,
    /// A censored read's units are a lower bound: it joins the shortest allele whose `CI` upper
    /// end reaches its units less `max(censored_slack_units, censored_slack_frac x units)`
    /// (`2`; read-end noise on short tails), else the longest allele.
    pub censored_slack_units: f64,
    /// That slack as a share of the read's units (`0.05`; noise grows with the tail).
    pub censored_slack_frac: f64,
}

impl ReadEvidenceParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        enabled: false,
        max_per_kind: 64,
        max_flank_bp: 60,
        censored_slack_units: 2.0,
        censored_slack_frac: 0.05,
    };
}

impl Default for ReadEvidenceParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// How a read relates to the repeat.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum EvidenceKind {
    /// Both flanks anchored (short-read enclosing, long-read spanning).
    Spanning,
    /// A long read anchored on one flank ending inside the repeat (censored).
    InRepeat,
    /// A short read anchored on one flank ending inside the repeat (flanking partial).
    Flanking,
    /// An in-repeat read with no flank (anchored `IRR`).
    Irr,
}

/// Read strand.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum Strand {
    /// Forward.
    #[serde(rename = "+")]
    Forward,
    /// Reverse.
    #[serde(rename = "-")]
    Reverse,
}

/// One read as the caller saw it.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub struct ReadEvidence {
    /// Read class.
    pub kind: EvidenceKind,
    /// Index into the call's `alleles` the caller assigned the read to, if it assigns one.
    pub allele: Option<u32>,
    /// Repeat units the caller measured (a lower bound for `in_repeat` and `flanking`).
    pub units: u32,
    /// Left flank bp in the read (capped at `max_flank_bp`).
    pub flank_l: u32,
    /// Right flank bp in the read (capped at `max_flank_bp`).
    pub flank_r: u32,
    /// Read strand.
    pub strand: Strand,
    /// Run-length `(motif index, bp)` of the tract in reference orientation; `-1`: no motif.
    pub segs: Vec<(i32, u32)>,
}

/// Evidence of `hit`'s tract `seq_plus[beg..end]` that the caller decomposed as `dec` (with its
/// unit `spans` when it kept them) and measured as `units`, with the flanks of `sides` (left,
/// right); `None` unless enabled.
pub(crate) fn of_tract(
    (kind, units, dec, spans): (EvidenceKind, u32, &DecompositionResult, &[UnitSpanRecord]),
    (hit, (beg, end), sides): (&ReadAnchorHit, (usize, usize), (bool, bool)),
    locus: &LocusSpec,
    p: &ReadEvidenceParams,
    scratch: &mut DecompScratch,
) -> Option<ReadEvidence> {
    if !p.enabled {
        return None;
    }
    let tract = hit.seq_plus.get(beg..end)?;
    let quals = hit
        .qual_plus
        .get(beg..end)
        .filter(|q| q.len() == tract.len());
    let partial = kind != EvidenceKind::Spanning;
    let segs = tract_segs(locus, (dec, spans), (tract, quals), partial, scratch);
    let flank_l = if sides.0 { beg } else { 0 };
    let flank_r = if sides.1 { hit.seq_plus.len() - end } else { 0 };
    Some(read_evidence(
        (kind, units),
        (flank_l, flank_r),
        hit.reverse,
        segs,
        p,
    ))
}

/// Evidence of one read: `(kind, units)`, `(flank_l, flank_r)` bp, `reverse`, `segs`.
fn read_evidence(
    (kind, units): (EvidenceKind, u32),
    (flank_l, flank_r): (usize, usize),
    reverse: bool,
    segs: Vec<(i32, u32)>,
    p: &ReadEvidenceParams,
) -> ReadEvidence {
    let cap = |bp: usize| u32::try_from(bp).unwrap_or(u32::MAX).min(p.max_flank_bp);
    ReadEvidence {
        kind,
        allele: None,
        units,
        flank_l: cap(flank_l),
        flank_r: cap(flank_r),
        strand: if reverse {
            Strand::Reverse
        } else {
            Strand::Forward
        },
        segs,
    }
}

/// Segments of `tract` from the caller's decomposition `dec`: its kept unit `spans`, else its
/// branch re-run for them. A dynamic motif switch or a failed re-run is one `-1` segment.
fn tract_segs(
    locus: &LocusSpec,
    (dec, kept): (&DecompositionResult, &[UnitSpanRecord]),
    (tract, quals): (&[u8], Option<&[u8]>),
    is_partial: bool,
    scratch: &mut DecompScratch,
) -> Vec<(i32, u32)> {
    let len = u32::try_from(tract.len()).unwrap_or(u32::MAX);
    let mut rerun = || {
        decompose_spans_for_branch((locus, dec.branch_idx), (tract, quals), is_partial, scratch)
            .map(|(d, s)| (d.unit_chain, s))
    };
    let usable = !kept.is_empty() && kept.len() == dec.unit_chain.len();
    let pair = if usable {
        Some((dec.unit_chain.clone(), kept.to_vec()))
    } else {
        rerun()
    };
    let Some((chain, spans)) = pair else {
        return vec![(-1, len)];
    };
    let mut out = Vec::new();
    let mut at = 0_u32;
    for (&m, s) in chain.iter().zip(&spans) {
        let (beg, end) = (s.start_byte.min(len), s.end_byte.min(len));
        push_run(&mut out, -1, beg.saturating_sub(at));
        push_run(&mut out, i32::from(m), end.saturating_sub(beg.max(at)));
        at = at.max(end);
    }
    push_run(&mut out, -1, len.saturating_sub(at));
    if locus.orientation_flip {
        out.reverse();
    }
    out
}

fn push_run(out: &mut Vec<(i32, u32)>, label: i32, bp: u32) {
    match out.last_mut() {
        _ if bp == 0 => {}
        Some(last) if last.0 == label => last.1 += bp,
        _ => out.push((label, bp)),
    }
}

/// Sorted by `(allele, kind, units)` then the whole record, at most `max_per_kind` per allele
/// and kind (a minor expanded allele keeps its few reads), evenly spaced (never random).
pub(crate) fn finish(mut ev: Vec<ReadEvidence>, p: &ReadEvidenceParams) -> Vec<ReadEvidence> {
    ev.sort_by(|a, b| {
        (a.allele, a.kind, a.units)
            .cmp(&(b.allele, b.kind, b.units))
            .then_with(|| a.cmp(b))
    });
    let mut totals: BTreeMap<(Option<u32>, EvidenceKind), usize> = BTreeMap::new();
    for e in &ev {
        *totals.entry((e.allele, e.kind)).or_default() += 1;
    }
    let mut seen: BTreeMap<(Option<u32>, EvidenceKind), usize> = BTreeMap::new();
    ev.retain(|e| {
        let i = seen.entry((e.allele, e.kind)).or_default();
        let keep = stride_keep(
            *i,
            totals.get(&(e.allele, e.kind)).copied().unwrap_or(0),
            p.max_per_kind,
        );
        *i += 1;
        keep
    });
    ev
}

/// The per-tract evidence of a locus genotyped per tract (`compound_split`), its motif labels
/// mapped to the parent's `motifs` (`-1` when absent), no allele (tract alleles are not the
/// merged call's); `None` when no tract collected any.
pub(crate) fn merge_tracts(
    tracts: &[LocusCall],
    motifs: &[Vec<u8>],
    p: &ReadEvidenceParams,
) -> Option<Vec<ReadEvidence>> {
    let mut any = false;
    let mut out = Vec::new();
    for t in tracts {
        let Some(ev) = &t.read_evidence else {
            continue;
        };
        any = true;
        let label = |m: i32| {
            let seq = usize::try_from(m).ok().and_then(|i| t.motifs_ref.get(i));
            let idx = seq.and_then(|s| motifs.iter().position(|x| x == s));
            idx.and_then(|i| i32::try_from(i).ok()).unwrap_or(-1)
        };
        out.extend(ev.iter().map(|e| ReadEvidence {
            allele: None,
            segs: e.segs.iter().map(|&(m, bp)| (label(m), bp)).collect(),
            ..e.clone()
        }));
    }
    any.then(|| finish(out, p))
}

/// Short-read evidence on `call` when enabled: enclosing, flanking partial and anchored `IRR`
/// reads, none assigned to an allele (the short model genotypes counts), the capture tract
/// molecules ([`tract_evidence`]), and the pooled pairs the call took ([`pool_evidence`]).
pub(crate) fn short(
    call: &mut LocusCall,
    (frags, alloc, job): (&ClassifiedFragments, &AllocatedIrrEvidence, &LocusJob<'_>),
    profile: &SampleProfile,
) {
    let p = &profile.short_model.read_evidence;
    if !p.enabled {
        return;
    }
    let enc = frags.enclosing.iter().filter_map(|e| e.ev.clone());
    let part = frags.flanking_partials.iter().filter_map(|f| f.ev.clone());
    let irr = (frags.anchored_irrs.iter()).map(|a| irr_evidence(a, job.locus, p));
    let tract = tract_evidence(frags, job, profile);
    call.read_evidence = Some(finish(enc.chain(part).chain(irr).chain(tract).collect(), p));
    call.pool_evidence = pool_evidence(alloc, profile);
}

/// Index into `motifs` of the motif with `seq`'s canonical form, else `-1`.
fn motif_label(motifs: &[Vec<u8>], seq: &[u8]) -> i32 {
    let want = canonical_motif(seq);
    let idx = motifs.iter().position(|m| canonical_motif(m) == want);
    idx.and_then(|i| i32::try_from(i).ok()).unwrap_or(-1)
}

/// Index into `motifs` of a motif the IUPAC `class` covers (any rotation or strand; a motif's
/// one degenerate position read as each base), else `-1`.
fn class_label(motifs: &[Vec<u8>], class: &[u8]) -> i32 {
    let fits = |m: &Vec<u8>| {
        (b"ACGT".iter()).any(|&x| {
            let concrete: Vec<u8> = (m.iter())
                .map(|&b| if b"ACGT".contains(&b) { b } else { x })
                .collect();
            unit_fits_class(class, &concrete)
        })
    };
    let idx = motifs.iter().position(fits);
    idx.and_then(|i| i32::try_from(i).ok()).unwrap_or(-1)
}

/// An anchored `IRR` mate: its repeat bp (`purity x length`) of its own motif, the strand on
/// which its bases read the locus motif.
fn irr_evidence(a: &AnchoredIrrFrag, locus: &LocusSpec, p: &ReadEvidenceParams) -> ReadEvidence {
    let motifs = &locus.motifs_ref_oriented;
    let label = motif_label(motifs, &a.canonical_motif);
    let count = |m: &[u8]| {
        a.irr_seq
            .windows(m.len().max(1))
            .filter(|w| *w == m)
            .count()
    };
    let motif = usize::try_from(label).ok().and_then(|i| motifs.get(i));
    let reverse = motif.is_some_and(|m| count(&revcomp_bytes(m)) > count(m));
    let unit = u32::try_from(a.canonical_motif.len()).unwrap_or(u32::MAX);
    let units = a.irr_repeat_bp.checked_div(unit).unwrap_or(0);
    let segs = vec![(label, a.irr_repeat_bp)];
    read_evidence((EvidenceKind::Irr, units), (0, 0), reverse, segs, p)
}

/// Capture: the `EXPANSION_EVIDENCE` tract molecules ([`tract_molecules`]) that no flank anchors
/// and that are no anchored `IRR`'s in-repeat mate, as `irr` reads of their tract units.
// ponytail: an anchored one is taken to be among the spanning or flanking reads already (the
// same classifier saw it), not matched read by read; match on a molecule key if one is missed.
fn tract_evidence(
    frags: &ClassifiedFragments,
    job: &LocusJob<'_>,
    profile: &SampleProfile,
) -> Vec<ReadEvidence> {
    let model = &profile.short_model;
    let mols = (profile.assay == AssayMode::Capture)
        .then(|| tract_molecules(job, model))
        .flatten()
        .unwrap_or_default();
    let memo = FlankRepeatMemo::default();
    let unanchored = |r: &RawReadRecord| {
        let hit = locate_read_anchors_memo(r, job.ref_ctx, (job.locus, model, &memo, None));
        let mate = frags.anchored_irrs.iter().any(|a| a.irr_seq == r.seq);
        hit.left_end.is_none() && hit.right_start.is_none() && !mate
    };
    (mols.into_iter().filter(|m| unanchored(m.0)))
        .map(|(r, units, class)| {
            let units = u32::try_from(units).unwrap_or(u32::MAX);
            let bp = units.saturating_mul(u32::try_from(class.len()).unwrap_or(0));
            let segs = vec![(class_label(&job.locus.motifs_ref_oriented, &class), bp)];
            let p = &model.read_evidence;
            read_evidence((EvidenceKind::Irr, units), (0, 0), r.is_reverse(), segs, p)
        })
        .collect()
}

/// The pooled pure pairs a call took (ws-14 `POOL_ONLY`; pooled pairs keep only their counts).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PoolEvidence {
    /// Pairs of `motif` the pool allocated to the locus.
    pub pairs: u32,
    /// Their canonical motif (pool label); the one with most pairs when there are several.
    pub motif: String,
    /// Units of `motif` in a pure read of the sample's mean read length: each pair's mates lie
    /// within the tract, so it is at least this long (the bound an in-repeat read gives).
    pub min_units: u32,
}

/// [`PoolEvidence`] of `alloc`; `None` without pooled pairs.
fn pool_evidence(alloc: &AllocatedIrrEvidence, profile: &SampleProfile) -> Option<PoolEvidence> {
    let (motif, &pairs) = (alloc.extra_counts.iter())
        .filter(|e| *e.1 > 0)
        .max_by_key(|e| (*e.1, Reverse(e.0)))?;
    let unit = usize_to_f64(motif.len().max(1));
    let min_units = f64_to_u32_clamped((profile.mean_read_len / unit).floor());
    Some(PoolEvidence {
        pairs,
        motif: String::from_utf8_lossy(motif).into_owned(),
        min_units,
    })
}

/// Index of the allele whose read spread holds `units`, else of the nearest `REPCN`.
pub(crate) fn nearest_allele(alleles: &[CalledAllele], units: u32) -> Option<u32> {
    let outside = |a: &CalledAllele| !a.spread.is_some_and(|s| s.min <= units && units <= s.max);
    (alleles.iter().enumerate())
        .min_by_key(|(_, a)| (outside(a), a.repcn.abs_diff(units)))
        .and_then(|(i, _)| u32::try_from(i).ok())
}

/// Allele of a censored read of `units` (a lower bound): the shortest whose `ci_hi` reaches
/// `units` less the slack ([`ReadEvidenceParams::censored_slack_units`]), else the longest.
pub(crate) fn censored_allele(
    alleles: &[CalledAllele],
    units: u32,
    p: &ReadEvidenceParams,
) -> Option<u32> {
    let u = f64::from(units);
    let floor = u - p.censored_slack_units.max(p.censored_slack_frac * u);
    let reaches = |a: &&CalledAllele| f64::from(a.ci_hi.max(a.repcn)) >= floor;
    let pick = (alleles.iter().filter(reaches).min_by_key(|a| a.repcn))
        .or_else(|| alleles.iter().max_by_key(|a| a.repcn))?;
    // First index of that size: a homozygote's reads go to allele 0.
    let i = alleles.iter().position(|a| a.repcn == pick.repcn)?;
    u32::try_from(i).ok()
}

#[cfg(test)]
#[path = "read_evidence_tests.rs"]
mod tests;
