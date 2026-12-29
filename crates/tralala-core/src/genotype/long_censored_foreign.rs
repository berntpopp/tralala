//! A long allele only reads ending inside it show, in a repeat its pack does not know: a telomere,
//! satellite or microsatellite clipped at the locus (translocation, chimera) is near-pure repeat
//! too, but says nothing about the locus's own repeat.

use std::collections::BTreeSet;

use super::super::single::spanned;
use super::super::{CensoredLongObs, censored_expansion_supported};
use super::{LongCensoredParams, cyclic_kmers};
use crate::automaton::{DecompScratch, decompose_slice};
use crate::catalog::{CompiledSegment, LocusSpec};
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{CalledAllele, LocusCall, LocusJob};
use crate::repeat_mut::RepeatMutReport;
use crate::seq::revcomp_bytes;

/// Units of every repeat the pack counts, in any of its classes, on either strand. A microsatellite
/// it only lists beside them (`CNBP`'s `TG`) is not the locus's repeat.
fn counted_motifs(locus: &LocusSpec) -> BTreeSet<Vec<u8>> {
    let segments = (locus.branches.iter()).flat_map(|b| b.segments.iter().zip(&b.counted_mask));
    let units = segments.filter_map(|(s, &counted)| match s {
        CompiledSegment::Repeat { units, .. } | CompiledSegment::Array { units, .. } if counted => {
            Some(units)
        }
        _ => None,
    });
    (units.flatten())
        .flat_map(|u| [u.seq.clone(), revcomp_bytes(&u.seq)])
        .collect()
}

/// Units of the locus's own repeat in a censored `tail` that goes on past it ([`own_bp`]) by more
/// than its last units: what the pack counts there, not the bases beside it (`HTT`'s `CCG`).
/// `None` when the tail is the locus's own repeat.
pub(in super::super) fn own_units(
    tail: &[u8],
    at_start: bool,
    (locus, p): (&LocusSpec, LongCensoredParams),
    scratch: &mut DecompScratch,
) -> Option<u32> {
    let own = own_bp(tail, at_start, (locus, p));
    let past = tail.len().saturating_sub(own);
    (past > 3 * p.trim_max_period_bp).then(|| {
        let kept = if at_start { 0..own } else { past..tail.len() };
        let counted = decompose_slice(locus, &tail[kept], None, true, scratch).repcn;
        let bp = u32::try_from(own).unwrap_or(u32::MAX);
        counted.min(bp.div_euclid(locus.primary_motif_len.max(1)))
    })
}

/// Bases of a censored `tail` (junction at its start if `at_start`, else at its end) that are the
/// locus's own repeat: up to where k-mers of the units its pack counts fall under
/// `trim_min_motif_kmer_share` (the prefix-sum maximum of hits less that share). All of it at a
/// locus without a pack.
fn own_bp(tail: &[u8], at_start: bool, (locus, p): (&LocusSpec, LongCensoredParams)) -> usize {
    let (share, k) = (p.trim_min_motif_kmer_share, p.foldback_kmer_bp);
    let motifs = counted_motifs(locus);
    let mut own = tail.len();
    if locus.clinical.is_some() && !motifs.is_empty() {
        let kmers = cyclic_kmers(motifs.iter().map(Vec::as_slice), k);
        let (mut sum, mut best) = (0.0_f64, 0.0_f64);
        own = 0;
        for d in 0..(tail.len() + 1).saturating_sub(k) {
            let from = if at_start { d } else { tail.len() - d - k };
            let hit = kmers.contains(&tail[from..from + k]);
            sum += if hit { 1.0 - share } else { -share };
            if sum > best {
                (best, own) = (sum, d + k);
            }
        }
    }
    own
}

/// Whether the longest allele, sized from `censored` reads only, is one the locus's own motifs do
/// not show: without the reads that leave the own repeat before passing the best-supported allele
/// (without one, the reference length), too few are left to call it, or their own repeat is too
/// short for the status ([`status_at`]).
fn is_foreign(
    call: &LocusCall,
    job: &LocusJob<'_>,
    (censored, n_span): (&[CensoredLongObs], usize),
) -> bool {
    let longest = call.alleles.iter().max_by_key(|a| a.repcn);
    if longest.is_none_or(spanned) || censored.iter().all(|c| c.own_units.is_none()) {
        return false;
    }
    let support = |a: &&CalledAllele| a.spread.map_or(0, |s| s.support);
    let norm = (call.alleles.iter().filter(|a| support(a) > 0)).max_by_key(support);
    let ref_bp = u32::try_from(job.locus.ref_len_bp()).unwrap_or(u32::MAX);
    let ref_units = ref_bp.div_euclid(job.locus.primary_motif_len.max(1));
    let past = norm.map_or(ref_units, |a| a.repcn);
    let past = past.saturating_add(super::super::PAST_CALL_UNITS);
    let own_reads = (censored.iter()).filter(|c| c.own_units.is_none_or(|u| u > past));
    let own: Vec<CensoredLongObs> = own_reads
        .map(|c| CensoredLongObs {
            min_units: c.own_units.map_or(c.min_units, |u| u.min(c.min_units)),
            ..c.clone()
        })
        .collect();
    let Some(units) = own.iter().map(|o| o.min_units).max() else {
        return true;
    };
    norm.is_some_and(|a| !censored_expansion_supported(&own, a, n_span))
        || status_at(call, job, units) != call.str_zyg
}

/// `STR_ZYG` were the alleles no read spans of only `units`: a normal allele with a foreign
/// repeat behind it is as long as an expansion.
fn status_at(call: &LocusCall, job: &LocusJob<'_>, units: u32) -> Option<String> {
    let mut alleles = call.alleles.clone();
    for a in alleles
        .iter_mut()
        .filter(|a| !spanned(a) && a.repcn > units)
    {
        a.allele_bp = units.saturating_mul(job.locus.primary_motif_len);
        (a.repcn, a.ci_lo, a.ci_hi) = (units, units, units);
    }
    let none = RepeatMutReport::default();
    job.finish_call(alleles, (0, false), none, call.read_counts)
        .str_zyg
}

/// Leaves a pack locus whose longest allele [`is_foreign`] without a status: `inconclusive`,
/// `CLASS_UNRESOLVED` and `LowSupport` at `single_read_allele_gq`.
/// ponytail: an expansion of a motif the pack lacks is not told from a chimera, so a new
/// pathogenic motif shows only by this flag until the pack lists it.
pub(in super::super) fn flag_foreign(
    call: &mut LocusCall,
    job: &LocusJob<'_>,
    reads: (&[CensoredLongObs], usize),
    p: &ShortModelParams,
) {
    if job.locus.clinical.is_none() || !is_foreign(call, job, reads) {
        return;
    }
    if !call.str_flags.iter().any(|f| f == CLASS_UNRESOLVED_FLAG) {
        call.str_flags.push(CLASS_UNRESOLVED_FLAG.to_owned());
    }
    call.low_support = true;
    call.gq = call.gq.min(p.single_read_allele_gq);
    if call.str_zyg.is_some() {
        call.str_zyg = Some("inconclusive".to_owned());
    }
}

/// `STR_FLAGS` value of an allele whose class no read tells.
const CLASS_UNRESOLVED_FLAG: &str = "CLASS_UNRESOLVED";
