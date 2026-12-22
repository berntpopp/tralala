//! A long allele only reads ending inside it show, in a repeat its pack does not know: a telomere,
//! satellite or microsatellite clipped at the locus (translocation, chimera) is near-pure repeat
//! too, but says nothing about the locus's own repeat.

use std::collections::BTreeSet;

use super::super::{CensoredLongObs, censored_expansion_supported};
use super::{LongCensoredParams, cyclic_kmers};
use crate::catalog::{CompiledSegment, LocusSpec};
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{CalledAllele, LocusCall, LocusJob};
use crate::num::{f64_to_u32_clamped, u32_to_f64};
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

/// Bases of a censored `tail` (junction at its start if `at_start`, else at its end) that are the
/// locus's own repeat: up to where k-mers of the units its pack counts fall under
/// `trim_min_motif_kmer_share` (the prefix-sum maximum of hits less that share). All of it at a
/// locus without a pack.
pub(in super::super) fn own_bp(
    tail: &[u8],
    at_start: bool,
    (locus, p): (&LocusSpec, LongCensoredParams),
) -> u32 {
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
    u32::try_from(own).unwrap_or(u32::MAX)
}

/// Whether the tail `c` goes on past the locus's own repeat by more than its last units.
fn leaves_own_repeat(c: &CensoredLongObs, p: LongCensoredParams) -> bool {
    let slack = u32::try_from(3 * p.trim_max_period_bp).unwrap_or(u32::MAX);
    c.own_bp.saturating_add(slack) < c.tail_bp
}

/// `c` with the units of its own repeat only.
fn own_part(c: &CensoredLongObs, p: LongCensoredParams) -> CensoredLongObs {
    let mut c = c.clone();
    if leaves_own_repeat(&c, p) {
        let share = u32_to_f64(c.own_bp) / u32_to_f64(c.tail_bp.max(1));
        c.min_units = f64_to_u32_clamped((u32_to_f64(c.min_units) * share).round());
        c.tail_bp = c.own_bp;
    }
    c
}

/// Whether the longest allele, sized from `censored` reads only, is one the locus's own motifs do
/// not show: without the reads that leave the own repeat before passing the best-supported allele
/// (without one, the reference length), too few are left to call it.
fn is_foreign(
    call: &LocusCall,
    job: &LocusJob<'_>,
    (censored, n_span): (&[CensoredLongObs], usize),
    p: LongCensoredParams,
) -> bool {
    let longest = call.alleles.iter().max_by_key(|a| a.repcn);
    if longest.is_none_or(super::super::single::spanned)
        || !censored.iter().any(|c| leaves_own_repeat(c, p))
    {
        return false;
    }
    let support = |a: &&CalledAllele| a.spread.map_or(0, |s| s.support);
    let norm = (call.alleles.iter().filter(|a| support(a) > 0)).max_by_key(support);
    let ref_units =
        (job.locus.ref_len_bp()).div_euclid(u64::from(job.locus.primary_motif_len.max(1)));
    let normal = norm.map_or_else(|| u32::try_from(ref_units).unwrap_or(u32::MAX), |a| a.repcn);
    let past = normal.saturating_add(super::super::PAST_CALL_UNITS);
    let own: Vec<CensoredLongObs> = (censored.iter())
        .map(|c| own_part(c, p))
        .zip(censored)
        .filter(|(o, c)| !leaves_own_repeat(c, p) || o.min_units > past)
        .map(|(o, _)| o)
        .collect();
    norm.map_or(own.is_empty(), |a| {
        !censored_expansion_supported(&own, a, n_span)
    })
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
    if job.locus.clinical.is_none() || !is_foreign(call, job, reads, p.long_censored) {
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
