//! A single spanning long read may call an expanded allele, flagged `FILTER=LowSupport`,
//! `STR_FLAGS=SINGLE_READ_ALLELE` and, at pack loci, `STR_ZYG=inconclusive` (maintainer
//! decision: C9ORF72 ND11494 has 1 of 16 reads spanning 4747 bp).

use super::call_spanning_cluster;
use crate::automaton::DecompScratch;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::long_phase::{PhaseAssignment, SpanningLongObs};
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{CalledAllele, LocusCall, LocusJob};
use crate::num::{u32_to_f64, usize_to_f64};

/// `STR_FLAGS` value of a call with a single-read allele.
const SINGLE_READ_FLAG: &str = "SINGLE_READ_ALLELE";

/// Homozygous `a_norm`, unless exactly one spanning read is at least
/// `single_read_allele_min_ratio` times `a_norm` and `single_read_allele_min_bp` long (always
/// required) and, at a locus with clinical bands, also `pathogenic` by them. Spanning reads are
/// already clean repeat (`is_repeat_like`, enforced for >= 30 bp; the bp floor validates >= 30).
/// That read then calls the second allele, the others recall the normal one, at GQ
/// `single_read_allele_gq` (see [`flag_single_read_allele`]).
pub(super) fn homozygous_or_single_read(
    job: &LocusJob<'_>,
    spanning: &[SpanningLongObs],
    a_norm: CalledAllele,
    profile: &SampleProfile,
    phase: PhaseAssignment,
) -> (Vec<CalledAllele>, u32, PhaseAssignment) {
    let p = &profile.short_model;
    let min_len = (u32_to_f64(a_norm.allele_bp) * p.single_read_allele_min_ratio)
        .max(u32_to_f64(p.single_read_allele_min_bp));
    let is_long = |o: &SpanningLongObs| usize_to_f64(o.repeat_seq.len()) >= min_len;
    let mut long = spanning.iter().filter(|o| is_long(o));
    let (Some(one), None) = (long.next(), long.next()) else {
        return (vec![a_norm; job.ploidy], phase.gq, phase);
    };
    let mut scratch = DecompScratch::new();
    let a_exp = call_spanning_cluster(&[one], job.locus, profile, &mut scratch);
    if !is_pathogenic_if_banded(job, &a_exp) {
        return (vec![a_norm; job.ploidy], phase.gq, phase);
    }
    let rest: Vec<&SpanningLongObs> = spanning.iter().filter(|o| !is_long(o)).collect();
    let mut out = vec![
        call_spanning_cluster(&rest, job.locus, profile, &mut scratch),
        a_exp,
    ];
    if job.ploidy == 3 {
        out.push(out[0].clone());
    }
    (out, phase.gq.min(p.single_read_allele_gq), phase)
}

/// With clinical bands the allele must also be `pathogenic`; with none, nothing more is needed.
fn is_pathogenic_if_banded(job: &LocusJob<'_>, a: &CalledAllele) -> bool {
    let Some(c) = job.locus.clinical.as_ref() else {
        return true;
    };
    if c.bands.is_empty() && c.classes.iter().all(|k| k.bands.is_empty()) {
        return true;
    }
    let (band, _) = c.allele_band(&a.branch_id, a.class_resolved, a.repcn, (a.ci_lo, a.ci_hi));
    band.as_deref() == Some("pathogenic")
}

/// Flags a call holding an allele of at most `long_min_allele_reads` spanning reads next to a
/// better-supported one (from [`homozygous_or_single_read`] or a few-read phase cluster):
/// `LowSupport`, `SINGLE_READ_ALLELE` (also for two or more reads), GQ capped at
/// `single_read_allele_gq`, and a pack `STR_ZYG` of `inconclusive` (the size stands, the status
/// does not rest on so few reads). Not when `censored_confirmed` and
/// `single_read_censored_confirms`: reads ending inside the expansion prove it exists.
pub(super) fn flag_single_read_allele(
    call: &mut LocusCall,
    censored_confirmed: bool,
    p: &ShortModelParams,
) {
    if censored_confirmed && p.single_read_censored_confirms {
        return;
    }
    let k = p.long_min_allele_reads;
    let support = |a: &CalledAllele| a.spread.map_or(0, |s| s.support);
    let low = call.alleles.iter().any(|a| (1..=k).contains(&support(a)));
    if !low || !call.alleles.iter().any(|a| support(a) > k) {
        return;
    }
    call.low_support = true;
    call.str_flags.push(SINGLE_READ_FLAG.to_owned());
    call.gq = call.gq.min(p.single_read_allele_gq);
    if call.str_zyg.is_some() {
        call.str_zyg = Some("inconclusive".to_owned());
    }
}

/// Censored reads ending well past the best-supported allele confirm an expansion
/// ([`super::censored_expansion_supported`] against that allele).
pub(super) fn censored_confirms(
    alleles: &[CalledAllele],
    censored: &[super::CensoredLongObs],
    n_span: usize,
) -> bool {
    let support = |a: &CalledAllele| a.spread.map_or(0, |sp| sp.support);
    let longest = alleles.iter().map(|a| a.repcn).max().unwrap_or(0);
    // Only the expansion past the normal allele: censored reads say nothing about a shorter one.
    (alleles.iter().max_by_key(|a| support(a))).is_some_and(|norm| {
        longest > norm.repcn && super::censored_expansion_supported(censored, norm, n_span)
    })
}

/// `STR_FLAGS` value of a call whose longest allele no read spans: its size comes from read ends
/// inside the repeat, so `REPCN` is a lower bound (>=, the longest observed in-repeat tail; sim
/// ONT C9: up to half low where reads stall) and the upper end of `REPCI` an extrapolation.
pub(crate) const LOWER_BOUND_SIZE_FLAG: &str = "LOWER_BOUND_SIZE";

/// Flags [`LOWER_BOUND_SIZE_FLAG`] when the longest allele was sized from censored reads only
/// (no spread), haploid and homozygous rescues included (review ws-13 #5).
pub(super) fn flag_censored_size(call: &mut LocusCall) {
    let Some(longest) = call.alleles.iter().max_by_key(|a| a.repcn) else {
        return;
    };
    // A censored-sized allele has no sequence, even with a few short spanners in its spread.
    let spanned =
        |a: &CalledAllele| a.alt_seq.is_some() && a.spread.is_some_and(|sp| sp.support > 0);
    if call.read_counts.censored_long > 0 && !spanned(longest) {
        call.str_flags.push(LOWER_BOUND_SIZE_FLAG.to_owned());
    }
}
