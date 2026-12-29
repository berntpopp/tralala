//! A single spanning long read may call an expanded allele, flagged `FILTER=LowSupport`,
//! `STR_FLAGS=SINGLE_READ_ALLELE` and, at pack loci, `STR_ZYG=inconclusive` (maintainer
//! decision: C9ORF72 ND11494 has 1 of 16 reads spanning 4747 bp).

use super::call_spanning_cluster;
use crate::automaton::DecompScratch;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::long_phase::{PhaseAssignment, SpanningLongObs};
use crate::genotype::params::ShortModelParams;
use crate::genotype::read_evidence::{ReadEvidence, censored_allele, finish, nearest_allele};
use crate::genotype::types::{CalledAllele, LocusCall, LocusJob, UnitSpread};
use crate::num::{u32_to_f64, usize_to_f64};

/// `STR_FLAGS` value of a call with a single-read allele.
const SINGLE_READ_FLAG: &str = "SINGLE_READ_ALLELE";

/// The long-read decomposition workspace under `profile`'s `long_consensus` gate, with the
/// locus's reference tract as the template of a consensus's edge partial units (#96).
pub(super) fn long_scratch(profile: &SampleProfile, job: &LocusJob<'_>) -> DecompScratch {
    let ctx = job.ref_ctx;
    let tract = ctx
        .ref_bases
        .get(usize::from(ctx.has_pad_base)..)
        .unwrap_or(&[]);
    DecompScratch::for_long_reads(profile.short_model.long_consensus).with_edge_template(tract)
}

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
    if spanning.len() < 2 {
        return (vec![a_norm; job.ploidy], phase.gq, phase);
    }
    let p = &profile.short_model;
    let min_len = (u32_to_f64(a_norm.allele_bp) * p.single_read_allele_min_ratio)
        .max(u32_to_f64(p.single_read_allele_min_bp));
    let is_long = |o: &SpanningLongObs| usize_to_f64(o.repeat_seq.len()) >= min_len;
    let mut long = spanning.iter().filter(|o| is_long(o));
    let (Some(one), None) = (long.next(), long.next()) else {
        return (vec![a_norm; job.ploidy], phase.gq, phase);
    };
    let mut scratch = long_scratch(profile, job);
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

/// Flags a call holding an allele of at most `long_min_allele_reads` spanning reads, or of fewer
/// than the support `floor`, next to a better-supported one (from [`homozygous_or_single_read`],
/// a few-read phase cluster or [`super::second_allele::haplotagged_split`]):
/// `LowSupport`, `SINGLE_READ_ALLELE` (also for two or more reads), GQ capped at
/// `single_read_allele_gq`, and a pack `STR_ZYG` of `inconclusive` (the size stands, the status
/// does not rest on so few reads). Not when `censored_confirmed` and
/// `single_read_censored_confirms`: reads ending inside the expansion prove it exists.
pub(super) fn flag_single_read_allele(
    call: &mut LocusCall,
    (censored_confirmed, floor): (bool, usize),
    p: &ShortModelParams,
) {
    if censored_confirmed && p.single_read_censored_confirms {
        return;
    }
    let floor = u32::try_from(floor).unwrap_or(u32::MAX);
    let k = p.long_min_allele_reads.max(floor.saturating_sub(1));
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
    if call.read_counts.censored_long > 0 && !spanned(longest) {
        call.str_flags.push(LOWER_BOUND_SIZE_FLAG.to_owned());
    }
}

/// A censored-sized allele has no sequence, even with a few short spanners in its spread; a
/// Kaplan-Meier-sized one (#80) is an estimate from spanning reads.
pub(super) fn spanned(a: &CalledAllele) -> bool {
    a.km_sized || (a.alt_seq.is_some() && a.spread.is_some_and(|sp| sp.support > 0))
}

/// The reads' evidence when enabled. A spanning read goes to the allele its heterozygous phase
/// cluster (`resp_h0 >= 0.5`) was called as, found by that cluster's exact read spread; when
/// there is no such allele (no het phase, or the cluster yielded to a censored expansion) to
/// the allele whose read spread holds it ([`nearest_allele`]). A censored read goes to the
/// shortest allele reaching it ([`censored_allele`]).
pub(super) fn with_evidence(
    mut call: LocusCall,
    (spanning, censored, phase): Spanned<'_>,
    profile: &SampleProfile,
) -> LocusCall {
    let p = &profile.short_model;
    if !p.read_evidence.enabled {
        return call;
    }
    let (alleles, q) = (&call.alleles, &p.read_evidence);
    let by_phase = phase_alleles(spanning, phase, alleles);
    let span = spanning.iter().enumerate().filter_map(|(i, o)| {
        let ph = by_phase.as_ref().and_then(|(c, m)| m[usize::from(!c[i])]);
        let e = o.ev.clone()?;
        let allele = ph.or_else(|| nearest_allele(alleles, e.units));
        Some(ReadEvidence { allele, ..e })
    });
    let cens = (censored.iter().filter_map(|c| c.ev.clone())).map(|e| ReadEvidence {
        allele: censored_allele(alleles, e.units, q),
        ..e
    });
    call.read_evidence = Some(finish(span.chain(cens).collect(), q));
    call
}

/// Spanning reads, censored reads and the diploid phase of a long-read call.
type Spanned<'a> = (
    &'a [SpanningLongObs],
    &'a [super::CensoredLongObs],
    Option<&'a PhaseAssignment>,
);

/// Per read whether it is in phase cluster 0, and the allele each cluster was called as (the
/// one whose read spread is that cluster's); `None` without a heterozygous phase.
fn phase_alleles(
    spanning: &[SpanningLongObs],
    phase: Option<&PhaseAssignment>,
    alleles: &[CalledAllele],
) -> Option<(Vec<bool>, [Option<u32>; 2])> {
    let ph = phase.filter(|ph| ph.is_heterozygous && ph.resp_h0.len() == spanning.len())?;
    let in_c0: Vec<bool> = ph.resp_h0.iter().map(|&r| r >= 0.5).collect();
    let spread_of = |want: bool| {
        let mut u: Vec<u32> = (spanning.iter().zip(&in_c0))
            .filter(|&(_, &c)| c == want)
            .map(|(o, _)| o.decomp.repcn)
            .collect();
        u.sort_unstable();
        UnitSpread::from_sorted(&u)
    };
    let mut free: Vec<Option<UnitSpread>> = alleles.iter().map(|a| a.spread).collect();
    // Each allele is one cluster's: two clusters of one spread (a het in sequence only) are two.
    let map = [true, false].map(|want| {
        let spread = spread_of(want)?;
        let i = free.iter().position(|s| *s == Some(spread))?;
        free[i] = None;
        u32::try_from(i).ok()
    });
    Some((in_c0, map))
}
