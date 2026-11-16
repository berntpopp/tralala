//! Whether a heterozygous long-read phase split is two supported alleles: a support floor and,
//! for a small minority (PCR length bias), a distinct and clean allele, not a stutter tail or
//! scattered chimeras.

use crate::genotype::long_phase::{PhaseAssignment, SpanningLongObs, tech_unit_sd};
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{AssayMode, TechMode};
use crate::num::{f64_to_u32_clamped, u32_to_f64, usize_to_f64};

/// Germline allele support floor: `long_min_allele_fraction` (amplicon:
/// `long_min_allele_fraction_amplicon`) of spanning reads, at least `long_min_allele_reads` and at
/// most `long_min_allele_reads_cap` so deep targeted data keeps small clusters (design §4.6.2).
fn min_allele_support(n_spanning: usize, assay: AssayMode, p: &ShortModelParams) -> usize {
    let frac = if matches!(assay, AssayMode::Amplicon) {
        p.long_min_allele_fraction_amplicon
    } else {
        p.long_min_allele_fraction
    };
    let need = f64_to_u32_clamped((frac * usize_to_f64(n_spanning)).ceil());
    let need = need
        .max(p.long_min_allele_reads)
        .min(p.long_min_allele_reads_cap);
    usize::try_from(need).unwrap_or(usize::MAX)
}

/// A minority under `long_small_allele_max_fraction` of the reads (PCR length bias) is an allele
/// only when distinct and clean: its median at least `long_small_allele_min_sep_units` from the
/// major's (not a stutter tail) and `long_small_allele_clean_share` of its reads within
/// `long_small_allele_window_sds` tech sds (at least 1 unit) of it (not scattered chimeras).
fn small_allele_is_distinct(
    minor: &[&SpanningLongObs],
    major: &[&SpanningLongObs],
    n_spanning: usize,
    (tech, p): (TechMode, &ShortModelParams),
) -> bool {
    if usize_to_f64(minor.len()) >= p.long_small_allele_max_fraction * usize_to_f64(n_spanning) {
        return true;
    }
    let median = |c: &[&SpanningLongObs]| {
        let mut u: Vec<u32> = c.iter().map(|o| o.decomp.repcn).collect();
        u.sort_unstable();
        u.get(u.len() >> 1).copied().unwrap_or(0)
    };
    let (m_minor, m_major) = (median(minor), median(major));
    let half = (p.long_small_allele_window_sds * tech_unit_sd(u32_to_f64(m_minor), tech)).max(1.0);
    let clean = minor
        .iter()
        .filter(|o| u32_to_f64(o.decomp.repcn.abs_diff(m_minor)) <= half)
        .count();
    m_minor.abs_diff(m_major) >= p.long_small_allele_min_sep_units
        && usize_to_f64(clean) >= p.long_small_allele_clean_share * usize_to_f64(minor.len())
}

type ReadCluster<'a> = Vec<&'a SpanningLongObs>;

/// The phase's two read clusters when it is heterozygous and both are supported alleles; clusters
/// under the floor or failing [`small_allele_is_distinct`] fold into the all-reads path.
pub(super) fn supported_split<'a>(
    spanning: &'a [SpanningLongObs],
    phase: &PhaseAssignment,
    (tech, assay, p): (TechMode, AssayMode, &ShortModelParams),
) -> Option<(ReadCluster<'a>, ReadCluster<'a>)> {
    if !phase.is_heterozygous {
        return None;
    }
    let (mut c0, mut c1): (ReadCluster<'a>, ReadCluster<'a>) = (Vec::new(), Vec::new());
    for (o, &r0) in spanning.iter().zip(&phase.resp_h0) {
        if r0 >= 0.5 {
            c0.push(o);
        } else {
            c1.push(o);
        }
    }
    let (minor, major) = if c0.len() <= c1.len() {
        (&c0, &c1)
    } else {
        (&c1, &c0)
    };
    let ok = minor.len() >= min_allele_support(spanning.len(), assay, p)
        && small_allele_is_distinct(minor, major, spanning.len(), (tech, p));
    ok.then_some((c0, c1))
}
