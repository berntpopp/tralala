//! Whether a heterozygous long-read phase split is two supported alleles: a support floor and,
//! for a small minority (PCR length bias), a distinct allele, not a stutter tail or duplicate
//! chimeras.

use std::collections::BTreeMap;

use super::second_allele::haplotagged_split;
use crate::genotype::long_phase::{PhaseAssignment, SpanningLongObs};
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{AssayMode, TechMode};
use crate::num::{f64_to_u32_clamped, u32_to_f64, usize_to_f64};

/// Germline allele support floor: `long_min_allele_fraction` (amplicon:
/// `long_min_allele_fraction_amplicon`) of spanning reads, at least `long_min_allele_reads` and at
/// most `long_min_allele_reads_cap` so deep targeted data keeps small clusters (design §4.6.2).
pub(super) fn min_allele_support(
    n_spanning: usize,
    assay: AssayMode,
    p: &ShortModelParams,
) -> usize {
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

/// A minority under `long_small_allele_max_fraction` of the reads, or of at most
/// `long_min_allele_reads` reads, is an allele only when distinct: its median at least
/// `long_small_allele_min_sep_units` from the major's and all of it on one side (not a stutter
/// tail); a broad one-sided minority is a mosaic for the somatic path. A few-read minority must
/// also pass the single-read length test (`single_read_allele_min_ratio` times the major allele,
/// `single_read_allele_min_bp`) or be at most the major allele over that ratio. On an amplicon,
/// up to `long_amplicon_dup_max_reads` reads of one exact length under
/// `long_amplicon_dup_max_fraction` of the reads are duplicate PCR chimeras.
fn small_allele_is_distinct(
    minor: &[&SpanningLongObs],
    major: &[&SpanningLongObs],
    n_spanning: usize,
    (assay, p): (AssayMode, &ShortModelParams),
) -> bool {
    let share = usize_to_f64(minor.len()) / usize_to_f64(n_spanning.max(1));
    let n_minor = u32::try_from(minor.len()).unwrap_or(u32::MAX);
    let few = n_minor <= p.long_min_allele_reads;
    if !few && share >= p.long_small_allele_max_fraction {
        return true;
    }
    let median = |c: &[&SpanningLongObs], f: fn(&SpanningLongObs) -> u32| {
        let mut u: Vec<u32> = c.iter().map(|o| f(o)).collect();
        u.sort_unstable();
        u.get(u.len() >> 1).copied().unwrap_or(0)
    };
    let units = |o: &SpanningLongObs| o.decomp.repcn;
    let bp = |o: &SpanningLongObs| o.decomp.allele_bp;
    let (m_minor, m_major) = (median(minor, units), median(major, units));
    let above = minor.iter().filter(|o| o.decomp.repcn > m_major).count();
    let one_sided = above == 0 || above == minor.len();
    if m_minor.abs_diff(m_major) < p.long_small_allele_min_sep_units || !one_sided {
        return false;
    }
    let (b_minor, b_major) = (u32_to_f64(median(minor, bp)), u32_to_f64(median(major, bp)));
    let long_enough = b_minor >= b_major * p.single_read_allele_min_ratio
        && b_minor >= u32_to_f64(p.single_read_allele_min_bp);
    // The ratio both ways: a few reads that far below are the short allele (lrp 2 x 30 under 7 x 106).
    let short_enough = b_minor * p.single_read_allele_min_ratio <= b_major;
    if few && !long_enough && !short_enough {
        return false;
    }
    let one_length = minor
        .windows(2)
        .all(|w| w[0].decomp.allele_bp == w[1].decomp.allele_bp);
    let duplicates = matches!(assay, AssayMode::Amplicon)
        && n_minor <= p.long_amplicon_dup_max_reads
        && share < p.long_amplicon_dup_max_fraction
        && one_length;
    !duplicates
}

type ReadCluster<'a> = Vec<&'a SpanningLongObs>;

/// The phase's two read clusters when it is heterozygous and both are supported alleles; clusters
/// under the floor or failing [`small_allele_is_distinct`] fold into the all-reads path, unless
/// the haplotags show two alleles ([`haplotagged_split`]).
pub(super) fn supported_split<'a>(
    spanning: &'a [SpanningLongObs],
    phase: &PhaseAssignment,
    ((tech, assay), p): ((TechMode, AssayMode), &ShortModelParams),
) -> Option<(ReadCluster<'a>, ReadCluster<'a>)> {
    phase_split(spanning, phase, (assay, p))
        .or_else(|| haplotagged_split(spanning, (tech, assay), p))
}

fn phase_split<'a>(
    spanning: &'a [SpanningLongObs],
    phase: &PhaseAssignment,
    (assay, p): (AssayMode, &ShortModelParams),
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
        && small_allele_is_distinct(minor, major, spanning.len(), (assay, p));
    ok.then_some((c0, c1))
}

/// The most common `(branch index, branch id)` of a cluster's reads.
pub(super) fn cluster_modal_branch<'a>(cluster: &[&'a SpanningLongObs]) -> (usize, &'a str) {
    let mut branch_counts: BTreeMap<(usize, &'a str), usize> = BTreeMap::new();
    for o in cluster {
        *branch_counts
            .entry((o.decomp.branch_idx, o.decomp.branch_id.as_str()))
            .or_insert(0) += 1;
    }
    branch_counts
        .into_iter()
        .max_by_key(|&(_, cnt)| cnt)
        .map_or((0, "default"), |(k, _)| k)
}
