//! How many reads make a second allele suspect, and when a haplotype is missing.

use super::{LongSecondAlleleParams, haplotype_missing};

const P: LongSecondAlleleParams = LongSecondAlleleParams::DEFAULT;

/// Fewest left-out reads of `n` that a real second allele could have given.
fn trigger(n: usize, ploidy: usize) -> Option<usize> {
    (1..n).find(|&k| P.plausible_allele(k, n, ploidy))
}

/// The trigger grows with depth: one stray read counts in a thin sample only, and a deep one
/// needs the share an under-sampled allele still gives.
#[test]
fn reads_that_make_a_second_allele_suspect_scale_with_depth() {
    let table = [
        (8, 1),
        (10, 1),
        (11, 2),
        (15, 2),
        (30, 2),
        (38, 2),
        (39, 3),
        (60, 5),
        (500, 80),
    ];
    for (n, k) in table {
        assert_eq!(trigger(n, 2), Some(k), "{n} reads");
    }
}

/// A haploid locus has no second allele: one stray read never counts.
#[test]
fn one_stray_read_of_a_haploid_locus_never_counts() {
    for n in [4, 10] {
        assert_eq!(trigger(n, 1), Some(2), "{n} reads");
    }
}

fn hp(h1: usize, h2: usize, untagged: usize) -> Vec<Option<u8>> {
    let of = |h, n| std::iter::repeat_n(h, n);
    of(Some(1), h1)
        .chain(of(Some(2), h2))
        .chain(of(None, untagged))
        .collect()
}

#[test]
fn a_haplotype_is_missing_only_when_chance_cannot_empty_it() {
    for (h1, h2, untagged, want) in [
        (10, 0, 0, true),
        (0, 25, 3, true),
        (24, 1, 0, true),
        (9, 0, 0, false),  // 0.4 % by chance, on two sides
        (12, 1, 0, false), // 0.17 %
        (13, 1, 0, true),
        (16, 2, 0, false), // over a tenth
        (18, 2, 0, true),
        (15, 5, 0, false),   // uneven, both seen
        (400, 60, 0, false), // far from even, both seen
        (10, 0, 5, false),   // a third untagged: they may be the other haplotype's
        (0, 0, 30, false),   // no haplotags (a run of homozygosity)
    ] {
        let tags = hp(h1, h2, untagged);
        assert_eq!(haplotype_missing(&tags, &P), want, "{h1}/{h2}/{untagged}");
    }
}

#[test]
fn unusable_values_are_rejected() {
    assert!(P.rules().iter().all(|r| r.1));
    let bad = |f: fn(&mut LongSecondAlleleParams)| {
        let mut p = P;
        f(&mut p);
        p.rules().iter().any(|r| !r.1)
    };
    assert!(bad(|p| p.few_reads_share = 0.0));
    assert!(bad(|p| p.min_het_p = 1.5));
    assert!(bad(|p| p.missing_hap_min_tagged = -0.1));
    assert!(bad(|p| p.min_sep_sds = f64::NAN));
}
