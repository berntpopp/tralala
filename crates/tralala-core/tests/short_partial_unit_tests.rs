//! #99: a catalogue span that is not a whole number of units (`(AAAG)17 AAA`, 71 bp). A sample
//! matching the reference was called 1/1 with whole-unit alleles (72 bp): the consensus dropped
//! the tract's edge partial unit, or rebuilt it as a whole unit.

use crate::short_common;
use short_common::{
    SynthShortWindow, add_flank_background_pairs, make_non_repetitive_flank,
    tile_haplotype_short_pairs,
};

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{GenotypeConfig, LocusRefContext, genotype_locus};

type TestResult = Result<(), Box<dyn std::error::Error>>;
type Alleles = Vec<(u32, Option<Vec<u8>>)>;

/// One partial-unit locus: `(motif)units + tail` between flanks ending / starting with the
/// hg38 junction bases `edges`.
struct Case {
    motif: &'static [u8],
    units: usize,
    tail: &'static [u8],
    edges: (&'static [u8], &'static [u8]),
}

impl Case {
    fn allele(&self, n: usize) -> Vec<u8> {
        [self.motif.repeat(n), self.tail.to_vec()].concat()
    }
}

/// HG002 GIAB Tier1 hom-ref loci (#99) with their hg38 junctions.
const CASES: [Case; 3] = [
    // chr1_8977700: the left flank's poly-A runs into the tract.
    Case {
        motif: b"AAAG",
        units: 17,
        tail: b"AAA",
        edges: (b"GACTCCATCTCAAA", b"CTTGCAAAAAAGCC"),
    },
    // chr1_20460154
    Case {
        motif: b"ATGG",
        units: 8,
        tail: b"AT",
        edges: (b"CACAAATATGA", b"AGATCAATTGAC"),
    },
    // chr1_27800488
    Case {
        motif: b"GT",
        units: 21,
        tail: b"G",
        edges: (b"GCTGTCAGTATGTG", b"TTTTGTTTTGTTTT"),
    },
];

fn window(case: &Case) -> Result<SynthShortWindow, Box<dyn std::error::Error>> {
    let reference = case.allele(case.units);
    let pad = |seed: u64, edge: &[u8], left: bool| {
        let rnd = make_non_repetitive_flank(2_000 - edge.len(), seed);
        if left {
            [rnd, edge.to_vec()]
        } else {
            [edge.to_vec(), rnd]
        }
        .concat()
    };
    let (left_flank, right_flank) = (pad(99, case.edges.0, true), pad(7, case.edges.1, false));
    let m = String::from_utf8_lossy(case.motif);
    let end = 2_000 + reference.len();
    let bed = format!("chr1\t2000\t{end}\tID=PU;MOTIFS={m};STRUC=({m})n\n");
    let locus = parse_trgt_catalog(&bed)?.remove(0);
    let seq = [left_flank.as_slice(), &reference, &right_flank].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &seq)?;
    Ok(SynthShortWindow {
        locus,
        ref_ctx,
        left_flank,
        right_flank,
    })
}

/// The called alleles' `(bp, sequence)`, sorted, for haplotypes of `haps` units.
fn call(case: &Case, haps: [usize; 2]) -> Result<Alleles, Box<dyn std::error::Error>> {
    let win = window(case)?;
    let mut reads = Vec::new();
    add_flank_background_pairs(&mut reads, &win, 100, 420);
    for (i, &n) in haps.iter().enumerate() {
        tile_haplotype_short_pairs(
            &mut reads,
            &win,
            &case.allele(n),
            &format!("h{i}"),
            (20, 420),
        );
    }
    // A few pairs whose tract took one more flank base: a whole-unit length at 71 bp `AAAG`
    // (chr1_8977700), which won the 72 bp grid point.
    let noisy = [
        &case.edges.0[case.edges.0.len() - 1..],
        &case.allele(haps[0]),
    ]
    .concat();
    tile_haplotype_short_pairs(&mut reads, &win, &noisy, "noisy", (150, 420));
    let c = genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &reads,
        &GenotypeConfig::default(),
        None,
    );
    let mut got: Alleles = (c.alleles.iter())
        .map(|a| (a.allele_bp, a.alt_seq.clone()))
        .collect();
    got.sort();
    Ok(got)
}

fn want(case: &Case, haps: [usize; 2]) -> Result<Alleles, Box<dyn std::error::Error>> {
    let mut out = Vec::new();
    for n in haps {
        let a = case.allele(n);
        out.push((u32::try_from(a.len())?, Some(a)));
    }
    Ok(out)
}

/// A reference-matching sample: both alleles are the reference tract, at its length.
#[test]
fn partial_unit_reference_is_hom_ref() -> TestResult {
    for case in &CASES {
        let haps = [case.units; 2];
        let m = String::from_utf8_lossy(case.motif);
        assert_eq!(call(case, haps)?, want(case, haps)?, "{m}");
    }
    Ok(())
}

/// Reference and one unit more stay a het at exact lengths, the tail kept on both.
#[test]
fn partial_unit_het_keeps_exact_lengths() -> TestResult {
    for case in &CASES {
        let haps = [case.units, case.units + 1];
        let m = String::from_utf8_lossy(case.motif);
        assert_eq!(call(case, haps)?, want(case, haps)?, "{m}");
    }
    Ok(())
}

/// The called allele sequences of two haplotype bodies at `(CTTT)6`, sorted by length.
fn call_bodies(
    case: &Case,
    haps: [&[u8]; 2],
    right_edge: Option<&[u8]>,
) -> Result<Vec<Vec<u8>>, Box<dyn std::error::Error>> {
    let win = window(case)?;
    let mut sample = window(case)?;
    if let Some(e) = right_edge {
        sample.right_flank.splice(..e.len(), e.iter().copied());
    }
    let mut reads = Vec::new();
    add_flank_background_pairs(&mut reads, &sample, 100, 420);
    for (i, hap) in haps.iter().enumerate() {
        tile_haplotype_short_pairs(&mut reads, &sample, hap, &format!("h{i}"), (10, 420));
    }
    let cfg = GenotypeConfig::default();
    let c = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    let mut got: Vec<Vec<u8>> = (c.alleles.iter())
        .map(|a| a.alt_seq.clone().unwrap_or_default())
        .collect();
    got.sort_by_key(Vec::len);
    Ok(got)
}

/// An allele longer or shorter by less than a unit keeps its own length and bases, hom, beside
/// the reference, and beside a whole-unit allele.
#[test]
fn part_unit_indel_alleles_are_called() -> TestResult {
    for (motif, units) in [
        (&b"CTTT"[..], 6),
        (b"ATT", 13),
        (b"TTTTG", 4),
        (b"GGCCTG", 5),
    ] {
        let edges: (&[u8], &[u8]) = (b"GACTGCATCACG", b"ACGCAGTCAGCC");
        let case = Case {
            motif,
            units,
            tail: b"",
            edges,
        };
        let reference = case.allele(units);
        let m = String::from_utf8_lossy(motif);
        for x in 1..motif.len() {
            let longer = [&reference[..], &motif[..x]].concat();
            let next = [&case.allele(units + 2)[..], &motif[..x]].concat();
            for haps in [
                [&longer[..], &longer],
                [&reference, &longer],
                [&reference, &next],
            ] {
                assert_eq!(call_bodies(&case, haps, None)?, haps, "{m} +{x}");
            }
        }
    }
    Ok(())
}

/// A substitution next to the tract that looks like its next base adds no base to the allele.
#[test]
fn a_flank_substitution_is_no_part_unit() -> TestResult {
    let edges: (&[u8], &[u8]) = (b"GACTGCATCACA", b"ACGCAGTCAGCC");
    let case = Case {
        motif: b"GT",
        units: 15,
        tail: b"",
        edges,
    };
    let r = case.allele(15);
    assert_eq!(
        call_bodies(&case, [&r, &r], Some(b"GCGCAGTC"))?,
        [&r[..], &r]
    );
    Ok(())
}
