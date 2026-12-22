//! `THIN_PM1` on impure tracts: a read is an allele's by its length in bp, not by its decomposed
//! unit count, which differs from the call's at an interruption or an impure edge (#111).

use std::error::Error;

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{GenotypeConfig, LocusCall, genotype_locus};

#[path = "short_common.rs"]
mod short_common;
use short_common::{
    add_flank_background_pairs, build_synth_window, make_fr_pair, tile_haplotype_short_pairs,
};

type TestResult = Result<(), Box<dyn Error>>;

/// `n` units' worth of `CAG` tract with `pre` / `mid` / `suf` in place of as many units.
fn tract(n: usize, (pre, mid, suf): (&str, &str, &str)) -> Vec<u8> {
    let gone = (pre.len() + mid.len() + suf.len()).div_euclid(3);
    let (head, tail) = if mid.is_empty() {
        (0, n - gone)
    } else {
        (6, n - gone - 6)
    };
    [
        pre.as_bytes(),
        &b"CAG".repeat(head),
        mid.as_bytes(),
        &b"CAG".repeat(tail),
        suf.as_bytes(),
    ]
    .concat()
}

/// A 20/21 het, 26 enclosing reads per allele or (`thin`) two single reads of the 21.
fn call(edges: (&str, &str, &str), thin: bool) -> Result<LocusCall, Box<dyn Error>> {
    let locus = parse_trgt_catalog("chr4\t2000\t2060\tID=PM1;MOTIFS=CAG;STRUC=(CAG)n\n")?.remove(0);
    let win = build_synth_window(locus, &tract(20, edges), 909)?;
    let mut reads = Vec::new();
    add_flank_background_pairs(&mut reads, &win, 100, 420);
    tile_haplotype_short_pairs(&mut reads, &win, &tract(20, edges), "h1", (6, 420));
    if thin {
        let hap = [&win.left_flank[..], &tract(21, edges), &win.right_flank].concat();
        for (i, at) in [1_950_usize, 1_965].into_iter().enumerate() {
            let pos = i64::try_from(at)?;
            let read = (hap[at..at + 150].to_vec(), pos, 0);
            let [mut r, _] = make_fr_pair(format!("m{i}").as_bytes(), read.clone(), read, 36);
            r.flag = 0;
            reads.push(r);
        }
    } else {
        tile_haplotype_short_pairs(&mut reads, &win, &tract(21, edges), "h2", (6, 420));
    }
    let cfg = GenotypeConfig::default();
    Ok(genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None))
}

const TRACTS: [(&str, &str, &str); 5] = [
    ("", "", ""),
    ("", "", "TTT"),
    ("GTACTT", "", ""),
    ("", "TTATAT", ""),
    ("", "TTTTAATTCTTA", ""),
];

#[test]
fn well_covered_het_is_not_thin_whatever_the_tract() -> TestResult {
    for edges in TRACTS {
        let c = call(edges, false)?;
        let bp: Vec<u32> = c.alleles.iter().map(|a| a.allele_bp).collect();
        assert_eq!(bp, [60, 63], "{edges:?}");
        assert!(c.str_flags.is_empty(), "{edges:?}: {:?}", c.str_flags);
        assert!(c.gq >= 60, "{edges:?}: GQ {}", c.gq);
    }
    Ok(())
}

/// The cap still holds where the minor allele is thin, on a pure and an impure tract alike.
#[test]
fn a_het_called_from_two_minor_reads_stays_thin() -> TestResult {
    for edges in TRACTS {
        let c = call(edges, true)?;
        let bp: Vec<u32> = c.alleles.iter().map(|a| a.allele_bp).collect();
        assert!(
            bp == [60, 60] || c.str_flags.iter().any(|f| f == "THIN_PM1"),
            "{edges:?}: {bp:?} GQ {} {:?}",
            c.gq,
            c.str_flags
        );
    }
    Ok(())
}
