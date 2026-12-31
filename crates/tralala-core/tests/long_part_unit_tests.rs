//! Long-read alleles longer or shorter by less than a unit keep their length and bases
//! (HG002 chr4:15964481 `TTTG` 25 / 32 bp was called 24 / 32).

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{GenotypeConfig, RawReadRecord, TechMode, genotype_locus};

use crate::long_common::*;

/// The called allele sequences of 12 reads of each body.
fn call(motif: &str, units: usize, haps: [&[u8]; 2], tech: TechMode) -> TestResult<Vec<Vec<u8>>> {
    call_reads(motif, units, |i| haps[i % 2], tech)
}

/// The called allele sequences of 24 reads of `body(read)`, over a reference of `units` units.
fn call_reads<'a>(
    motif: &str,
    units: usize,
    body: impl Fn(usize) -> &'a [u8],
    tech: TechMode,
) -> TestResult<Vec<Vec<u8>>> {
    let reference = motif.as_bytes().repeat(units);
    let end = 3_000 + reference.len();
    let bed = format!("chr1\t3000\t{end}\tID=T;MOTIFS={motif};STRUC=({motif})n\n");
    let win = build_long_window(parse_trgt_catalog(&bed)?.remove(0), &reference, 5)?;
    let reads: Vec<RawReadRecord> = (0..24)
        .map(|i| {
            let name = format!("r{i}");
            make_spanning_long_read(name.as_bytes(), &win, body(i), None, (0.999, 35))
        })
        .collect();
    let cfg = GenotypeConfig {
        tech,
        ..GenotypeConfig::default()
    };
    let c = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    let mut got: Vec<Vec<u8>> = (c.alleles.iter())
        .map(|a| a.alt_seq.clone().unwrap_or_default())
        .collect();
    got.sort_by_key(Vec::len);
    Ok(got)
}

#[test]
fn part_unit_alleles_keep_their_length() -> TestResult {
    for (motif, units) in [("TTTG", 6), ("AAC", 10), ("GGCCTG", 5), ("AAAAG", 6)] {
        let m = motif.as_bytes();
        for x in 1..m.len() {
            let whole = m.repeat(units);
            let longer = [&whole[..], &m[..x]].concat();
            let next = [&m.repeat(units + 2)[..], &m[..x]].concat();
            for haps in [[&longer[..], &longer], [&whole, &next]] {
                for tech in [TechMode::HiFi, TechMode::Ont] {
                    let got = call(motif, units, haps, tech)?;
                    assert_eq!(got, haps, "{motif} +{x} {tech:?}");
                }
            }
        }
    }
    Ok(())
}

/// A third of the reads one base longer at the same count is read noise, not a second allele.
#[test]
fn a_minority_one_base_off_is_no_second_allele() -> TestResult {
    let whole = b"ATTT".repeat(6);
    let off = [&whole[..], b"A"].concat();
    let got = call_reads(
        "ATTT",
        6,
        |i| if i % 3 == 0 { &off } else { &whole },
        TechMode::HiFi,
    )?;
    assert_eq!(got, [&whole[..], &whole]);
    Ok(())
}
