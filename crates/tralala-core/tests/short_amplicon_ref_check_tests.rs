//! The reference-checked junctions (`junction_ref_check`, ws-41) on an amplicon: identical read
//! starts at a periodic-flank het (`(AT)22ACAC|(AC)6TT`) must not shift the allele balance.

use std::error::Error;

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{
    AssayMode, GenotypeConfig, LocusCall, LocusRefContext, PcrMode, ShortModelParams,
    genotype_locus,
};

#[path = "short_common.rs"]
mod short_common;
use short_common::{make_fr_pair, make_non_repetitive_flank};

type TestResult = Result<(), Box<dyn Error>>;

/// The amplicon call: 30 read pairs of each allele, R1 from 92 bp before the tract (a reference
/// R1 ends 10 bp into the `(AC)6TT` flank), R2 the last 150 bp of the amplicon.
fn amplicon_call(junction_ref_check: bool) -> Result<LocusCall, Box<dyn Error>> {
    let left = make_non_repetitive_flank(2_000, 41);
    let right = [
        b"ACACACACACACTTAATATATTAATATATAAAGG".to_vec(),
        make_non_repetitive_flank(1_966, 42),
    ]
    .concat();
    let allele = |units: usize| [b"AT".repeat(units), b"ACAC".to_vec()].concat();
    let reference = allele(22);
    let locus = parse_trgt_catalog("chr9\t2000\t2048\tID=AMP;MOTIFS=AT;STRUC=(AT)n\n")?.remove(0);
    let window = [&left[..], &reference, &right[..]].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut reads = Vec::new();
    for (tag, units) in [("ref", 22_usize), ("short", 16)] {
        let amplicon = [&left[2_000 - 92..], &allele(units)[..], &right[..160]].concat();
        let r1 = amplicon[..150].to_vec();
        let r2 = amplicon[amplicon.len() - 150..].to_vec();
        let tlen = i32::try_from(amplicon.len())?;
        for i in 0..30 {
            let qname = format!("{tag}_{i}");
            reads.extend(make_fr_pair(
                qname.as_bytes(),
                (r1.clone(), 1_908, tlen),
                (r2.clone(), 2_058, -tlen),
                36,
            ));
        }
    }
    let cfg = GenotypeConfig {
        assay: AssayMode::Amplicon,
        pcr: PcrMode::Pcr,
        short_model: ShortModelParams {
            junction_ref_check,
            ..ShortModelParams::default()
        },
        ..GenotypeConfig::default()
    };
    Ok(genotype_locus(&locus, &ref_ctx, &reads, &cfg, None))
}

#[test]
fn amplicon_periodic_flank_het_keeps_its_balance() -> TestResult {
    let (on, off) = (amplicon_call(true)?, amplicon_call(false)?);
    let alleles = |c: &LocusCall| c.alleles.iter().map(|a| a.allele_bp).collect::<Vec<_>>();
    assert_eq!(alleles(&on), alleles(&off));
    // The gate-off call (main's): the short allele and the reference one, 46 bp read short as before.
    assert_eq!(alleles(&off), [36, 46]);
    assert_eq!(on.read_counts, off.read_counts);
    Ok(())
}
