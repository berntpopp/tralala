//! #83: long-read `GQ` of a large allele is the confidence that its size lies within
//! `long_gq.size_tolerance_frac` of the call, not the probability of the exact unit.

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::pass_gq::{PassGqParams, SIZE_UNCERTAIN_FLAG};
use tralala_core::genotype::{GenotypeConfig, LocusCall, RawReadRecord, TechMode, genotype_locus};

#[path = "long_common.rs"]
mod long_common;
use long_common::*;

/// A normal (`CTG`)13 allele plus a `(CTG)n` expansion, one ONT read per entry of `units`.
fn dm1_call(units: &[usize]) -> Result<LocusCall, Box<dyn std::error::Error>> {
    let specs = parse_trgt_catalog("chr19\t3000\t3039\tID=DM1_LR;MOTIFS=CTG;STRUC=(CTG)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"CTG".repeat(13), 8_383)?;
    let read = |name: String, u: usize| -> RawReadRecord {
        make_spanning_long_read(name.as_bytes(), &win, &b"CTG".repeat(u), None, (0.995, 30))
    };
    let mut reads: Vec<RawReadRecord> = (0..12).map(|i| read(format!("n{i}"), 13)).collect();
    reads.extend(
        units
            .iter()
            .enumerate()
            .map(|(i, &u)| read(format!("e{i}"), u)),
    );
    let cfg = GenotypeConfig {
        tech: TechMode::Ont,
        ..GenotypeConfig::default()
    };
    Ok(genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None))
}

#[test]
fn tight_ctg1000_expansion_has_a_meaningful_gq() -> TestResult {
    let tight = [
        996, 997, 998, 999, 999, 1000, 1000, 1000, 1001, 1001, 1002, 1003, 1004,
    ];
    let call = dm1_call(&tight)?;
    let big = call.alleles.iter().map(|a| a.repcn).max().unwrap_or(0);
    assert!((990..=1010).contains(&big), "{:?}", call.alleles);
    assert!(call.gq >= 10, "GQ {} on a tight 1000-unit allele", call.gq);
    Ok(())
}

#[test]
fn wide_ctg1000_expansion_keeps_a_low_gq() -> TestResult {
    let wide: Vec<usize> = (0..13).map(|i| 700 + 50 * i).collect();
    let call = dm1_call(&wide)?;
    assert!(call.gq < 10, "GQ {} on a 700-1300 spread", call.gq);
    Ok(())
}

/// A band-certain long-read call `PASS`es whatever its `GQ`; under the floor it says so with
/// `SizeUncertain`. Above the floor, or without the band pass, no flag.
#[test]
fn band_pass_under_the_gq_floor_is_flagged_size_uncertain() -> TestResult {
    let tight = [
        996, 997, 998, 999, 999, 1000, 1000, 1000, 1001, 1001, 1002, 1003, 1004,
    ];
    let mut call = dm1_call(&tight)?;
    call.str_band = vec![Some("normal".to_owned()), Some("pathogenic".to_owned())];
    let pg = PassGqParams::DEFAULT;
    let flagged = |c: &LocusCall| c.str_flags.iter().any(|f| f == SIZE_UNCERTAIN_FLAG);
    let mut low = call.clone();
    low.gq = 1;
    pg.flag_size_uncertain(&mut low);
    pg.flag_size_uncertain(&mut low);
    assert_eq!(
        low.str_flags,
        [SIZE_UNCERTAIN_FLAG],
        "once, on a band PASS at GQ 1"
    );
    pg.flag_size_uncertain(&mut call);
    assert!(!flagged(&call), "GQ {} is over the floor", call.gq);
    low.str_flags.clear();
    low.str_band = vec![Some("normal".to_owned()), Some("uncertain".to_owned())];
    pg.flag_size_uncertain(&mut low);
    assert!(!flagged(&low), "no band pass: LowGQ says it");
    Ok(())
}
