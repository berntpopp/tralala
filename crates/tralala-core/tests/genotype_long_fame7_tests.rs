//! FAME7 `RAPGEF2` benign expansions on long reads, from the vendored pack (#93): a
//! `(TTTTA)100` expansion with a poly-T tail and no `TTTCA` holds no pathogenic class motif,
//! so it is the benign default (band `normal`), as FAME4/FAME6 call the same shape.

use tralala_core::catalog::load_pack_json;
use tralala_core::genotype::{GenotypeConfig, LocusCall, TechMode, genotype_locus};

#[path = "long_common.rs"]
mod long_common;
use long_common::*;

const FAME7: &str = include_str!("../../../packs/FAME7_RAPGEF2/pack.json");

/// The hg38 reference tract `(TTTTA)5 TATTA (TTTTA)12`.
fn reference() -> Vec<u8> {
    [b"TTTTA".repeat(5), b"TATTA".to_vec(), b"TTTTA".repeat(12)].concat()
}

/// 15 spanning reads of the reference and 15 of `alt` at `(rq, Q)`.
fn call(alt: &[u8], tech: TechMode, rq_q: (f32, u8)) -> TestResult<LocusCall> {
    let reference = reference();
    let win = build_long_window(load_pack_json(FAME7, "hg38")?, &reference, 93_007)?;
    let reads: Vec<_> = (0..30)
        .map(|i| {
            let seq = if i % 2 == 0 { &reference[..] } else { alt };
            make_spanning_long_read(format!("r{i}").as_bytes(), &win, seq, None, rq_q)
        })
        .collect();
    let cfg = GenotypeConfig {
        tech,
        ..GenotypeConfig::default()
    };
    Ok(genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None))
}

fn summary(c: &LocusCall) -> String {
    let cn: Vec<u32> = c.alleles.iter().map(|a| a.repcn).collect();
    let cls: Vec<&str> = c.alleles.iter().map(|a| a.branch_id.as_str()).collect();
    format!(
        "{cn:?} {cls:?} {:?} {:?} {:?}",
        c.str_band, c.str_zyg, c.str_flags
    )
}

#[test]
fn tttta_expansion_with_poly_t_tail_is_benign() -> TestResult {
    for (tech, rq_q) in [(TechMode::HiFi, (0.999, 35)), (TechMode::Ont, (0.99, 20))] {
        for tail in [80, 140] {
            let alt = [b"TTTTA".repeat(100), b"TTTTT".repeat(tail)].concat();
            let c = call(&alt, tech, rq_q)?;
            let s = summary(&c);
            let normal = |b: &Option<String>| b.as_deref() == Some("normal");
            assert!(c.str_band.iter().all(normal), "{s}");
            assert_eq!(c.str_zyg.as_deref(), Some("unaffected"), "{s}");
            assert!(!c.str_flags.iter().any(|f| f == "CLASS_UNRESOLVED"), "{s}");
        }
    }
    Ok(())
}

#[test]
fn tttca_insertion_stays_pathogenic() -> TestResult {
    let alt = [reference(), b"TTTCA".repeat(80)].concat();
    let c = call(&alt, TechMode::HiFi, (0.999, 35))?;
    let s = summary(&c);
    assert!(
        c.str_band.iter().flatten().any(|b| b == "pathogenic"),
        "{s}"
    );
    Ok(())
}

/// A tail of an unlisted (non-homopolymer) motif is still no proof of the default.
#[test]
fn unlisted_motif_tail_stays_uncertain() -> TestResult {
    let alt = [b"TTTTA".repeat(100), b"TTTGA".repeat(140)].concat();
    let c = call(&alt, TechMode::HiFi, (0.999, 35))?;
    let s = summary(&c);
    let uncertain = |b: &Option<String>| b.as_deref() == Some("uncertain");
    assert!(c.str_band.iter().any(uncertain), "{s}");
    Ok(())
}
