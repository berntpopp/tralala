//! SCA31 `BEAN1` insertion classes on long reads, from the vendored pack: the pathogenic class
//! `(AATAA)12 (AATAG)1-4 (AATGG)110-760` is shown by its `AATGG` run alone; its 1-4 `AATAG`
//! units are never a run of the class motif length (sim #270: every pathogenic case
//! `CLASS=default`, `CLASS_UNRESOLVED`).

use tralala_core::catalog::load_pack_json;
use tralala_core::genotype::{GenotypeConfig, LocusCall, TechMode, genotype_locus};

#[path = "long_common.rs"]
mod long_common;
use long_common::*;

const PACK: &str = include_str!("../../../packs/SCA31_BEAN1/pack.json");

/// 15 `HiFi` spanning reads of the reference `(AATAA)12` and 15 of `alt`.
fn call(alt: &[u8]) -> TestResult<LocusCall> {
    let locus = load_pack_json(PACK, "hg38")?;
    let reference = b"AATAA".repeat(12);
    let win = build_long_window(locus, &reference, 31_031)?;
    let reads: Vec<_> = (0..30)
        .map(|i| {
            let seq = if i % 2 == 0 { &reference[..] } else { alt };
            make_spanning_long_read(format!("r{i}").as_bytes(), &win, seq, None, (0.999, 35))
        })
        .collect();
    let cfg = GenotypeConfig {
        tech: TechMode::HiFi,
        ..GenotypeConfig::default()
    };
    Ok(genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None))
}

/// `(AATAA)12` followed by `(unit)n` runs.
fn insertion(runs: &[(&[u8], usize)]) -> Vec<u8> {
    let mut seq = b"AATAA".repeat(12);
    for (unit, n) in runs {
        seq.extend(unit.repeat(*n));
    }
    seq
}

fn classes(c: &LocusCall) -> Vec<&str> {
    c.alleles.iter().map(|a| a.branch_id.as_str()).collect()
}

fn summary(c: &LocusCall) -> String {
    let cn: Vec<u32> = c.alleles.iter().map(|a| a.repcn).collect();
    format!(
        "{cn:?} {:?} {:?} {:?} {:?}",
        classes(c),
        c.str_band,
        c.str_zyg,
        c.str_flags
    )
}

fn pathogenic(c: &LocusCall) -> bool {
    c.str_band.iter().flatten().any(|b| b == "pathogenic")
}

#[test]
fn aatgg_insertion_is_the_pathogenic_class() -> TestResult {
    for aatag in [1, 2, 4] {
        let c = call(&insertion(&[(b"AATAG", aatag), (b"AATGG", 110)]))?;
        let s = summary(&c);
        assert!(classes(&c).contains(&"pathogenic_insertion"), "{s}");
        assert!(pathogenic(&c), "{s}");
        assert!(!c.str_flags.iter().any(|f| f == "CLASS_UNRESOLVED"), "{s}");
        assert_eq!(c.str_zyg.as_deref(), Some("affected"), "{s}");
    }
    Ok(())
}

#[test]
fn aatag_insertion_stays_the_benign_class() -> TestResult {
    let c = call(&insertion(&[(b"AATAG", 100), (b"AATAA", 200)]))?;
    let s = summary(&c);
    assert!(classes(&c).contains(&"benign_insertion"), "{s}");
    assert!(!pathogenic(&c), "{s}");
    Ok(())
}

#[test]
fn reference_and_one_aatgg_unit_are_never_pathogenic() -> TestResult {
    let mut single = b"AATAA".repeat(6);
    single.extend_from_slice(b"AATGG");
    single.extend(b"AATAA".repeat(5));
    for alt in [b"AATAA".repeat(12), single] {
        let c = call(&alt)?;
        let s = summary(&c);
        assert!(!pathogenic(&c), "{s}");
        assert!(!classes(&c).contains(&"pathogenic_insertion"), "{s}");
    }
    Ok(())
}
