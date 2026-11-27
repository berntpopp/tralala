//! aFTLD-U `GOLGA8A` classes on long reads (sim #271 pack at `00689b0`): `CT_CCCTCT_mixed`
//! (`(CT)300-455 (CCCTCT)5-80`, risk) and `CCCTCT_exp` (`(CCCTCT)20-90 (CT)17-115`, benign)
//! share every motif; the allele's unit counts pick the class, and the other is no unplaced
//! class (sim referee: mixed called `CCCTCT_exp` with band `uncertain`, 6/6 runs).

use tralala_core::catalog::load_pack_json;
use tralala_core::genotype::{GenotypeConfig, LocusCall, TechMode, genotype_locus};

#[path = "long_common.rs"]
mod long_common;
use long_common::*;

const PACK: &str = include_str!("fixtures/aFTLD-U_GOLGA8A.sim-00689b0.pack.json");

/// 15 `HiFi` spanning reads of the reference `(CTTT)6` and 15 of `alt`.
fn call(alt: &[u8]) -> TestResult<LocusCall> {
    let locus = load_pack_json(PACK, "hg38")?;
    let reference = b"CTTT".repeat(6);
    let win = build_long_window(locus, &reference, 34_419)?;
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

/// `(CTTT)4 (CCTTT)3`, the `runs`, then `(CTTT)2`.
fn allele(runs: &[(&[u8], usize)]) -> Vec<u8> {
    let mut seq = [b"CTTT".repeat(4), b"CCTTT".repeat(3)].concat();
    for (unit, n) in runs {
        seq.extend(unit.repeat(*n));
    }
    seq.extend(b"CTTT".repeat(2));
    seq
}

/// `(class, band, zygosity, flags)` of the longer allele.
fn expanded(c: &LocusCall) -> (String, Option<String>, Option<String>, Vec<String>) {
    let i = (0..c.alleles.len()).max_by_key(|&i| c.alleles[i].repcn);
    let i = i.unwrap_or(0);
    let class = c.alleles.get(i).map(|a| a.branch_id.clone());
    let band = c.str_band.get(i).cloned().flatten();
    let zyg = c.str_zyg.clone();
    (class.unwrap_or_default(), band, zyg, c.str_flags.clone())
}

#[test]
fn ct_then_hexamer_is_the_mixed_risk_class() -> TestResult {
    let (class, band, zyg, flags) = expanded(&call(&allele(&[(b"CT", 300), (b"CCCTCT", 20)]))?);
    assert_eq!(class, "CT_CCCTCT_mixed", "{band:?} {zyg:?} {flags:?}");
    assert_eq!(band.as_deref(), Some("risk"));
    assert_eq!(zyg.as_deref(), Some("at_risk"), "{flags:?}");
    assert!(flags.is_empty(), "{flags:?}");
    Ok(())
}

#[test]
fn hexamer_then_short_ct_is_the_benign_class() -> TestResult {
    let (class, band, zyg, flags) = expanded(&call(&allele(&[(b"CCCTCT", 40), (b"CT", 30)]))?);
    assert_eq!(class, "CCCTCT_exp", "{band:?} {zyg:?} {flags:?}");
    assert_eq!(band.as_deref(), Some("normal"));
    assert_eq!(zyg.as_deref(), Some("unaffected"), "{flags:?}");
    assert!(flags.is_empty(), "{flags:?}");
    Ok(())
}

#[test]
fn long_pure_ct_is_the_ct_risk_class() -> TestResult {
    let (class, band, zyg, flags) = expanded(&call(&allele(&[(b"CT", 300)]))?);
    assert_eq!(class, "CT_exp", "{band:?} {zyg:?} {flags:?}");
    assert_eq!(band.as_deref(), Some("risk"));
    assert_eq!(zyg.as_deref(), Some("at_risk"), "{flags:?}");
    Ok(())
}
