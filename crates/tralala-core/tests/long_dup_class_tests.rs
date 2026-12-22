//! Duplicate-flagged targeted long reads are class evidence as they are length evidence:
//! Amplicon and Cas9 keep `0x400` reads, WGS drops them.

use tralala_core::catalog::load_pack_json;
use tralala_core::genotype::{AssayMode, GenotypeConfig, LocusCall, TechMode, genotype_locus};

#[path = "long_common.rs"]
mod long_common;
use long_common::*;

/// RFC1 on 20 reads that end inside (AAGGG)600, all duplicate-flagged when `dup`.
fn rfc1_call(assay: AssayMode, dup: bool) -> TestResult<LocusCall> {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../packs/CANVAS_RFC1/pack.json"
    );
    let locus = load_pack_json(&std::fs::read_to_string(path)?, "hg38")?;
    let win = build_long_window(locus, &b"AAAAG".repeat(11), 7)?;
    let mut reads = Vec::new();
    for i in 0..20 {
        let mut r = censored_long_read(&win, &format!("s{i}"), &b"AAGGG".repeat(600))?;
        if dup {
            r.flag |= 0x400;
        }
        reads.push(r);
    }
    let cfg = GenotypeConfig {
        tech: TechMode::HiFi,
        assay,
        ..GenotypeConfig::default()
    };
    Ok(genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None))
}

#[test]
fn duplicate_flagged_targeted_reads_keep_the_repeat_class() -> TestResult {
    for assay in [AssayMode::Amplicon, AssayMode::Cas9] {
        let (plain, dup) = (rfc1_call(assay, false)?, rfc1_call(assay, true)?);
        assert_eq!(plain.str_zyg.as_deref(), Some("affected"), "{assay:?}");
        assert_eq!(dup.str_zyg, plain.str_zyg, "{assay:?}");
        assert_eq!(dup.str_band, plain.str_band, "{assay:?}");
        assert_eq!(dup.alleles, plain.alleles, "{assay:?}");
    }
    Ok(())
}

/// WGS duplicates count for neither the size nor the class: no call.
#[test]
fn duplicate_flagged_wgs_reads_stay_out() -> TestResult {
    let call = rfc1_call(AssayMode::Wgs, true)?;
    assert!(
        call.alleles.is_empty() && call.str_zyg.is_none(),
        "{call:?}"
    );
    Ok(())
}
