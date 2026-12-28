//! A single clean spanning long read may call an expanded allele, flagged `LowSupport`,
//! `SINGLE_READ_ALLELE` and (pack loci) `STR_ZYG=inconclusive`.

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::clinical::{Band, ClinicalSpec};
use tralala_core::genotype::{GenotypeConfig, LocusCall, TechMode, genotype_locus};

#[path = "long_common.rs"]
mod long_common;
use long_common::*;

/// `n_normal` spanning reads of `unit` x `normal` plus one of `unit` x `extra`, `HiFi`; the locus
/// has `clinical` (`None`: a plain TRGT locus with no bands).
fn call_with_one_long_read(
    unit: &[u8],
    (n_normal, normal, extra): (usize, usize, usize),
    clinical: Option<ClinicalSpec>,
) -> TestResult<LocusCall> {
    call_with_censored(unit, (n_normal, normal, extra), clinical, 0)
}

/// [`call_with_one_long_read`] plus `n_cens` reads that enter the repeat and end 100 units in.
fn call_with_censored(
    unit: &[u8],
    (n_normal, normal, extra): (usize, usize, usize),
    clinical: Option<ClinicalSpec>,
    n_cens: usize,
) -> TestResult<LocusCall> {
    let motif = String::from_utf8(unit.to_vec())?;
    let bed = format!("chr9\t3000\t3018\tID=T1R;MOTIFS={motif};STRUC=({motif})n\n");
    let mut locus = parse_trgt_catalog(&bed)?.remove(0);
    locus.clinical = clinical;
    let win = build_long_window(locus, &unit.repeat(18)[..18], 9_494)?;
    let mut reads: Vec<_> = (0..n_normal)
        .map(|i| {
            let q = format!("n{i}");
            make_spanning_long_read(q.as_bytes(), &win, &unit.repeat(normal), None, (1.0, 35))
        })
        .collect();
    reads.push(make_spanning_long_read(
        b"x",
        &win,
        &unit.repeat(extra),
        None,
        (1.0, 35),
    ));
    for i in 0..n_cens {
        reads.push(censored_long_read(
            &win,
            &format!("c{i}"),
            &unit.repeat(100),
        )?);
    }
    let cfg = GenotypeConfig {
        tech: TechMode::HiFi,
        ..GenotypeConfig::default()
    };
    Ok(genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None))
}

fn units(call: &LocusCall) -> Vec<u32> {
    call.alleles.iter().map(|a| a.repcn).collect()
}

/// Monoallelic pack bands: normal <= 30, intermediate 31-`path_min - 1`, pathogenic >= `path_min`.
fn banded(path_min: u32) -> ClinicalSpec {
    let band = |label: &str, min, max| Band {
        label: label.to_owned(),
        min,
        max,
    };
    ClinicalSpec {
        bands: vec![
            band("normal", 0, Some(30)),
            band("intermediate", 31, Some(path_min - 1)),
            band("pathogenic", path_min, None),
        ],
        zygosity_rule: Some("monoallelic".to_owned()),
        ..ClinicalSpec::default()
    }
}

#[test]
fn single_spanning_expanded_read_calls_a_flagged_allele() -> TestResult {
    let call = call_with_one_long_read(b"GGGGCC", (15, 8, 790), None)?;
    let u = units(&call);
    assert_eq!(u[0], 8, "{u:?}");
    assert!(u[1].abs_diff(790) <= 2, "{u:?}");
    assert!(call.low_support, "single-read allele must be flagged");
    assert!(call.str_flags.iter().any(|f| f == "SINGLE_READ_ALLELE"));
    assert!(call.gq <= 5, "gq {}", call.gq);
    assert_eq!(call.str_zyg, None, "no pack, no STR_ZYG");
    Ok(())
}

/// A lone longer read that is not an expansion (below 2x and the supra-normal floor) leaves the
/// normal/normal call as it was.
#[test]
fn single_longer_normal_read_leaves_the_call_unchanged() -> TestResult {
    for extra in [8, 12, 40] {
        let call = call_with_one_long_read(b"GGGGCC", (15, 8, extra), None)?;
        assert_eq!(units(&call), vec![8, 8], "extra {extra}");
        assert!(
            !call.low_support && call.str_flags.is_empty(),
            "extra {extra}"
        );
    }
    Ok(())
}

/// Banded locus: a pathogenic single read keeps its size but is `inconclusive`, not `affected`;
/// one that passes the length rule but is not pathogenic by the bands stays unaffected 8/8.
#[test]
fn banded_single_read_allele_is_inconclusive_and_needs_a_pathogenic_band() -> TestResult {
    let call = call_with_one_long_read(b"GGGGCC", (15, 8, 790), Some(banded(61)))?;
    assert!(units(&call)[1].abs_diff(790) <= 2, "{:?}", units(&call));
    assert_eq!(call.str_zyg.as_deref(), Some("inconclusive"));
    assert!(call.low_support && call.str_flags.iter().any(|f| f == "SINGLE_READ_ALLELE"));
    let call = call_with_one_long_read(b"GGGGCC", (15, 8, 790), Some(banded(1_000)))?;
    assert_eq!(units(&call), vec![8, 8]);
    assert_eq!(call.str_zyg.as_deref(), Some("unaffected"));
    assert!(!call.low_support && call.str_flags.is_empty());
    Ok(())
}

/// The normal allele is called without the single expanded read: 5 x (CAG)17 + 1 x (CAG)120 keeps
/// 17 with no 120-unit read in its spread.
#[test]
fn normal_allele_excludes_the_single_expanded_read() -> TestResult {
    let call = call_with_one_long_read(b"CAG", (5, 17, 120), None)?;
    assert_eq!(units(&call), vec![17, 120]);
    let a0 = &call.alleles[0];
    assert_eq!(a0.spread.map(|s| (s.max, s.support)), Some((17, 5)));
    assert!(a0.ci_hi <= 18, "ci {}-{}", a0.ci_lo, a0.ci_hi);
    Ok(())
}

/// Real ONT C9orf72 (ws-12a): one read spans 144 units, eight more end inside the expansion. The
/// censored reads prove the expansion, so the status is `affected` (the size still rests on the
/// one read); a single censored read is not enough and stays `inconclusive`.
#[test]
fn censored_reads_confirm_a_single_read_allele() -> TestResult {
    let call = call_with_censored(b"GGGGCC", (15, 8, 790), Some(banded(61)), 8)?;
    assert!(units(&call)[1] >= 100, "{:?}", units(&call));
    assert_eq!(call.str_zyg.as_deref(), Some("affected"));
    assert!(!call.str_flags.iter().any(|f| f == "SINGLE_READ_ALLELE"));
    assert!(!call.low_support);
    let call = call_with_censored(b"GGGGCC", (15, 8, 790), Some(banded(61)), 1)?;
    assert_eq!(call.str_zyg.as_deref(), Some("inconclusive"));
    assert!(call.str_flags.iter().any(|f| f == "SINGLE_READ_ALLELE"));
    Ok(())
}

/// Regression (#1d): a single spanning read with `single_read_allele_min_ratio == 1.0` must not
/// panic on an empty `rest` cluster.
#[test]
fn one_spanning_read_with_unit_ratio_does_not_panic() -> TestResult {
    let bed = "chr9\t3000\t3018\tID=T1R;MOTIFS=GGGGCC;STRUC=(GGGGCC)n\n";
    let locus = parse_trgt_catalog(bed)?.remove(0);
    let win = build_long_window(locus, &b"GGGGCC".repeat(3), 9_495)?;
    let reads = vec![make_spanning_long_read(
        b"only",
        &win,
        &b"GGGGCC".repeat(10),
        None,
        (1.0, 35),
    )];
    let mut cfg = GenotypeConfig {
        tech: TechMode::HiFi,
        ..GenotypeConfig::default()
    };
    cfg.short_model.single_read_allele_min_ratio = 1.0;
    cfg.short_model.single_read_allele_min_bp = 30;
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    assert_eq!(units(&call), vec![10, 10]);
    Ok(())
}
