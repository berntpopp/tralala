//! The lrgap wrong-`PASS` cases (WS-LR-8), as reads and alleles, and their correct neighbours.

use super::{HOM_LEAN_FLAG, LongGqParams, MIXED_MOTIF_FLAG, SOMATIC_SE_FLAG, size_gq};
use crate::genotype::types::{CalledAllele, UnitSpread};

fn allele(repcn: u32) -> CalledAllele {
    CalledAllele {
        repcn,
        ci_lo: repcn,
        ci_hi: repcn,
        allele_bp: repcn * 3,
        motif_counts: vec![repcn],
        branch_id: "default".to_owned(),
        alt_seq: None,
        class_resolved: true,
        purity: Some(1.0),
        somatic_sd: None,
        cpg_meth: None,
        spread: None,
        km_sized: false,
    }
}

fn units(hist: &[(u32, usize)]) -> Vec<u32> {
    hist.iter()
        .flat_map(|&(u, n)| std::iter::repeat_n(u, n))
        .collect()
}

#[test]
fn one_sided_hom_is_ambiguous_symmetric_noise_is_not() {
    let p = LongGqParams::DEFAULT;
    let hom = |c| [allele(c), allele(c)];
    // RUNX2 HiFi / ONT d15 / ONT d30 and CSTB ONT: 1-unit hets called hom of the longer allele.
    for (c, hist) in [
        (41, units(&[(40, 11), (41, 16), (42, 1)])),
        (41, units(&[(39, 1), (40, 9), (41, 12), (42, 1)])),
        (41, units(&[(39, 1), (40, 20), (41, 26), (42, 2)])),
        (3, units(&[(1, 1), (2, 8), (3, 11), (4, 1)])),
    ] {
        assert_eq!(p.flags(&hom(c), &hist, &[3]), [HOM_LEAN_FLAG], "{hist:?}");
    }
    // Real HG002 ONT HOXA13-II hom 14 and a symmetric ONT spread stay uncapped; so does a het.
    let hg002 = units(&[(12, 2), (13, 1), (14, 25), (15, 2)]);
    assert_eq!(p.flags(&hom(14), &hg002, &[3]), Vec::<&str>::new());
    let sym = units(&[(40, 8), (41, 14), (42, 8)]);
    assert_eq!(p.flags(&hom(41), &sym, &[3]), Vec::<&str>::new());
    let het = units(&[(40, 11), (41, 16)]);
    assert_eq!(
        p.flags(&[allele(40), allele(41)], &het, &[3]),
        Vec::<&str>::new()
    );
}

#[test]
fn imprecise_somatic_median_is_ambiguous() {
    let p = LongGqParams::DEFAULT;
    let somatic = |sd: f64, n: u32| {
        let mut a = allele(69);
        a.somatic_sd = Some(sd);
        a.spread = Some(UnitSpread {
            min: 59,
            q1: 66,
            q3: 72,
            max: 77,
            support: n,
        });
        [allele(23), a]
    };
    // HTT somatic 27/72 -> 27/73: HiFi SOM_SD 2.52 over 43 reads, ONT 2.92 over 54.
    assert_eq!(p.flags(&somatic(2.52, 43), &[], &[3]), [SOMATIC_SE_FLAG]);
    assert_eq!(p.flags(&somatic(2.92, 54), &[], &[3]), [SOMATIC_SE_FLAG]);
    // A mild spread over many reads pins the median.
    assert_eq!(p.flags(&somatic(1.0, 400), &[], &[3]), Vec::<&str>::new());
}

#[test]
fn impure_mixed_period_allele_is_ambiguous() {
    // Off by default; opted in here to pin the rule.
    let p = LongGqParams {
        mixed_period_impure_units: 1.0,
        ..LongGqParams::DEFAULT
    };
    let dm2 = |repcn: u32, mc: Vec<u32>, ap: f64| {
        let mut a = allele(repcn);
        a.motif_counts = mc;
        a.purity = Some(ap);
        a
    };
    let lens = [4, 4, 2];
    // DM2 caller arm 42/770 -> 42/771: 25 of 781 units unexplained, CAGG/CAGA next to CA.
    let long = dm2(781, vec![688, 73, 20], 0.968);
    let short = dm2(51, vec![21, 12, 18], 0.988);
    assert_eq!(
        p.flags(&[short.clone(), long], &[], &lens),
        [MIXED_MOTIF_FLAG]
    );
    // The short allele alone (< 1 unexplained unit) and a pure GAA/GAAGGA allele stay uncapped.
    assert_eq!(
        p.flags(&[short.clone(), short], &[], &lens),
        Vec::<&str>::new()
    );
    let fxn = dm2(99, vec![90, 9], 1.0);
    assert_eq!(
        p.flags(&[fxn.clone(), fxn], &[], &[3, 6]),
        Vec::<&str>::new()
    );
    // One motif length (FMR1 CGG with AGG) is not mixed, however impure.
    let fmr1 = dm2(1334, vec![1300, 34], 0.979);
    assert_eq!(p.flags(&[fmr1], &[], &[3, 3]), Vec::<&str>::new());
}

#[test]
fn mixed_period_cap_is_off_by_default() {
    let mut long = allele(781);
    long.motif_counts = vec![688, 73, 20];
    long.purity = Some(0.968);
    assert_eq!(
        LongGqParams::DEFAULT.flags(&[long], &[], &[4, 4, 2]),
        Vec::<&str>::new()
    );
}

#[test]
fn rules_reject_out_of_range_knobs() {
    let ok = |p: LongGqParams| p.rules().iter().all(|&(_, v)| v);
    assert!(ok(LongGqParams::DEFAULT));
    assert!(!ok(LongGqParams {
        hom_one_sided_share: 1.5,
        ..LongGqParams::DEFAULT
    }));
    assert!(!ok(LongGqParams {
        somatic_max_median_se: 0.0,
        ..LongGqParams::DEFAULT
    }));
    assert!(!ok(LongGqParams {
        mixed_period_impure_units: -1.0,
        ..LongGqParams::DEFAULT
    }));
    assert!(!ok(LongGqParams {
        size_tolerance_frac: 1.5,
        ..LongGqParams::DEFAULT
    }));
}

#[test]
fn size_gq_caps_long_read_gq_by_allele_ci_width() {
    // L6, fit on iter-003 ONT wgs rows (n=500): wrong share by widest allele 95% CI (units)
    // 0: .03, 1-5: ~.07, 6: .53, >=7: ~.85. GQ = phred(wrong share), not the BIC margin (99).
    assert_eq!(size_gq([0, 0]), 15);
    assert_eq!(size_gq([0, 3]), 11);
    assert_eq!(size_gq([6]), 3);
    assert_eq!(size_gq([0, 40]), 1);
    assert_eq!(size_gq([]), 15);
}

/// #83: a CI width counts in tolerances of `max(1, floor(0.05 * REPCN))` units, so a 1000-unit
/// allele +-4 is sized (`GQ` 15) and a 13-unit one keeps the exact-unit `GQ`.
#[test]
fn size_gq_counts_ci_width_in_size_tolerances() {
    let p = LongGqParams::DEFAULT;
    let ci = |repcn, lo, hi| CalledAllele {
        ci_lo: lo,
        ci_hi: hi,
        alt_seq: Some(b"CTG".to_vec()),
        spread: UnitSpread::from_sorted(&[lo, repcn, hi]),
        ..allele(repcn)
    };
    assert_eq!(
        p.tolerant_size_gq(&[ci(13, 13, 13), ci(1000, 996, 1005)]),
        15
    );
    assert_eq!(p.tolerant_size_gq(&[ci(1000, 900, 1150)]), 11);
    assert_eq!(p.tolerant_size_gq(&[ci(1000, 700, 1300)]), 1);
    assert_eq!(p.tolerant_size_gq(&[ci(500, 495, 524)]), 11);
    // Under 40 units the tolerance is one unit: unchanged.
    assert_eq!(p.tolerant_size_gq(&[ci(39, 36, 43)]), 1);
    assert_eq!(p.tolerant_size_gq(&[ci(39, 38, 40)]), 11);
    let off = LongGqParams {
        size_tolerance_frac: 0.0,
        ..p
    };
    assert_eq!(off.tolerant_size_gq(&[ci(1000, 996, 1005)]), 1);
    // A censored-read size is a bound, a somatic one a spread's median: one unit.
    let bound = CalledAllele {
        spread: None,
        ..ci(1000, 996, 1005)
    };
    let somatic = CalledAllele {
        somatic_sd: Some(40.0),
        ..ci(1000, 996, 1005)
    };
    assert_eq!(p.tolerant_size_gq(&[bound]), 1);
    assert_eq!(p.tolerant_size_gq(&[somatic]), 1);
    let germline = CalledAllele {
        somatic_sd: Some(0.0),
        ..ci(1000, 996, 1005)
    };
    assert_eq!(p.tolerant_size_gq(&[germline]), 15);
}
