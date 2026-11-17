//! The lrgap wrong-`PASS` cases (WS-LR-8), as reads and alleles, and their correct neighbours.

use super::LongGqParams;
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
        assert_eq!(p.cap(&hom(c), &hist, &[3]), 9, "{hist:?}");
    }
    // Real HG002 ONT HOXA13-II hom 14 and a symmetric ONT spread stay uncapped; so does a het.
    let hg002 = units(&[(12, 2), (13, 1), (14, 25), (15, 2)]);
    assert_eq!(p.cap(&hom(14), &hg002, &[3]), u32::MAX);
    let sym = units(&[(40, 8), (41, 14), (42, 8)]);
    assert_eq!(p.cap(&hom(41), &sym, &[3]), u32::MAX);
    let het = units(&[(40, 11), (41, 16)]);
    assert_eq!(p.cap(&[allele(40), allele(41)], &het, &[3]), u32::MAX);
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
    assert_eq!(p.cap(&somatic(2.52, 43), &[], &[3]), 9);
    assert_eq!(p.cap(&somatic(2.92, 54), &[], &[3]), 9);
    // A mild spread over many reads pins the median.
    assert_eq!(p.cap(&somatic(1.0, 400), &[], &[3]), u32::MAX);
}

#[test]
fn impure_mixed_period_allele_is_ambiguous() {
    let p = LongGqParams::DEFAULT;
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
    assert_eq!(p.cap(&[short.clone(), long], &[], &lens), 9);
    // The short allele alone (< 1 unexplained unit) and a pure GAA/GAAGGA allele stay uncapped.
    assert_eq!(p.cap(&[short.clone(), short], &[], &lens), u32::MAX);
    let fxn = dm2(99, vec![90, 9], 1.0);
    assert_eq!(p.cap(&[fxn.clone(), fxn], &[], &[3, 6]), u32::MAX);
    // One motif length (FMR1 CGG with AGG) is not mixed, however impure.
    let fmr1 = dm2(1334, vec![1300, 34], 0.979);
    assert_eq!(p.cap(&[fmr1], &[], &[3, 3]), u32::MAX);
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
}
