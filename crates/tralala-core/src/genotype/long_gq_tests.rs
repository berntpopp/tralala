//! The lrgap wrong-`PASS` cases (WS-LR-8), as reads and alleles, and their correct neighbours.

use super::{
    HOM_LEAN_FLAG, LongGqParams, MIXED_MOTIF_FLAG, SOMATIC_SE_FLAG, hom_dropout_cap,
    hom_dropout_gq, size_gq_for_width,
};
use crate::automaton::DecompositionResult;
use crate::catalog::{Karyotype, parse_trgt_catalog};
use crate::genotype::long_phase::{SpanningLongObs, phase_diploid_spanning};
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{AssayMode, CalledAllele, TechMode, UnitSpread};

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
    assert!(!ok(LongGqParams {
        hifi_size_gq: [100, 11, 3, 1],
        ..LongGqParams::DEFAULT
    }));
    assert!(!ok(LongGqParams {
        ont_size_gq: [10, 15, 3, 1],
        ..LongGqParams::DEFAULT
    }));
}

#[test]
fn size_gq_caps_long_read_gq_by_allele_ci_width() {
    // L6, fit on iter-003 ONT wgs rows (n=500): wrong share by widest allele 95% CI (units)
    // 0: .03, 1-5: ~.07, 6: .53, >=7: ~.85. GQ = phred(wrong share), not the BIC margin (99).
    let ont = LongGqParams::DEFAULT.ont_size_gq;
    assert_eq!(size_gq_for_width(0, ont), 15);
    assert_eq!(size_gq_for_width(3, ont), 11);
    assert_eq!(size_gq_for_width(6, ont), 3);
    assert_eq!(size_gq_for_width(40, ont), 1);
}

/// #83: a CI width counts in tolerances of `max(1, floor(0.05 * REPCN))` units, so a 1000-unit
/// allele +-4 is sized (`GQ` 15 on ONT) and a 13-unit one keeps the exact-unit `GQ`.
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
    let ont = TechMode::Ont;
    assert_eq!(
        p.tolerant_size_gq(&[ci(13, 13, 13), ci(1000, 996, 1005)], ont, 22),
        15
    );
    assert_eq!(p.tolerant_size_gq(&[ci(1000, 900, 1150)], ont, 22), 11);
    assert_eq!(p.tolerant_size_gq(&[ci(1000, 700, 1300)], ont, 22), 1);
    assert_eq!(p.tolerant_size_gq(&[ci(500, 495, 524)], ont, 22), 11);
    // Under 40 units the tolerance is one unit: unchanged.
    assert_eq!(p.tolerant_size_gq(&[ci(39, 36, 43)], ont, 22), 1);
    assert_eq!(p.tolerant_size_gq(&[ci(39, 38, 40)], ont, 22), 11);
    let off = LongGqParams {
        size_tolerance_frac: 0.0,
        ..p
    };
    assert_eq!(off.tolerant_size_gq(&[ci(1000, 996, 1005)], ont, 22), 1);
    // Somatic allele keeps one-unit tolerance (not 5%).
    let somatic = CalledAllele {
        somatic_sd: Some(40.0),
        ..ci(1000, 996, 1005)
    };
    assert_eq!(p.tolerant_size_gq(&[somatic], ont, 22), 1);
    let germline = CalledAllele {
        somatic_sd: Some(0.0),
        ..ci(1000, 996, 1005)
    };
    assert_eq!(p.tolerant_size_gq(&[germline], ont, 22), 15);
}

fn span_obs(n: usize, repcn: u32, hp: Option<u8>) -> Vec<SpanningLongObs> {
    (0..n)
        .map(|i| SpanningLongObs {
            read_idx: i,
            repeat_seq: b"CAG".repeat(repcn as usize),
            repeat_qual: vec![35; (repcn as usize) * 3],
            decomp: DecompositionResult {
                branch_idx: 0,
                branch_id: "default".to_owned(),
                repcn,
                allele_bp: repcn * 3,
                segment_counts: Vec::new(),
                motif_counts: vec![repcn],
                unit_chain: Vec::new(),
                purity: 1.0,
                ln_likelihood: 0.0,
                detected_variants: Vec::new(),
            },
            unit_spans: Vec::new(),
            hp,
            cpg_meth: None,
            snv_calls: Vec::new(),
            flank_span_bp: None,
            ev: None,
        })
        .collect()
}

fn spanned_allele(repcn: u32, lo: u32, hi: u32, support: u32) -> CalledAllele {
    CalledAllele {
        ci_lo: lo,
        ci_hi: hi,
        alt_seq: Some(b"CAG".repeat(repcn as usize)),
        spread: Some(UnitSpread {
            min: lo,
            q1: repcn,
            q3: repcn,
            max: hi,
            support,
        }),
        ..allele(repcn)
    }
}

fn censored_allele(repcn: u32, ci_hi: u32) -> CalledAllele {
    CalledAllele {
        ci_lo: repcn,
        ci_hi,
        alt_seq: None,
        spread: None,
        ..allele(repcn)
    }
}

#[test]
fn hifi_clean_reaches_high_gq_while_ont_clr_auto_stay_at_15() {
    let p = LongGqParams::DEFAULT;
    let a = spanned_allele(15, 15, 15, 30);
    let alleles = [a.clone(), a];
    let obs = span_obs(30, 15, None);
    let locus = parse_trgt_catalog("chr1\t3000\t3045\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
        .ok()
        .and_then(|mut v| v.pop());
    let Some(locus) = locus else { return };
    let (hifi_gq, flags) = p.apply_caps(60, (&locus, TechMode::HiFi), (&obs, 0), &alleles);
    assert!(hifi_gq >= 30, "30x HiFi clean GQ {hifi_gq} < 30");
    assert_eq!(flags, Vec::<&str>::new());
    for tech in [TechMode::Ont, TechMode::Clr, TechMode::Auto] {
        let (gq, _) = p.apply_caps(60, (&locus, tech), (&obs, 0), &alleles);
        assert!(gq <= 15, "{tech:?} GQ {gq} > 15");
    }
}

#[test]
fn untagged_diploid_hom_capped_by_binomial_dropout_and_uncapped_when_both_hps_seen() {
    let a = spanned_allele(15, 15, 15, 4);
    let hom = [a.clone(), a];
    for (n, want) in [(1, 0), (2, 3), (3, 6), (4, 9), (5, 12)] {
        let obs = span_obs(n, 15, None);
        assert_eq!(hom_dropout_gq(&obs), want, "n={n}");
        assert_eq!(hom_dropout_cap(&obs, &hom), want, "n={n}");
        if (2..=4).contains(&n) {
            assert!(want <= 10);
        }
    }
    // 2x HP=1 + 2x HP=2 proves both copies: no dropout cap.
    let mut tagged = span_obs(2, 15, Some(1));
    tagged.extend(span_obs(2, 15, Some(2)));
    assert_eq!(hom_dropout_gq(&tagged), u32::MAX);
    // All reads on HP=1 only (3 HP1 + 1 HP2) still capped.
    let mut one_hp = span_obs(3, 15, Some(1));
    one_hp.extend(span_obs(1, 15, Some(2)));
    assert_eq!(hom_dropout_gq(&one_hp), 9);
    // Haploid and heterozygous calls are not capped by diploid hom dropout.
    let obs2 = span_obs(2, 15, None);
    assert_eq!(
        hom_dropout_cap(&obs2, &[spanned_allele(15, 15, 15, 2)]),
        u32::MAX
    );
    let het = [spanned_allele(15, 15, 15, 2), spanned_allele(20, 20, 20, 2)];
    assert_eq!(hom_dropout_cap(&obs2, &het), u32::MAX);
}

#[test]
fn censored_alleles_get_explicit_cap_and_no_spanning_never_hits_60() {
    let p = LongGqParams::DEFAULT;
    let norm = spanned_allele(15, 15, 15, 15);
    let exp = censored_allele(400, 900);
    // Diploid normal + LOWER_BOUND_SIZE with supported censored expansion retains GQ >= 20 on HiFi.
    let cap_sup = p.censored_gq_cap(true, 4);
    assert_eq!(cap_sup, 22);
    let gq_hifi = p.tolerant_size_gq(&[norm.clone(), exp.clone()], TechMode::HiFi, cap_sup);
    assert!(
        gq_hifi >= 20 && gq_hifi == 22,
        "HiFi diploid+LB GQ {gq_hifi}"
    );
    let gq_ont = p.tolerant_size_gq(&[norm, exp.clone()], TechMode::Ont, cap_sup);
    assert!(gq_ont <= 15, "ONT diploid+LB GQ {gq_ont}");
    // no_spanning_fallback: 12 for >= 3 censored reads, ambiguous_gq (9) below, NEVER 60!
    let cap_ns3 = p.censored_gq_cap(false, 3);
    assert_eq!(cap_ns3, 12);
    assert_eq!(
        p.tolerant_size_gq(&[exp.clone(), exp.clone()], TechMode::HiFi, cap_ns3),
        12
    );
    let cap_ns2 = p.censored_gq_cap(false, 2);
    assert_eq!(cap_ns2, p.ambiguous_gq);
    assert_eq!(
        p.tolerant_size_gq(&[exp.clone(), exp], TechMode::HiFi, cap_ns2),
        9
    );
    assert_eq!(p.tolerant_size_gq(&[], TechMode::HiFi, 22), 0);
}

#[test]
fn single_read_phase_fallback_is_clamped_and_borderline_het_stays_below_10() {
    let locus = parse_trgt_catalog("chr1\t3000\t3045\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
        .ok()
        .and_then(|mut v| v.pop());
    let Some(locus) = locus else { return };
    let params = ShortModelParams::default();
    let mode = (TechMode::HiFi, AssayMode::Wgs);
    let one = span_obs(1, 15, None);
    let ph1 = phase_diploid_spanning(&one, &locus, Karyotype::Xx, mode, &params);
    assert_eq!(ph1.gq, 0, "1-read diploid phase fallback must not emit 25");

    // Borderline unphased 1-unit split (margin ~ 0) stays GQ < 10 even on HiFi.
    let dm1 = parse_trgt_catalog("chr19\t3000\t3033\tID=DM1;MOTIFS=CAG,CTG;STRUC=(CAG)n\n")
        .ok()
        .and_then(|mut v| v.pop());
    let Some(dm1) = dm1 else { return };
    let mut border = span_obs(15, 11, None);
    border.extend(span_obs(5, 12, None));
    let ph_b = phase_diploid_spanning(&border, &dm1, Karyotype::Xx, mode, &params);
    assert!(ph_b.gq < 10, "borderline HiFi het GQ {} >= 10", ph_b.gq);
    let a11 = spanned_allele(11, 11, 11, 20);
    let (capped_b, _) = p_default().apply_caps(
        ph_b.gq,
        (&dm1, TechMode::HiFi),
        (&border, 0),
        &[a11.clone(), a11],
    );
    assert!(capped_b < 10, "capped borderline HiFi GQ {capped_b} >= 10");
}

fn p_default() -> LongGqParams {
    LongGqParams::DEFAULT
}
