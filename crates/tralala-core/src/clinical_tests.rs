use super::{Band, ClassClinical, ClinicalSpec, zygosity};

fn band(label: &str, min: u32, max: Option<u32>) -> Band {
    Band {
        label: label.to_owned(),
        min,
        max,
    }
}

fn class(id: &str, label: Option<&str>, bands: Vec<Band>) -> ClassClinical {
    ClassClinical {
        id: id.to_owned(),
        label: label.map(str::to_owned),
        bands,
        min_units: None,
        motifs: Vec::new(),
        motif_geometry: None,
        absence_geometry: None,
        motif_ranges: Vec::new(),
    }
}

/// SCA1 at sim b4695a4: interrupted default 6-44 normal / >=45 uncertain; pure classes banded.
fn sca1() -> ClinicalSpec {
    let pure = || {
        vec![
            band("normal", 6, Some(35)),
            band("intermediate", 36, Some(38)),
            band("pathogenic", 39, None),
        ]
    };
    ClinicalSpec {
        bands: vec![band("normal", 6, Some(44)), band("uncertain", 45, None)],
        classes: vec![
            class("pure", Some("pathogenic"), pure()),
            class("pure_mutable_normal", None, pure()),
        ],
        zygosity_rule: Some("monoallelic".to_owned()),
        risk_zygosity_rule: None,
    }
}

#[expect(
    clippy::unnecessary_wraps,
    reason = "bands are Option<String>; keeps asserts short"
)]
fn b(s: &str) -> Option<String> {
    Some(s.to_owned())
}

#[test]
fn resolved_class_uses_class_bands_else_ranges() {
    let s = sca1();
    assert_eq!(
        s.allele_band("default", true, 30, (30, 30)),
        (b("normal"), false)
    );
    assert_eq!(
        s.allele_band("default", true, 50, (50, 50)),
        (b("uncertain"), false)
    );
    assert_eq!(
        s.allele_band("pure", true, 37, (37, 37)),
        (b("intermediate"), false)
    );
    assert_eq!(
        s.allele_band("pure", true, 40, (40, 40)),
        (b("pathogenic"), false)
    );
}

#[test]
fn ci_across_a_boundary_is_uncertain() {
    assert_eq!(
        sca1().allele_band("pure", true, 35, (34, 37)),
        (b("uncertain"), false)
    );
}

#[test]
fn unresolved_class_reports_worst_plausible_band_and_flags() {
    // SCA1 at 50 with an unseen class: pathogenic if pure, flagged (design §4.9 example).
    assert_eq!(
        sca1().allele_band("default", false, 50, (50, 50)),
        (b("pathogenic"), true)
    );
}

#[test]
fn label_only_classes_and_benign_demotion() {
    let rfc1 = ClinicalSpec {
        bands: Vec::new(),
        classes: vec![
            class("AAGGG_exp", Some("pathogenic"), Vec::new()),
            class("AAAAG_exp", Some("benign"), Vec::new()),
            class("AAAGG_exp", Some("uncertain"), Vec::new()),
        ],
        zygosity_rule: Some("biallelic".to_owned()),
        risk_zygosity_rule: None,
    };
    assert_eq!(
        rfc1.allele_band("AAGGG_exp", true, 400, (380, 420)).0,
        b("pathogenic")
    );
    assert_eq!(
        rfc1.allele_band("AAAAG_exp", true, 400, (380, 420)).0,
        b("normal")
    );
    assert_eq!(
        rfc1.allele_band("AAAGG_exp", true, 400, (380, 420)).0,
        b("uncertain")
    );
    // ponytail: a default class with no bands and no label has no band; see LEDGER (RFC1).
    assert_eq!(rfc1.allele_band("default", true, 11, (11, 11)).0, None);
    let frda = ClinicalSpec {
        bands: vec![band("normal", 5, Some(33)), band("pathogenic", 66, None)],
        classes: vec![class("gaagga_nonpathogenic", Some("benign"), Vec::new())],
        zygosity_rule: Some("biallelic".to_owned()),
        risk_zygosity_rule: None,
    };
    assert_eq!(
        frda.allele_band("gaagga_nonpathogenic", true, 200, (190, 210))
            .0,
        b("normal")
    );
}

#[test]
fn zygosity_follows_rule_ploidy_and_uncertainty() {
    let (p, n, u) = (b("pathogenic"), b("normal"), b("uncertain"));
    assert_eq!(
        zygosity((Some("monoallelic"), None), &[n.clone(), p.clone()], 2),
        Some("affected")
    );
    assert_eq!(
        zygosity((Some("monoallelic"), None), &[n.clone(), n.clone()], 2),
        Some("unaffected")
    );
    assert_eq!(
        zygosity((Some("monoallelic"), None), &[n.clone(), u.clone()], 2),
        Some("inconclusive")
    );
    assert_eq!(
        zygosity((Some("biallelic"), None), &[n.clone(), p.clone()], 2),
        Some("carrier")
    );
    assert_eq!(
        zygosity((Some("biallelic"), None), &[p.clone(), p.clone()], 2),
        Some("affected")
    );
    assert_eq!(
        zygosity((Some("biallelic"), None), &[p.clone(), u], 2),
        Some("inconclusive")
    );
    assert_eq!(
        zygosity((Some("biallelic"), None), &[p], 1),
        Some("affected")
    );
    assert_eq!(zygosity((None, None), &[n], 2), None);
}

#[test]
fn reduced_penetrance_alleles_make_at_risk_not_carrier() {
    // GeneReviews NBK1281:0023: a borderline (44-65) + full-penetrance FXN compound
    // heterozygote "may develop LOFA or VLOFA" — not a carrier (maintainer decision 2026-11-15).
    let (p, n, r) = (b("pathogenic"), b("normal"), b("reduced_penetrance"));
    assert_eq!(
        zygosity((Some("biallelic"), None), &[r.clone(), p.clone()], 2),
        Some("at_risk")
    );
    assert_eq!(
        zygosity((Some("biallelic"), None), &[r.clone(), r.clone()], 2),
        Some("at_risk")
    );
    assert_eq!(
        zygosity((Some("biallelic"), None), &[r.clone(), n.clone()], 2),
        Some("carrier")
    );
    assert_eq!(
        zygosity((Some("monoallelic"), None), &[n.clone(), r.clone()], 2),
        Some("at_risk")
    );
    assert_eq!(
        zygosity((Some("biallelic"), None), &[p.clone(), p], 2),
        Some("affected")
    );
    assert_eq!(
        zygosity((Some("monoallelic"), None), &[n.clone(), n], 2),
        Some("unaffected")
    );
}

/// GLS: glutaminase deficiency is biallelic (>= 680 units), but one highly expanded allele is a
/// dominant, low-penetrance kidney/liver risk (Hujoel et al., Nature 2026). With a monoallelic
/// risk rule, a single risk or pathogenic allele is `at_risk`; two pathogenic stay `affected`.
#[test]
fn monoallelic_risk_rule_under_a_biallelic_disease() {
    let (n, r, p) = (b("normal"), b("risk"), b("pathogenic"));
    let gls = (Some("biallelic"), Some("monoallelic"));
    assert_eq!(zygosity(gls, &[n.clone(), r.clone()], 2), Some("at_risk"));
    assert_eq!(zygosity(gls, &[n.clone(), p.clone()], 2), Some("at_risk"));
    assert_eq!(zygosity(gls, &[p.clone(), p.clone()], 2), Some("affected"));
    assert_eq!(
        zygosity(gls, &[n.clone(), n.clone()], 2),
        Some("unaffected")
    );
    // Without the risk rule the old biallelic behaviour holds: one risk allele is a carrier.
    assert_eq!(
        zygosity((Some("biallelic"), None), &[n, r], 2),
        Some("carrier")
    );
}

/// Issue #32 (maintainer decision): premutation alleles (FXTAS/FXPOI and expansion risk) count as
/// risk alleles, so an FMR1 30/95 or a hemizygous 95 is `at_risk`, not `unaffected`.
#[test]
fn premutation_alleles_count_as_at_risk() {
    let (n, pm, p) = (b("normal"), b("premutation"), b("pathogenic"));
    let mono = (Some("monoallelic"), None);
    let bi = (Some("biallelic"), None);
    assert_eq!(zygosity(mono, &[n.clone(), pm.clone()], 2), Some("at_risk"));
    assert_eq!(
        zygosity(mono, std::slice::from_ref(&pm), 1),
        Some("at_risk")
    );
    assert_eq!(zygosity(mono, &[n.clone(), p.clone()], 2), Some("affected"));
    assert_eq!(zygosity(mono, &[pm.clone(), p], 2), Some("affected"));
    assert_eq!(zygosity(bi, &[n, pm.clone()], 2), Some("carrier"));
    assert_eq!(zygosity(bi, &[pm.clone(), pm], 2), Some("at_risk"));
}

/// ws-13: FAME1 is motif-gated (no length bands); its pathogenic class is a TGAAA insertion of
/// at least 27 counted units. An unresolved 2-unit allele (CI 0-87 from 2 exome reads) must not
/// take that class's band: only classes whose minimum length fits under the CI's upper end count.
#[test]
fn unresolved_class_ignores_classes_longer_than_the_allele_can_be() {
    let mut patho = class("pathogenic_canonical", Some("pathogenic"), Vec::new());
    patho.min_units = Some(27);
    let spec = ClinicalSpec {
        bands: Vec::new(),
        classes: vec![patho],
        zygosity_rule: Some("monoallelic".to_owned()),
        risk_zygosity_rule: None,
    };
    let (band, unresolved) = spec.allele_band("default", false, 2, (0, 20));
    assert!(unresolved);
    assert_ne!(
        band.as_deref(),
        Some("pathogenic"),
        "a 2-unit allele cannot be the 27+ class"
    );
    let (band, _) = spec.allele_band("default", false, 2, (0, 87));
    assert_eq!(
        band.as_deref(),
        Some("pathogenic"),
        "a CI reaching 87 still could be"
    );
}

/// ws-13: the worst band of an unresolved, class-ambiguous allele is reported, but the call is
/// `inconclusive`, not `affected` (FAME1 2/2 at CI 0-87 from 2 exome reads in 21/206 controls).
#[test]
fn class_ambiguous_worst_band_is_inconclusive_not_affected() {
    let mut patho = class("pathogenic_canonical", Some("pathogenic"), Vec::new());
    patho.min_units = Some(27);
    let spec = ClinicalSpec {
        bands: Vec::new(),
        classes: vec![patho],
        zygosity_rule: Some("monoallelic".to_owned()),
        risk_zygosity_rule: None,
    };
    let al = |repcn: u32, hi: u32, resolved: bool| crate::genotype::CalledAllele {
        repcn,
        ci_lo: 0,
        ci_hi: hi,
        allele_bp: 5 * repcn,
        motif_counts: vec![repcn],
        branch_id: "default".to_owned(),
        alt_seq: None,
        class_resolved: resolved,
        purity: None,
        somatic_sd: None,
        cpg_meth: None,
        spread: None,
        km_sized: false,
    };
    let (bands, zyg, unres) = super::locus_fields(&spec, &[al(2, 87, false), al(2, 87, false)], 2);
    assert!(unres);
    assert_eq!(
        bands[0].as_deref(),
        Some("pathogenic"),
        "the worst band stays as a warning"
    );
    assert_eq!(zyg, Some("inconclusive"));
}

/// Review ws-13 #3: a resolved pathogenic allele decides a monoallelic call whatever the other,
/// class-ambiguous allele is, so the call stays `affected`.
#[test]
fn ambiguous_allele_that_decides_nothing_keeps_the_status() {
    let mut patho = class("pathogenic_canonical", Some("pathogenic"), Vec::new());
    patho.min_units = Some(27);
    let spec = ClinicalSpec {
        bands: Vec::new(),
        classes: vec![patho],
        zygosity_rule: Some("monoallelic".to_owned()),
        risk_zygosity_rule: None,
    };
    let al = |repcn: u32, hi: u32, resolved: bool, branch: &str| crate::genotype::CalledAllele {
        repcn,
        ci_lo: repcn,
        ci_hi: hi,
        allele_bp: 5 * repcn,
        motif_counts: vec![repcn],
        branch_id: branch.to_owned(),
        alt_seq: None,
        class_resolved: resolved,
        purity: None,
        somatic_sd: None,
        cpg_meth: None,
        spread: None,
        km_sized: false,
    };
    let alleles = [
        al(2, 87, false, "default"),
        al(400, 400, true, "pathogenic_canonical"),
    ];
    let (_, zyg, _) = super::locus_fields(&spec, &alleles, 2);
    assert_eq!(zyg, Some("affected"));
}

/// ws-15: a motif-gated pack (FAME: no length bands, a class defined by a motif the default
/// lacks) calls its default class `normal` at any length; only the class motif is pathogenic.
#[test]
fn motif_gated_default_class_is_normal_at_any_length() {
    let mut patho = class("pathogenic", Some("pathogenic"), Vec::new());
    patho.motifs = vec![b"AAATG".to_vec()];
    let spec = ClinicalSpec {
        bands: Vec::new(),
        classes: vec![patho],
        zygosity_rule: Some("monoallelic".to_owned()),
        risk_zygosity_rule: None,
    };
    assert!(spec.motif_gated());
    assert_eq!(
        spec.allele_band("default", true, 21, (21, 21)).0,
        b("normal")
    );
    assert_eq!(
        spec.allele_band("default", true, 700, (600, 800)).0,
        b("normal")
    );
    let n = b("normal");
    let p = spec.allele_band("pathogenic", true, 700, (600, 800)).0;
    assert_eq!(
        zygosity((Some("monoallelic"), None), &[n.clone(), n], 2),
        Some("unaffected")
    );
    assert_eq!(p, b("pathogenic"));
}

/// Review ws-15 #6: a motif-gated minority of no shown class is the default: `MOSAIC_NORMAL`.
#[test]
fn motif_gated_mosaic_minority_takes_its_given_class() {
    let mut patho = class("pathogenic", Some("pathogenic"), Vec::new());
    patho.motifs = vec![b"AAATG".to_vec()];
    patho.min_units = Some(27);
    let spec = ClinicalSpec {
        bands: Vec::new(),
        classes: vec![patho],
        zygosity_rule: Some("monoallelic".to_owned()),
        risk_zygosity_rule: None,
    };
    assert_eq!(
        super::mosaic_flag(&spec, "default", 300),
        Some(("MOSAIC_NORMAL".to_owned(), false))
    );
}

/// ws-15 round 6 (repo `CANVAS_RFC1`): only-normal `ranges.bands` plus a class motif the default
/// lacks is motif-gated; the default allele takes `ranges.bands`, past them a benign class of the
/// default's own motif (`AAAAG_exp`); a pathogenic length band is never motif-gated.
#[test]
fn normal_only_bands_with_class_motifs_are_motif_gated() {
    let mut patho = class("AAGGG_exp", Some("pathogenic"), Vec::new());
    patho.motifs = vec![b"AAGGG".to_vec()];
    let benign = class("AAAAG_exp", Some("benign"), Vec::new());
    let mut spec = ClinicalSpec {
        bands: vec![band("normal", 1, Some(11))],
        classes: vec![benign, patho],
        zygosity_rule: Some("biallelic".to_owned()),
        risk_zygosity_rule: None,
    };
    assert!(spec.motif_gated());
    assert_eq!(spec.allele_band("default", true, 8, (8, 8)).0, b("normal"));
    assert_eq!(
        spec.allele_band("default", true, 200, (190, 210)).0,
        b("normal")
    );
    spec.classes.remove(0);
    assert_eq!(
        spec.allele_band("default", true, 200, (190, 210)).0,
        b("uncertain")
    );
    spec.bands.push(band("pathogenic", 50, None));
    assert!(!spec.motif_gated());
}

/// Regression (#3b): when uncertain alleles could still make the sample `affected`, `zygosity`
/// must report `inconclusive`, not `at_risk`.
#[test]
fn uncertain_allele_that_could_reach_affected_is_inconclusive_not_at_risk() {
    let (p, pm, u) = (b("pathogenic"), b("premutation"), b("uncertain"));
    let gls = (Some("biallelic"), Some("monoallelic"));
    assert_eq!(zygosity(gls, &[p, u.clone()], 2), Some("inconclusive"));
    let mono = (Some("monoallelic"), None);
    assert_eq!(zygosity(mono, &[pm, u], 2), Some("inconclusive"));
}
