use super::*;
use crate::catalog::load_pack_json;
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::fragment::FlankingPartialFrag;
use crate::genotype::params::ShortModelParams;
use crate::genotype::short_grid::select_active_branches;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const PACK: &str = include_str!("../../tests/fixtures/opdm_tbc1d7_pure_ccg_pack.json");

fn active(
    frags: &ClassifiedFragments,
    pooled: &[(&[u8], u32)],
    min_reads: usize,
) -> Result<Vec<String>, Box<dyn std::error::Error>> {
    let locus = load_pack_json(PACK, "hg38")?;
    let mut branches = select_active_branches(&locus, frags, &ShortModelParams::default());
    let alloc = AllocatedIrrEvidence {
        extra_counts: pooled.iter().map(|(m, c)| (m.to_vec(), *c)).collect(),
        capture_efficiency: 1.0,
    };
    retain_shown(&mut branches, (&locus, frags, &alloc), (min_reads, tol()));
    Ok(branches.into_iter().map(|b| b.branch_id).collect())
}

/// The in-repeat mismatch share the default params tolerate.
fn tol() -> f64 {
    1.0 - ShortModelParams::default().anchored_irr_min_purity
}

fn partial(branch_id: &str) -> FlankingPartialFrag {
    FlankingPartialFrag {
        ev: None,
        min_units: 10,
        overhang_bp: 30,
        mapq: 60,
        branch_id: branch_id.to_owned(),
        segments: Vec::new(),
        far_llrs: Vec::new(),
        closes_count: false,
        crosses_literal: false,
        branch_lns: Vec::new(),
        class_fit: Vec::new(),
        units: Vec::new(),
        unique_anchor: true,
        open_end: None,
        from_seg0: true,
    }
}

/// No read shows `pure_ccg`: only the default is entertained.
#[test]
fn weight_zero_class_without_reads_is_dropped() -> TestResult {
    let got = active(&ClassifiedFragments::default(), &[], 1)?;
    assert_eq!(got, vec!["default".to_owned()]);
    Ok(())
}

/// Reads decoded on the class keep it once they reach `opt_in_class_min_reads`; default-decoded
/// reads never do.
#[test]
fn class_reads_keep_the_class() -> TestResult {
    let mut frags = ClassifiedFragments {
        flanking_partials: vec![partial("pure_ccg"), partial("default")],
        ..ClassifiedFragments::default()
    };
    assert_eq!(active(&frags, &[], 1)?, vec!["default", "pure_ccg"]);
    assert_eq!(active(&frags, &[], 2)?, vec!["default"]);
    frags.flanking_partials.push(partial("pure_ccg"));
    assert_eq!(active(&frags, &[], 2)?, vec!["default", "pure_ccg"]);
    Ok(())
}

/// In-repeat pairs show an opt-in class only in a motif no weighted class has (ws-20): `CCG`
/// pairs fit the default's `CCG` body as well as `pure_ccg`, so they kept it on every
/// `TBC1D7` expansion (sim tune 30/500: `CLASS_UNRESOLVED`, short allele 34). An
/// `AAGGG` class beside the default does take its own motif's pairs; another motif's do not.
#[test]
fn only_own_motif_irrs_keep_the_class() -> TestResult {
    let frags = ClassifiedFragments::default();
    assert_eq!(active(&frags, &[(b"CCG", 2)], 1)?, vec!["default"]);
    let mut pack: serde_json::Value = serde_json::from_str(PACK)?;
    pack["units"]["AAGGG"] = "AAGGG".into();
    pack["allele_classes"][0]["segments"] = serde_json::json!([{
        "id": "body", "kind": "repeat",
        "chain": {"start": {"AAGGG": 1.0}, "transitions": {"AAGGG": {"AAGGG": 1.0}},
                  "end_states": ["AAGGG"]},
        "length": {"kind": "uniform", "min": 1, "max": 60}
    }]);
    let locus = load_pack_json(&pack.to_string(), "hg38")?;
    let kept = |motif: &[u8]| {
        let mut branches = select_active_branches(&locus, &frags, &ShortModelParams::default());
        let alloc = AllocatedIrrEvidence {
            extra_counts: [(motif.to_vec(), 2)].into_iter().collect(),
            capture_efficiency: 1.0,
        };
        retain_shown(&mut branches, (&locus, &frags, &alloc), (2, tol()));
        branches.len()
    };
    assert_eq!(kept(b"AAGGG"), 2);
    assert_eq!(kept(b"CCG"), 1);
    assert_eq!(kept(b"AGG"), 1);
    Ok(())
}

/// A class motif within in-repeat mismatch tolerance of a weighted class's unit is no own
/// motif (ws-31: `RCPS_EIF4A3` `C` is `A` with one substitution, so `A`-allele pairs kept
/// `c_expanded`): `CCGCAG` is one base off the default's `CCGCTG` (tolerance 0.2 x 6 bp).
#[test]
fn near_default_motif_irrs_do_not_keep_the_class() -> TestResult {
    let frags = ClassifiedFragments::default();
    let mut pack: serde_json::Value = serde_json::from_str(PACK)?;
    pack["units"]["CCGCAG"] = "CCGCAG".into();
    pack["allele_classes"][0]["segments"] = serde_json::json!([{
        "id": "body", "kind": "repeat",
        "chain": {"start": {"CCGCAG": 1.0}, "transitions": {"CCGCAG": {"CCGCAG": 1.0}},
                  "end_states": ["CCGCAG"]},
        "length": {"kind": "uniform", "min": 1, "max": 60}
    }]);
    let locus = load_pack_json(&pack.to_string(), "hg38")?;
    let kept = |tol: f64| {
        let mut branches = select_active_branches(&locus, &frags, &ShortModelParams::default());
        let alloc = AllocatedIrrEvidence {
            extra_counts: [(crate::seq::canonical_motif(b"CCGCAG"), 2)]
                .into_iter()
                .collect(),
            capture_efficiency: 1.0,
        };
        retain_shown(&mut branches, (&locus, &frags, &alloc), (2, tol));
        branches.len()
    };
    assert_eq!(kept(tol()), 1);
    assert_eq!(kept(0.1), 2, "one mismatch in 6 bp exceeds a 0.1 share");
    Ok(())
}

/// Motif-gated loci (ws-15 `class_motif`: FAME, RFC1) take their classes from motif reads
/// after the call: their weight-0 branches stay in the posterior as before.
#[test]
fn motif_gated_classes_are_left_to_class_motif() -> TestResult {
    let pack = include_str!("../../../../packs/FAME1_SAMD12/pack.json");
    let locus = load_pack_json(pack, "hg38")?;
    assert!(
        locus
            .clinical
            .as_ref()
            .is_some_and(crate::clinical::ClinicalSpec::motif_gated)
    );
    let frags = ClassifiedFragments::default();
    let p = ShortModelParams::default();
    let mut branches = select_active_branches(&locus, &frags, &p);
    let n = branches.len();
    let alloc = AllocatedIrrEvidence {
        extra_counts: std::collections::BTreeMap::new(),
        capture_efficiency: 1.0,
    };
    retain_shown(&mut branches, (&locus, &frags, &alloc), (1, tol()));
    assert!(n > 1);
    assert_eq!(branches.len(), n);
    Ok(())
}

/// An enclosing read that a same-motif opt-in class fits at least as well as the default shows
/// it, even when the read's best decode is credited to the default (SCA1 pure `(CTG)38`, sim
/// v5.3/v5.4 tune `t2t-SCA1_ATXN1` sweep-0007: the class carried the uninterrupted 38 allele).
#[test]
fn reads_the_class_fits_as_well_show_it() -> TestResult {
    use crate::automaton::{DecompScratch, decompose_slice_with_branches};
    use crate::genotype::fragment::EnclosingFrag;
    let pack = include_str!("../../../../packs/SCA1_ATXN1/pack.json");
    let locus = load_pack_json(pack, "hg38")?;
    let seq = b"CTG".repeat(38);
    let mut scratch = DecompScratch::default();
    let (best_decomp, branch_decomps) =
        decompose_slice_with_branches(&locus, &seq, None, false, &mut scratch);
    let read = EnclosingFrag {
        repeat_seq: seq.clone(),
        repeat_qual: vec![30; seq.len()],
        eff_read_len: 150,
        min_anchor_bp: 20,
        mapq: 60,
        outer_ref_span: None,
        best_decomp,
        branch_decomps,
        fit_norm_ln: 0.0,
        ev: None,
        run_alt: None,
        read_reverse: false,
        flank_span_bp: None,
    };
    let frags = ClassifiedFragments {
        enclosing: vec![read],
        ..ClassifiedFragments::default()
    };
    let p = ShortModelParams::default();
    let mut branches = select_active_branches(&locus, &frags, &p);
    let alloc = AllocatedIrrEvidence {
        extra_counts: std::collections::BTreeMap::new(),
        capture_efficiency: 1.0,
    };
    retain_shown(&mut branches, (&locus, &frags, &alloc), (1, tol()));
    let ids: Vec<String> = branches.into_iter().map(|b| b.branch_id).collect();
    assert!(ids.iter().any(|i| i == "pure_mutable_normal"), "{ids:?}");
    Ok(())
}

/// SCA1 tails of `(CTG)n` (`cat`: `(CTG)14 CAT (CTG)n`) on `locus`, decoded as
/// `partial_from_tail` does.
fn sca1_tails(locus: &LocusSpec, units: &[usize], cat: bool) -> Vec<FlankingPartialFrag> {
    use crate::automaton::{DecompScratch, decompose_slice_with_branches};
    let mut scratch = DecompScratch::default();
    let mut tail = |n: usize| {
        let head = if cat {
            [b"CTG".repeat(14), b"ATG".to_vec()].concat()
        } else {
            Vec::new()
        };
        let seq = [head, b"CTG".repeat(n)].concat();
        let (dec, fits) = decompose_slice_with_branches(locus, &seq, None, true, &mut scratch);
        FlankingPartialFrag {
            branch_lns: fits.iter().map(|d| d.map(|x| x.1)).collect(),
            ..partial(&dec.branch_id)
        }
    };
    units.iter().map(|&n| tail(n)).collect()
}

/// Partials past the default's `CAT` show SCA1 `pure` once `partial_class_min_reads` agree
/// (ws-28: pure 44-50 in 150 bp reads had no enclosing read and fell to the default), and
/// `CAT` tails show the default over `pure`; tails short of the interruption, or too few long
/// ones, show nothing.
#[test]
fn long_class_partials_show_the_class() -> TestResult {
    let locus = load_pack_json(
        include_str!("../../../../packs/SCA1_ATXN1/pack.json"),
        "hg38",
    )?;
    let p = ShortModelParams::default();
    let shown = |pure: &[usize], cat: &[usize]| {
        let mut tails = sca1_tails(&locus, pure, false);
        tails.extend(sca1_tails(&locus, cat, true));
        let mut frags = ClassifiedFragments {
            flanking_partials: tails,
            ..ClassifiedFragments::default()
        };
        let mut branches = select_active_branches(&locus, &frags, &p);
        let alloc = AllocatedIrrEvidence {
            extra_counts: std::collections::BTreeMap::new(),
            capture_efficiency: 1.0,
        };
        retain_shown(&mut branches, (&locus, &frags, &alloc), (1, tol()));
        mark_class_partials(&mut frags, &branches, &locus, &p);
        (frags.flanking_partials.iter())
            .map(|f| !f.class_fit.is_empty())
            .collect::<Vec<_>>()
    };
    let five = [true, true, true, true, false];
    assert_eq!(shown(&[30, 34, 40, 44, 8], &[]), five);
    assert_eq!(shown(&[30, 40, 44, 8], &[]), [false; 4]);
    assert_eq!(shown(&[8, 10, 12, 12], &[]), [false; 4]);
    assert_eq!(shown(&[8], &[2, 5, 8, 12]), [false, true, true, true, true]);
    Ok(())
}
