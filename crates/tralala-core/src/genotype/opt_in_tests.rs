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
    retain_shown(&mut branches, (&locus, frags, &alloc), min_reads);
    Ok(branches.into_iter().map(|b| b.branch_id).collect())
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
        units: Vec::new(),
        unique_anchor: true,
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

/// In-repeat pairs of a class motif show it too (an expansion longer than the insert); another
/// motif's do not.
#[test]
fn class_motif_irrs_keep_the_class() -> TestResult {
    let frags = ClassifiedFragments::default();
    assert_eq!(
        active(&frags, &[(b"CCG", 2)], 2)?,
        vec!["default", "pure_ccg"]
    );
    assert_eq!(active(&frags, &[(b"AGG", 2)], 1)?, vec!["default"]);
    assert_eq!(active(&frags, &[(b"CCG", 0)], 1)?, vec!["default"]);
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
    retain_shown(&mut branches, (&locus, &frags, &alloc), 1);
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
    retain_shown(&mut branches, (&locus, &frags, &alloc), 1);
    let ids: Vec<String> = branches.into_iter().map(|b| b.branch_id).collect();
    assert!(ids.iter().any(|i| i == "pure_mutable_normal"), "{ids:?}");
    Ok(())
}
