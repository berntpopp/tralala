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
