//! `ShortRepeatMutIndex` compilation: empty-read shortcut and hypothesis indices.

use super::*;
use crate::catalog::load_pack_json;
use crate::genotype::{AssayMode, PcrMode, RawReadRecord};
use crate::repeat_mut::{ShortMutEvalEnv, evaluate_short_repeat_mut};

#[test]
fn zero_read_shortcut_matches_full_index_evaluation() -> Result<(), String> {
    let muc1 = load_pack_json(
        include_str!("../../../../packs/ADTKD_MUC1/pack.json"),
        "hg38",
    )
    .map_err(|e| e.to_string())?;
    let mk_env = |reads| ShortMutEvalEnv {
        locus: &muc1,
        reads,
        ploidy: 2,
        assay: AssayMode::Wgs,
        pcr: PcrMode::PcrFree,
        est_units_per_hap: 20.0,
        adapters: crate::genotype::ShortModelParams::default().adapters,
        left_flank: b"ACGTTGCATGACCTAGGTCAGACGTTGCATG",
        ref_repeat: b"",
        novel_floor: (8.0, 4, 8.0),
    };
    let empty = evaluate_short_repeat_mut(&mk_env(&[]));
    // One zero-length read skips the empty-read shortcut and exercises the full slow path.
    let one_blank = [RawReadRecord::default()];
    let slow = evaluate_short_repeat_mut(&mk_env(&one_blank));
    assert_eq!(format!("{empty:?}"), format!("{slow:?}"));
    assert_eq!(empty.hap_depth.to_bits(), slow.hap_depth.to_bits());
    // Cached `repeat_mut_cache` short-circuits `has_empty_read_index` without rebuilding.
    assert!(muc1.repeat_mut_index().is_some());
    assert!(has_empty_read_index(&muc1));
    // Non-frameshift-only locus must not trigger the zero-read shortcut.
    let mut non_fs = muc1.clone();
    non_fs.variant_rules.clear();
    for v in &mut non_fs.variants {
        v.is_frameshift = false;
    }
    assert!(!has_empty_read_index(&non_fs));
    assert!(ShortRepeatMutIndex::compile(&non_fs).is_none());
    // Malformed frameshift variant (out-of-range edit) must not diverge from `compile()`.
    let mut bad_edit = muc1.clone();
    bad_edit.variant_rules.clear();
    bad_edit.variants.retain(|v| v.is_frameshift);
    for v in &mut bad_edit.variants {
        for e in &mut v.edits {
            e.start_1based = 9_999;
        }
    }
    assert!(!has_empty_read_index(&bad_edit));
    assert!(ShortRepeatMutIndex::compile(&bad_edit).is_none());
    let bad_rep = evaluate_short_repeat_mut(&ShortMutEvalEnv {
        locus: &bad_edit,
        ..mk_env(&[])
    });
    assert_eq!(
        bad_rep.status,
        crate::repeat_mut::RepeatMutStatus::default()
    );
    assert_eq!(bad_rep.hap_depth.to_bits(), 0.0_f64.to_bits());
    Ok(())
}

/// A catalogue edit whose mutant unit is another unit of the pack (`X` 59C>A reads as `C`)
/// has no `k`-mer of its own and so no hypothesis: nothing of it stays behind for the next
/// variant, which takes its index.
#[test]
fn edit_without_kmers_leaves_no_roles_to_the_next_hypothesis() -> Result<(), String> {
    let muc1 = load_pack_json(
        include_str!("../../../../packs/ADTKD_MUC1/pack.json"),
        "hg38",
    )
    .map_err(|e| e.to_string())?;
    let want = ShortRepeatMutIndex::compile(&muc1).ok_or("index")?;
    let mut phantom = muc1.clone();
    let mut v = (muc1.variants.iter().find(|v| v.id == "insG"))
        .ok_or("insG")?
        .clone();
    // Sorts before every other single-unit frameshift.
    v.id = "aa_x_to_c".to_owned();
    for e in &mut v.edits {
        (e.start_1based, e.del_len, e.ins) = (59, 1, b"A".to_vec());
    }
    phantom.variants.push(v);
    let got = ShortRepeatMutIndex::compile(&phantom).ok_or("index")?;
    assert_eq!(got.hypotheses.len(), want.hypotheses.len());
    let sorted = |ix: &ShortRepeatMutIndex| {
        let mut v: Vec<_> = (ix.kmer_roles.iter())
            .map(|(km, r)| (*km, format!("{r:?}")))
            .collect();
        v.sort();
        v
    };
    assert_eq!(sorted(&got), sorted(&want));
    assert_eq!(got.head_edits.len(), want.head_edits.len());
    Ok(())
}

/// Regression (#1c): a flank-only unit-1 catalog edit (`kmers.is_empty() && !has_prev`) must
/// register a valid hypothesis index (no OOB panic or leaked `HeadEdit`).
#[test]
fn flank_only_head_edit_compiles_with_valid_hyp_index() -> Result<(), String> {
    let cel = load_pack_json(
        include_str!("../../../../packs/MODY8_CEL/pack.json"),
        "hg38",
    )
    .map_err(|e| e.to_string())?;
    let mut flank_only = cel;
    flank_only.variant_rules.clear();
    for v in &mut flank_only.variants {
        v.allowed_units = vec!["v0".to_owned()];
        v.allowed_indices = Some(vec![1]);
    }
    let idx = ShortRepeatMutIndex::compile(&flank_only).ok_or("expected index")?;
    assert!(!idx.hypotheses.is_empty());
    for e in &idx.head_edits {
        assert!(usize::from(e.hyp_idx) < idx.hypotheses.len());
    }
    for roles in idx.kmer_roles.values() {
        for r in roles {
            if let ShortKmerRole::WildType { hyp_idx, .. }
            | ShortKmerRole::Mutant { hyp_idx, .. }
            | ShortKmerRole::MinusSlip(hyp_idx) = *r
            {
                assert!(usize::from(hyp_idx) < idx.hypotheses.len());
            }
        }
    }
    Ok(())
}
