//! A read-less consensus template follows its branch's grammar (ws-31): fixed-length repeat
//! segments keep their length and unvoted units walk the unit chain to an end state.

use std::error::Error;
use std::fs;
use std::path::PathBuf;

use tralala_core::automaton::{
    DecompScratch, build_motif_guided_consensus, decompose_slice_for_branch,
};
use tralala_core::catalog::{LocusSpec, load_pack_json};

type TestResult = Result<(), Box<dyn Error>>;

fn pack(name: &str) -> Result<LocusSpec, Box<dyn Error>> {
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../packs");
    Ok(load_pack_json(
        &fs::read_to_string(p.join(name).join("pack.json"))?,
        "hg38",
    )?)
}

/// `MC` of the read-less template of `units` counted units on branch `id`, decoded on it.
fn template_mc(locus: &LocusSpec, id: &str, units: u32) -> Result<Vec<u32>, Box<dyn Error>> {
    let b = (locus.branches.iter().position(|b| b.id == id)).ok_or("no branch")?;
    let mut scratch = DecompScratch::default();
    let t = build_motif_guided_consensus(locus, b, units, &[], &mut scratch)?;
    let d = decompose_slice_for_branch(locus, b, &t.seq_ref_plus, None, &mut scratch);
    Ok(d.ok_or("no decode")?.motif_counts)
}

/// `CJD_PRNP` body `(R2)n R3` ends in `R3`: 17 counted (body 16 + `r4`) is `R2` 15, `R3` 1,
/// not `16_0` (sim v5.4 tune: every read-less PRNP allele lost its `R3`).
#[test]
fn prnp_template_ends_in_r3() -> TestResult {
    let locus = pack("CJD_PRNP")?;
    assert_eq!(template_mc(&locus, "default", 17)?, vec![15, 1]);
    Ok(())
}

/// `RCPS_EIF4A3` `c_expanded` keeps the fixed `B A` suffix and `A` prefix and fills its body
/// with `C` units: 14 counted is `C` 11, `B` 1, `A` 2 (was `0_1_13`, the body read as `A`).
#[test]
fn eif4a3_c_expanded_template_is_c_units() -> TestResult {
    let locus = pack("RCPS_EIF4A3")?;
    assert_eq!(template_mc(&locus, "c_expanded", 14)?, vec![11, 1, 2]);
    assert_eq!(template_mc(&locus, "default", 10)?, vec![0, 2, 8]);
    Ok(())
}

/// A class of fixed-length segments only (`FXS_FMR1` `hprc_9A9A6A9`, 36 units) still sizes its
/// template to the asked count: pinning every segment made each long-read candidate 36 units
/// (sim haplrv3 ONT T20 `17_3` called 36 `33_3`, ws-31 r1).
#[test]
fn all_fixed_class_template_keeps_the_asked_count() -> TestResult {
    let locus = pack("FXS_FMR1")?;
    let mc = template_mc(&locus, "hprc_9A9A6A9", 20)?;
    assert_eq!(mc.iter().sum::<u32>(), 20, "{mc:?}");
    Ok(())
}
