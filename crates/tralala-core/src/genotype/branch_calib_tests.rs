use super::calibrate_branch_offset;
use crate::catalog::{LocusSpec, parse_trgt_catalog};
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::params::ShortModelParams;
use crate::genotype::short_grid::ActiveBranch;
use crate::genotype::unit_kmers::UnitKmers;

const OCTA: &[u8] = b"CCTCATGGTGGTGGCTGGGGGCAG";

fn branch(unit: &[u8]) -> ActiveBranch {
    ActiveBranch {
        branch_idx: Some(0),
        branch_id: "b0".to_owned(),
        ln_prior: 0.0,
        min_counted_units: 0,
        grid_floor_units: 0,
        counted_fixed_bp: 0,
        uncounted_bp: 0,
        non_repeat_bp: 0,
        unit_bp: u32::try_from(unit.len()).unwrap_or(1),
        bp_offset: 0,
        canonical_motifs: vec![unit.to_vec()],
        unit_seqs: vec![unit.to_vec()],
        unit_kmers: UnitKmers::from_unit_sequences(&[unit]),
        edge_units: Default::default(),
        runs: crate::genotype::uncounted_states::UncountedRuns::default(),
        far_weighed: std::sync::OnceLock::new(),
    }
}

/// A TRGT locus of `ref_len` bp with motif `motif`.
fn locus(ref_len: u64, motif: &str) -> LocusSpec {
    let line = format!(
        "chr20\t1000\t{}\tID=T;MOTIFS={motif};STRUC=({motif})n\n",
        1000 + ref_len
    );
    parse_trgt_catalog(&line)
        .ok()
        .and_then(|mut l| l.pop())
        .unwrap_or_else(|| unreachable!())
}

/// Runs the calibration on `b` as branch `b_idx` of a 24 bp-motif locus of `ref_len` bp.
fn calibrated(mut b: ActiveBranch, b_idx: usize, ref_len: u64) -> ActiveBranch {
    let p = ShortModelParams::default();
    let frags = ClassifiedFragments::default();
    let l = locus(ref_len, "CCTCATGGTGGTGGCTGGGGGCAG");
    calibrate_branch_offset(&mut b, (b_idx, false), (&l, &frags, &p));
    b
}

/// PRNP-like TRGT span: a 27 bp first unit + 4 x 24 bp = 123 bp, which a pure `24 c` grid
/// (120, 144) never reaches; the reference's part unit shifts the grid onto 123, 147.
#[test]
fn long_unit_grid_represents_the_reference_allele() {
    let b = calibrated(branch(OCTA), 0, 123);
    assert_eq!(b.len_bp(5), Some(123));
    assert_eq!(b.len_bp(6), Some(147));
    // 3 bp short of a whole unit folds to -3 (141 = 6 x 24 - 3).
    assert_eq!(calibrated(branch(OCTA), 0, 141).len_bp(6), Some(141));
}

/// A short unit takes the part unit by default (#99: `(CGG)20 C`, 61 bp, at 20 units); below
/// `ref_offset_min_unit_bp`, and on mixed-unit branches, the grid is left alone.
#[test]
fn ref_offset_respects_the_unit_knob_and_mixed_branches() {
    let mut p = ShortModelParams::default();
    let frags = ClassifiedFragments::default();
    let mut cgg = branch(b"CGG");
    calibrate_branch_offset(&mut cgg, (0, false), (&locus(61, "CGG"), &frags, &p));
    assert_eq!(cgg.len_bp(20), Some(61));
    p.ref_offset_min_unit_bp = 4;
    let mut cgg = branch(b"CGG");
    calibrate_branch_offset(&mut cgg, (0, false), (&locus(61, "CGG"), &frags, &p));
    assert_eq!(cgg.bp_offset, 0);
    let mut mixed = branch(OCTA);
    let l = locus(123, "CCTCATGGTGGTGGCTGGGGGCAG");
    calibrate_branch_offset(&mut mixed, (0, true), (&l, &frags, &p));
    assert_eq!(mixed.bp_offset, 0);
}

/// A pack branch that spells R1 out as a fixed segment already reaches the reference.
#[test]
fn ref_offset_skips_branches_with_fixed_segments() {
    let mut pack = branch(OCTA);
    pack.counted_fixed_bp = 27;
    assert_eq!(calibrated(pack, 0, 123).bp_offset, 0);
}

/// A VNTR-length unit (MUC1's 60 bp) is above `ref_offset_max_unit_bp` and keeps its grid.
#[test]
fn ref_offset_skips_vntr_length_units() {
    let p = ShortModelParams::default();
    let frags = ClassifiedFragments::default();
    let unit = [b"CCTCATGGTGGTGGCTGGGGGCAG".as_slice(); 3].concat();
    let mut b = branch(&unit[..60]);
    let motif = String::from_utf8_lossy(&unit[..60]).into_owned();
    calibrate_branch_offset(&mut b, (0, false), (&locus(1243, &motif), &frags, &p));
    assert_eq!(b.bp_offset, 0);
}

/// Only the reference branch inherits the reference's part unit: neither a later branch nor
/// one whose unit differs from the primary motif is shifted.
#[test]
fn ref_offset_skips_alternative_branches() {
    assert_eq!(calibrated(branch(OCTA), 1, 123).bp_offset, 0);
    let alt = branch(b"CCTCATGGTGGTGGCTGGGGGCAGCCTCAG");
    assert_eq!(calibrated(alt, 0, 123).bp_offset, 0);
}
