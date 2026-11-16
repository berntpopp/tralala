use super::calibrate_branch_offset;
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::params::ShortModelParams;
use crate::genotype::short_grid::ActiveBranch;
use crate::genotype::unit_kmers::UnitKmers;

fn branch(unit: &[u8]) -> ActiveBranch {
    ActiveBranch {
        branch_idx: Some(0),
        branch_id: "b0".to_owned(),
        ln_prior: 0.0,
        min_counted_units: 0,
        grid_floor_units: 0,
        counted_fixed_bp: 0,
        uncounted_bp: 0,
        unit_bp: u32::try_from(unit.len()).unwrap_or(1),
        bp_offset: 0,
        canonical_motifs: vec![unit.to_vec()],
        unit_seqs: vec![unit.to_vec()],
        unit_kmers: UnitKmers::from_unit_sequences(&[unit]),
        edge_units: Default::default(),
    }
}

/// PRNP-like TRGT span: a 27 bp first unit + 4 x 24 bp = 123 bp, which a pure `24 c` grid
/// (120, 144) never reaches; the reference's part unit shifts the grid onto 123, 147.
#[test]
fn long_unit_grid_represents_the_reference_allele() {
    let p = ShortModelParams::default();
    let frags = ClassifiedFragments::default();
    let mut b = branch(b"CCTCATGGTGGTGGCTGGGGGCAG");
    calibrate_branch_offset(&mut b, (0, false), (123, &frags, &p));
    assert_eq!(b.len_bp(5), Some(123));
    assert_eq!(b.len_bp(6), Some(147));
    // 3 bp short of a whole unit folds to -3 (141 = 6 x 24 - 3).
    let mut b = branch(b"CCTCATGGTGGTGGCTGGGGGCAG");
    calibrate_branch_offset(&mut b, (0, false), (141, &frags, &p));
    assert_eq!(b.len_bp(6), Some(141));
}

/// Below `ref_offset_min_unit_bp`, and on mixed-unit branches, the grid is left alone.
#[test]
fn ref_offset_respects_the_unit_knob_and_mixed_branches() {
    let p = ShortModelParams::default();
    let frags = ClassifiedFragments::default();
    let mut cgg = branch(b"CGG");
    calibrate_branch_offset(&mut cgg, (0, false), (61, &frags, &p));
    assert_eq!(cgg.bp_offset, 0);
    let mut mixed = branch(b"CCTCATGGTGGTGGCTGGGGGCAG");
    calibrate_branch_offset(&mut mixed, (0, true), (123, &frags, &p));
    assert_eq!(mixed.bp_offset, 0);
}
