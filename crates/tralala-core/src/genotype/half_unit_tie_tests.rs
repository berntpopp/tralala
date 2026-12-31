//! WS-46: a read tract leaving exactly half a unit over at an edge (a hom `A>G` at a `TG`
//! repeat's anchor base reads `G(TG)13`, 27 bp) keeps its decomposed count in both the
//! hard-junction count and the grid count: HG002 `RW_neg_chr12_72245243` read 13 in gated
//! reads but 14 in ungated ones and was called het.

use super::shadow_profile;
use crate::automaton::{DecompScratch, decompose_slice_with_branches};
use crate::catalog::parse_trgt_catalog;
use crate::genotype::fragment::EnclosingFrag;
use crate::genotype::fragment_anchor::ReadAnchorHit;
use crate::genotype::params::ShortModelParams;
use crate::genotype::short_grid::ActiveBranch;
use crate::genotype::short_rates::grid_count;
use crate::genotype::unit_kmers::UnitKmers;

const UNIT: &[u8] = b"TG";
const FLANK_BP: usize = 60;

fn tg_branch() -> ActiveBranch {
    ActiveBranch {
        branch_idx: Some(0),
        branch_id: "b0".to_owned(),
        ln_prior: 0.0,
        min_counted_units: 0,
        grid_floor_units: 0,
        counted_fixed_bp: 0,
        uncounted_bp: 0,
        non_repeat_bp: 0,
        unit_bp: 2,
        bp_offset: 0,
        canonical_motifs: vec![UNIT.to_vec()],
        unit_seqs: vec![UNIT.to_vec()],
        unit_kmers: UnitKmers::from_unit_sequences(&[UNIT]),
        edge_units: Default::default(),
        runs: crate::genotype::uncounted_states::UncountedRuns::default(),
        far_weighed: std::sync::OnceLock::new(),
    }
}

/// The ungated path: the decomposed count of `tract` placed on the grid.
fn ungated_count(tract: &[u8]) -> Result<u32, String> {
    let line = "chr20\t1000\t1026\tID=T;MOTIFS=TG;STRUC=(TG)n\n";
    let locus = parse_trgt_catalog(line)
        .map_err(|e| e.to_string())?
        .pop()
        .ok_or("no locus")?;
    let mut scratch = DecompScratch::default();
    let (best_decomp, branch_decomps) =
        decompose_slice_with_branches(&locus, tract, None, false, &mut scratch);
    let (obs_c, _) = branch_decomps
        .first()
        .copied()
        .flatten()
        .ok_or("no decomp")?;
    let frag = EnclosingFrag {
        repeat_seq: tract.to_vec(),
        repeat_qual: vec![30; tract.len()],
        eff_read_len: 150,
        min_anchor_bp: 60,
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
    Ok(grid_count(&frag, obs_c, &tg_branch()))
}

/// The gated path's hard-junction count of `tract` between `FLANK_BP` bp flanks.
fn hard_junction_count(tract: &[u8]) -> Option<usize> {
    let (left, right) = (
        b"ACGTTGCA".repeat(FLANK_BP.div_ceil(8)),
        b"CATGCAAC".repeat(FLANK_BP.div_ceil(8)),
    );
    let read = [&left[..FLANK_BP], tract, &right[..FLANK_BP]].concat();
    let hit = ReadAnchorHit {
        qual_plus: vec![30; read.len()],
        seq_plus: read,
        left_end: Some(FLANK_BP),
        right_start: Some(FLANK_BP + tract.len()),
        left_anchor_bp: FLANK_BP,
        right_anchor_bp: FLANK_BP,
        reverse: false,
        ambiguous_end: false,
    };
    let fr = ShortModelParams::default().flank_realign;
    let bands = (fr.band_units, 0, fr.mismatch_floor_ln);
    shadow_profile(&hit, (&left, &right), UNIT, bands)?.cur
}

#[test]
fn half_unit_edge_keeps_the_decomposed_count_in_both_paths() -> Result<(), String> {
    for tract in [
        [b"G".to_vec(), UNIT.repeat(13)].concat(),
        [UNIT.repeat(13), b"T".to_vec()].concat(),
    ] {
        let ungated = ungated_count(&tract)?;
        assert_eq!(ungated, 13, "ungated {}", String::from_utf8_lossy(&tract));
        assert_eq!(hard_junction_count(&tract), Some(13));
    }
    Ok(())
}

/// #10f: when `left_anchor_bp == right_anchor_bp`, a left-flank slide into the tract must move
/// `left_end` rather than blindly moving `right_start`.
#[test]
fn equal_anchor_tie_moves_slid_left_flank() -> Result<(), String> {
    let left_tail = b"GAGGAGGAGGAGGAGGAG"; // 18 bp near-CAG flank
    let left = [b"ACGTCTGA".repeat(25), left_tail.to_vec()].concat();
    let right = b"TGCATGCA".repeat(30);
    let tract = b"CAG".repeat(12);
    let window = [left.as_slice(), tract.as_slice(), right.as_slice()].concat();
    let bed = format!(
        "chr1\t{}\t{}\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n",
        left.len(),
        left.len() + tract.len()
    );
    let locus = parse_trgt_catalog(&bed)
        .map_err(|e| e.to_string())?
        .remove(0);
    let ref_ctx = crate::genotype::LocusRefContext::from_window(&locus, 0, &window)
        .map_err(|e| e.to_string())?;
    let a = 60_usize;
    let read = [&left[left.len() - a..], tract.as_slice(), &right[..a]].concat();
    // Simulate a 2-unit (6 bp) left-flank slide into the tract with equal 60 bp anchor lengths.
    let mut hit = ReadAnchorHit {
        qual_plus: vec![37; read.len()],
        seq_plus: read,
        left_end: Some(a + 6),
        right_start: Some(a + tract.len()),
        left_anchor_bp: a,
        right_anchor_bp: a,
        reverse: false,
        ambiguous_end: false,
    };
    let p = ShortModelParams::default();
    super::realign_hit(&mut hit, (&locus, &p), &ref_ctx, 64, &Default::default());
    assert_eq!(hit.left_end, Some(a), "slid left junction should move back");
    assert_eq!(
        hit.right_start,
        Some(a + tract.len()),
        "exact right junction must stay put"
    );
    Ok(())
}
