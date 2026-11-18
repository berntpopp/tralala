use super::super::{GridPoint, ModelTables, build_single_grid_point, score_genotype_tuple};
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::{ClassifiedFragments, FlankingPartialFrag};
use crate::genotype::params::ShortModelParams;
use crate::genotype::short_grid::ActiveBranch;

const EPS_RATE: f64 = 0.05;

fn point(repcn: u32, rates: Vec<f64>, long_rates: Vec<(usize, f64)>) -> GridPoint {
    GridPoint {
        repcn,
        len_bp: 6 * repcn,
        branch_idx: 0,
        ln_prior: 0.0,
        big_lambda: 3.0,
        irr_lambda: 0.0,
        frag_rates: rates,
        long_rates,
        motif_mu_irr: Vec::new(),
        segments: None,
        joint: false,
    }
}

/// C9 13/23 with `n` partials of 22 units (fragments 1..=n after one enclosing 13): 13 rates
/// each at `short_floor_eps`, with its long-floor rate stored; 23 explains them.
fn c9_table(n: usize, floor: f64) -> ModelTables {
    let mut params = ShortModelParams::default();
    params.read_guard.long_partial_floor = floor;
    let low = EPS_RATE * 1e-4 / 0.05;
    let long = (1..=n).map(|f| (f, low)).collect();
    ModelTables {
        points: vec![
            point(13, [vec![1.0], vec![EPS_RATE; n]].concat(), long),
            point(23, [vec![1e-9], vec![1.0; n]].concat(), Vec::new()),
        ],
        frd_rates: vec![0.0; n + 1],
        pirr_counts: Vec::new(),
        partial_runs: (1, vec![22; n]),
        n_local: n + 1,
        dropout: None,
        params,
        read_len: 150.0,
        temper: None,
    }
}

/// The long floor is per genotype: hom 13 pays `ln(1e-4 / 0.05)` for its one unexplained
/// 22-unit partial, the het 13/23 nothing, and a hom with `mosaic_min_reads` (2) such partials
/// nothing (a mosaic's share fit takes them).
#[test]
fn long_floor_scores_per_genotype() {
    let d = |n: usize, g: &[usize]| {
        score_genotype_tuple(g, &c9_table(n, 1e-4)) - score_genotype_tuple(g, &c9_table(n, 1.0))
    };
    assert!(
        (d(1, &[0, 0]) - (1e-4_f64 / 0.05).ln()).abs() < 1e-9,
        "{}",
        d(1, &[0, 0])
    );
    assert!(d(1, &[0, 1]).abs() < 1e-12, "{}", d(1, &[0, 1]));
    assert_eq!(c9_table(2, 1e-4).params.mosaic_min_reads, 2);
    assert!(d(2, &[0, 0]).abs() < 1e-12, "{}", d(2, &[0, 0]));
}

/// A motif-switch state divides the 1-D bound out (`partial_state_factor`): its long-floor rate
/// is its rate. State (5, 20) and a 30-unit tail of 12 closed + 18 open units bound the open
/// tract (20 >= 18), so the floor never enters; it must not cost `1e-4 / 0.05` there.
#[test]
fn segment_state_partial_is_not_floored_twice() {
    use crate::catalog::parse_trgt_catalog;
    use crate::genotype::types::{GenotypeConfig, LocusRefContext};
    let bed = "chr1\t2000\t2030\tID=T;MOTIFS=CAG,CAA;STRUC=(CAG)n(CAA)n\n";
    let Ok(mut loci) = parse_trgt_catalog(bed) else {
        return;
    };
    let locus = loci.remove(0);
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &vec![b'T'; 5_000]) else {
        return;
    };
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let branch = ActiveBranch {
        branch_idx: Some(0),
        branch_id: "b".to_owned(),
        ln_prior: 0.0,
        min_counted_units: 0,
        grid_floor_units: 0,
        counted_fixed_bp: 0,
        uncounted_bp: 0,
        unit_bp: 3,
        bp_offset: 0,
        canonical_motifs: vec![b"CAG".to_vec(), b"CAA".to_vec()],
        unit_seqs: vec![b"CAG".to_vec(), b"CAA".to_vec()],
        unit_kmers: crate::genotype::unit_kmers::UnitKmers::default(),
        edge_units: [vec![b"CAG".to_vec()], vec![b"CAA".to_vec()]],
        runs: crate::genotype::uncounted_states::UncountedRuns::default(),
    };
    let frags = ClassifiedFragments {
        flanking_partials: vec![FlankingPartialFrag {
            min_units: 30,
            overhang_bp: 90,
            mapq: 60,
            branch_id: "b".to_owned(),
            segments: vec![12, 18],
            far_llrs: Vec::new(),
            closes_count: false,
            crosses_literal: false,
            units: Vec::new(),
            from_seg0: true,
        }],
        ..ClassifiedFragments::default()
    };
    let mut off = prof.short_model;
    off.read_guard.long_partial_floor = 1.0;
    let mut on = prof.short_model;
    on.read_guard.long_partial_floor = 1e-4;
    let state = ((0, 25, 75, Some(vec![5, 20])), false);
    let pt = build_single_grid_point(state, &branch, &frags, (&prof, (&off, &on)), (&[], 1.0, 0));
    let rate = pt.frag_rates[0];
    assert!(rate > 0.0);
    for &(_, lo) in &pt.long_rates {
        assert!((lo / rate - 1.0).abs() < 1e-9, "rate {rate}, long {lo}");
    }
}
