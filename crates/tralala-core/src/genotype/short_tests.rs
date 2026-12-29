use super::{GridPoint, ModelTables, score_genotype_tuple, solve_by_ploidy};
use crate::genotype::gc_dropout::IrrDropout;
use crate::genotype::params::ShortModelParams;
use crate::num::f64_to_u32_clamped;

fn point(repcn: u32, branch_idx: usize) -> GridPoint {
    GridPoint {
        repcn,
        len_bp: 3 * repcn,
        branch_idx,
        ln_prior: 0.0,
        big_lambda: 3.0,
        irr_lambda: 0.0,
        frag_rates: vec![0.1; 3],
        motif_mu_irr: Vec::new(),
        segments: None,
        joint: false,
    }
}

/// Issue #13.3: two branches giving the same repeat count must not split triploid GQ; the
/// diploid solver already merges tuples by repeat count.
#[test]
fn triploid_gq_merges_tuples_by_repeat_count() {
    let tbl = ModelTables {
        points: vec![point(10, 0), point(10, 1)],
        frd_rates: vec![1e-9; 3],
        pirr_counts: Vec::new(),
        n_local: 3,
        dropout: None,
        params: ShortModelParams::default(),
        read_len: 150.0,
        temper: None,
    };
    assert!(solve_by_ploidy(2, &tbl, &[]).gq >= 90);
    let gq = solve_by_ploidy(3, &tbl, &[]).gq;
    assert!(gq >= 90, "triploid gq {gq}");
}

/// Issue #21.2: with `gc_ratio < 0.5` the expected-count slope `(2·gc − 1)·rho` beyond the read
/// length went negative, so a longer hidden allele cost less.
#[test]
fn low_gc_ratio_does_not_make_longer_alleles_cheaper() {
    use crate::catalog::parse_trgt_catalog;
    use crate::genotype::calibrate::SampleProfile;
    use crate::genotype::types::{GenotypeConfig, LocusRefContext};
    let Ok(mut loci) = parse_trgt_catalog("chr1\t2000\t2030\tID=T;MOTIFS=CGG;STRUC=(CGG)n\n")
    else {
        return;
    };
    let locus = loci.remove(0);
    let window: Vec<u8> = (0..5_000_usize)
        .map(|i| b"ACGT"[(i * 7 + (i >> 2)) % 4])
        .collect();
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &window) else {
        return;
    };
    let mut prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    prof.gc_ratio = 0.3;
    // The expected fragments: the local rate plus the pure pairs (the pooled flank band moved
    // from the local rate to them, ws-42e).
    let total = |l: u32| {
        let pure = prof.gc_ratio * prof.rho * prof.dup_scale * prof.pure_pair_positions(l);
        super::integrated_local_rate(l, 3, &prof) + pure
    };
    let (short, long) = (total(300), total(600));
    assert!(long >= short, "Lambda(600) {long} < Lambda(300) {short}");
}

/// DM2 catalogue `(CAGG)n(CAGA)n(CA)n`: a partial read with 139 bp of repeat decomposes to 43
/// mixed units (CA counts 1 per 2 bp), but 139 bp fits a 35-unit (140 bp) allele. The bound
/// must be in bp, or the true allele is floored 20-fold (reseq2 35/46 called 38/48).
#[test]
fn mixed_unit_partial_bound_is_in_bp() {
    use crate::catalog::parse_trgt_catalog;
    use crate::genotype::calibrate::SampleProfile;
    use crate::genotype::fragment::FlankingPartialFrag;
    use crate::genotype::short_grid::ActiveBranch;
    use crate::genotype::types::{GenotypeConfig, LocusRefContext};
    let Ok(mut loci) = parse_trgt_catalog("chr1\t2000\t2030\tID=T;MOTIFS=CGG;STRUC=(CGG)n\n")
    else {
        return;
    };
    let locus = loci.remove(0);
    let window = vec![b'A'; 5_000];
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &window) else {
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
        non_repeat_bp: 0,
        unit_bp: 4,
        bp_offset: 0,
        canonical_motifs: vec![b"CAGG".to_vec()],
        unit_seqs: vec![b"CAGG".to_vec(), b"CAGA".to_vec(), b"CA".to_vec()],
        unit_kmers: crate::genotype::unit_kmers::UnitKmers::default(),
        edge_units: [vec![b"CAGG".to_vec()], vec![b"CAGG".to_vec()]],
        runs: crate::genotype::uncounted_states::UncountedRuns::default(),
        far_weighed: std::sync::OnceLock::new(),
    };
    // Flat far-flank ratios would let every allele fit: the mixed-unit guard keeps the bp bound.
    let part = FlankingPartialFrag {
        min_units: 43,
        segments: Vec::new(),
        ..partial_tail(139, vec![0.0; 40])
    };
    let rate = |c: u32| {
        super::flanking_partial_point_rate(
            &part,
            (c, branch.len_bp(c).unwrap_or(0)),
            &branch,
            &prof,
        )
    };
    let (fits, too_short) = (rate(35), rate(30));
    assert!(
        fits > 10.0 * too_short,
        "fits {fits} vs too_short {too_short}"
    );
    assert!((fits - rate(48)).abs() < 1e-12);
}

/// A tail decomposed through a literal on `default` shows the literal: on `spacer_lost` it is
/// a branch mismatch, as on a non-catalogue branch (`RUNX2` 40/51 called 40/45 on
/// `spacer_lost`). A tail that crosses no literal fits either branch.
#[test]
fn partial_through_a_literal_mismatches_another_branch() {
    use crate::catalog::parse_trgt_catalog;
    use crate::genotype::calibrate::SampleProfile;
    use crate::genotype::fragment::FlankingPartialFrag;
    use crate::genotype::types::{GenotypeConfig, LocusRefContext};
    let Ok(mut loci) = parse_trgt_catalog("chr1\t2000\t2030\tID=T;MOTIFS=CGG;STRUC=(CGG)n\n")
    else {
        return;
    };
    let locus = loci.remove(0);
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &[b'A'; 5_000]) else {
        return;
    };
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let tail = |segments: Vec<u32>, crosses_literal: bool| FlankingPartialFrag {
        ev: None,
        min_units: segments.iter().sum(),
        overhang_bp: 3 * segments.iter().sum::<u32>(),
        mapq: 60,
        branch_id: "default".to_owned(),
        segments,
        far_llrs: Vec::new(),
        closes_count: false,
        crosses_literal,
        branch_lns: Vec::new(),
        class_fit: Vec::new(),
        units: Vec::new(),
        unique_anchor: true,
        open_end: None,
        from_seg0: false,
    };
    let mut spacer_lost = cgg_branch();
    spacer_lost.branch_id = "spacer_lost".to_owned();
    let rate = |f: &FlankingPartialFrag| {
        super::flanking_partial_point_rate(f, (60, 180), &spacer_lost, &prof)
    };
    let (through, inside) = (vec![12, 0, 27], vec![0, 0, 20]);
    let (through, inside) = (rate(&tail(through, true)), rate(&tail(inside, false)));
    let pen = prof.short_model.branch_mismatch_penalty;
    let want = pen * inside;
    assert!((through - want).abs() < 1e-12, "{through} vs {want}");
    // DM2 CAGG -> CAGA and FAME1 TAAAA | zero-length `body2` tails close a segment but cross
    // no literal: they fit a sibling branch unpenalised.
    for segs in [vec![20, 8, 0], vec![0, 21, 0]] {
        let r = rate(&tail(segs, false));
        assert!((r - inside).abs() < 1e-12 * inside, "{r} vs {inside}");
    }
    // A tail scored against another class (ws-28 `class_fit`) fits that branch by its factor;
    // through a literal as well, the same evidence is penalised once, not twice.
    let voted = |segs, lit| {
        rate(&FlankingPartialFrag {
            class_fit: vec![pen],
            ..tail(segs, lit)
        })
    };
    let (shown, once) = (voted(vec![0, 0, 20], false), voted(vec![12, 0, 27], true));
    assert!(
        (shown - pen * inside).abs() < 1e-12 * inside,
        "{shown} vs {inside}"
    );
    assert!(
        (once - through).abs() < 1e-12 * inside,
        "{once} vs {through}"
    );
}

fn cgg_branch() -> crate::genotype::short_grid::ActiveBranch {
    crate::genotype::short_grid::ActiveBranch {
        branch_idx: Some(0),
        branch_id: "b".to_owned(),
        ln_prior: 0.0,
        min_counted_units: 0,
        grid_floor_units: 0,
        counted_fixed_bp: 0,
        uncounted_bp: 0,
        non_repeat_bp: 0,
        unit_bp: 3,
        bp_offset: 0,
        canonical_motifs: Vec::new(),
        unit_seqs: vec![b"CGG".to_vec()],
        unit_kmers: crate::genotype::unit_kmers::UnitKmers::default(),
        edge_units: Default::default(),
        runs: crate::genotype::uncounted_states::UncountedRuns::default(),
        far_weighed: std::sync::OnceLock::new(),
    }
}

/// Posterior-median reporting (FMR1 44 called 43): a diffuse het slot that fits a read moves
/// to its median; a homozygote, a non-enclosable allele and a median past the other slot do not.
#[test]
fn het_slot_that_fits_a_read_reports_its_posterior_median() {
    use super::{PosteriorSummary, RidgeSummary, reported_repcn};
    use std::collections::BTreeMap;
    let branch = cgg_branch();
    let tbl = ModelTables {
        points: vec![point(24, 0), point(43, 0), point(60, 0)],
        n_local: 0,
        ..spread_table(0.0, 150.0)
    };
    let diffuse: BTreeMap<u32, f64> = [(43, 0.29), (44, 0.19), (45, 0.13), (46, 0.39)].into();
    let post = |idx: Vec<usize>, m1: BTreeMap<u32, f64>| PosteriorSummary {
        map_indices: idx,
        order_marginals: vec![[(24, 1.0)].into(), m1],
        sum_marginal: None,
        gq: 1,
        gq_exact: 1,
        class_mass: Vec::new(),
    };
    let ridge = RidgeSummary {
        is_ridge: false,
        capture_lb: false,
        sum_repcn_ci: None,
        both_alleles_ge: None,
        allele_cis: vec![(24, 24), (43, 43)],
    };
    let rep = |post: &PosteriorSummary, slot: usize, r: &RidgeSummary, read_len: f64| {
        reported_repcn(
            (post, &tbl),
            slot,
            (&branch, &[]),
            r,
            (&tbl.params, read_len),
        )
    };
    // Het, 129 bp + 20 <= 151: median 45 (cumulative 0.29, 0.48, 0.61), CI widened.
    let het = post(vec![0, 1], diffuse.clone());
    assert_eq!(rep(&het, 1, &ridge, 151.0), (45, (43, 45)));
    // Concentrated slot: median equals MAP.
    assert_eq!(rep(&het, 0, &ridge, 151.0), (24, (24, 24)));
    // Read too short to enclose 129 bp with two anchors: MAP kept.
    assert_eq!(rep(&het, 1, &ridge, 140.0).0, 43);
    // Homozygous MAP: kept.
    let hom = post(vec![1, 1], diffuse);
    assert_eq!(rep(&hom, 1, &ridge, 151.0).0, 43);
    // Median past the next slot's MAP (60): kept.
    let three = PosteriorSummary {
        map_indices: vec![0, 1, 2],
        order_marginals: vec![
            [(24, 1.0)].into(),
            [(43, 0.2), (61, 0.8)].into(),
            [(60, 1.0)].into(),
        ],
        ..post(Vec::new(), BTreeMap::new())
    };
    let ridge3 = RidgeSummary {
        allele_cis: vec![(24, 24), (43, 43), (60, 60)],
        ..ridge
    };
    assert_eq!(rep(&three, 1, &ridge3, 151.0).0, 43);
}

/// On a branch whose tails are weighed at the far flank (both junctions border its CGG), a
/// partial reading 2 bp into the far flank at the MAP (129 bp, positive ratio there) bounds it
/// from above: the MAP is kept. Tails ending inside the repeat, or a negative ratio, leave the
/// R10 posterior median.
#[test]
fn a_far_flank_tail_at_the_map_keeps_it_else_the_median_applies() {
    use super::{PosteriorSummary, RidgeSummary, reported_repcn};
    use crate::genotype::fragment::FlankingPartialFrag;
    let weighed = crate::genotype::short_grid::ActiveBranch {
        canonical_motifs: vec![b"CCG".to_vec()],
        edge_units: [vec![b"CGG".to_vec()], vec![b"CGG".to_vec()]],
        runs: crate::genotype::uncounted_states::UncountedRuns::default(),
        far_weighed: std::sync::OnceLock::new(),
        ..cgg_branch()
    };
    let tbl = ModelTables {
        points: vec![point(24, 0), point(43, 0)],
        n_local: 0,
        ..spread_table(0.0, 150.0)
    };
    let het = PosteriorSummary {
        map_indices: vec![0, 1],
        order_marginals: vec![
            [(24, 1.0)].into(),
            [(43, 0.29), (44, 0.19), (45, 0.13), (46, 0.39)].into(),
        ],
        sum_marginal: None,
        gq: 1,
        gq_exact: 1,
        class_mass: Vec::new(),
    };
    let ridge = RidgeSummary {
        is_ridge: false,
        capture_lb: false,
        sum_repcn_ci: None,
        both_alleles_ge: None,
        allele_cis: vec![(24, 24), (43, 43)],
    };
    let tail = |overhang_bp: u32, far_llrs: Vec<f64>| FlankingPartialFrag {
        min_units: 43,
        segments: Vec::new(),
        ..partial_tail(overhang_bp, far_llrs)
    };
    let call = |parts: &[FlankingPartialFrag]| {
        reported_repcn(
            (&het, &tbl),
            1,
            (&weighed, parts),
            &ridge,
            (&tbl.params, 151.0),
        )
        .0
    };
    assert_eq!(call(&[tail(131, vec![0.0, 1.0, 6.0])]), 43);
    assert_eq!(call(&[tail(120, vec![0.0, 1.0, 6.0])]), 45);
    assert_eq!(call(&[tail(131, vec![0.0, -1.0, -6.0])]), 45);
    // A base both the flank and the repeat explain (ratio just above 0) bounds nothing.
    assert_eq!(call(&[tail(131, vec![0.0, 0.0, 0.01])]), 45);
    assert_eq!(call(&[]), 45);
}

fn cgg_profile() -> Option<crate::genotype::calibrate::SampleProfile> {
    use crate::catalog::parse_trgt_catalog;
    use crate::genotype::calibrate::SampleProfile;
    use crate::genotype::types::{GenotypeConfig, LocusRefContext};
    let locus = parse_trgt_catalog("chr1\t2000\t2030\tID=T;MOTIFS=CGG;STRUC=(CGG)n\n")
        .ok()?
        .remove(0);
    let window: Vec<u8> = (0..5_000_usize)
        .map(|i| b"ACGT"[(i * 7 + (i >> 2)) % 4])
        .collect();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).ok()?;
    Some(SampleProfile::calibrate(
        &[],
        &locus,
        &ref_ctx,
        2,
        &GenotypeConfig::default(),
    ))
}

/// Partial, IRR and spanning depths must tile: IRR depths missed 141–149 bp and only switched
/// on at the read length, so Lambda dipped toward 150 bp and jumped after it. Flat-evidence
/// calls piled up at exactly 150 bp (reseq2 SCA3 153, JBS 159, DM2 146/176 all called 150).
#[test]
fn local_rate_has_no_step_at_the_read_length() {
    let Some(prof) = cgg_profile() else { return };
    let r = f64_to_u32_clamped(prof.mean_read_len);
    let lam = |l: u32| super::integrated_local_rate(l, 3, &prof);
    let per_bp = (lam(r + 60) - lam(r + 30)) / 30.0;
    for l in r - 30..r + 30 {
        let step = (lam(l + 1) - lam(l)).abs();
        assert!(
            step <= 3.0 * per_bp.abs() + 1e-3,
            "Lambda step {step} at {l} bp"
        );
    }
}

/// A spanning pair whose repeat-side read holds 45 whole CGG units (FMR1 reseq2 truth 45, 135
/// bp) must cost a 44-unit allele: the flat 6 bp slack left 43–45 tied and 44 was called.
#[test]
fn spanning_bound_is_graded_per_missing_unit() {
    use crate::genotype::fragment::SpanningPairFrag;
    let Some(prof) = cgg_profile() else { return };
    let f = SpanningPairFrag {
        obs_ref_span: 400,
        min_repeat_bp: 135,
        mapq: 60,
        far_tail: None,
    };
    let free = SpanningPairFrag {
        min_repeat_bp: 0,
        ..f.clone()
    };
    // The bound's factor alone, without the insert-size term.
    let rate = |l: u32| {
        super::spanning_point_rate(&f, (l, 3, None), &prof, 30)
            / super::spanning_point_rate(&free, (l, 3, None), &prof, 30)
    };
    assert!((rate(135) - 1.0).abs() < 1e-12);
    assert!(rate(132) < 0.5, "one unit short must cost");
    assert!(
        rate(129) > 0.1,
        "read-end errors: two units short still possible"
    );
    assert!(rate(126) < 0.1, "three units short takes the floor");
}

/// `short_floor_eps` from the config is the rate factor of an allele three units below a
/// spanning pair's repeat bound.
#[test]
fn short_floor_eps_param_sets_the_spanning_floor() {
    use crate::genotype::fragment::SpanningPairFrag;
    let Some(mut prof) = cgg_profile() else {
        return;
    };
    let f = SpanningPairFrag {
        obs_ref_span: 400,
        min_repeat_bp: 135,
        mapq: 60,
        far_tail: None,
    };
    let free = SpanningPairFrag {
        min_repeat_bp: 0,
        ..f.clone()
    };
    let floor = |p: &crate::genotype::calibrate::SampleProfile| {
        super::spanning_point_rate(&f, (126, 3, None), p, 30)
            / super::spanning_point_rate(&free, (126, 3, None), p, 30)
    };
    assert!((floor(&prof) - 0.05).abs() < 1e-12);
    prof.short_model.short_floor_eps = 0.2;
    assert!((floor(&prof) - 0.2).abs() < 1e-12);
}

/// #18: a 140..160-unit table peaked at 150. Supra-read (420+ bp vs `read_len`) GQ counts
/// tuples within `gq_size_tolerance_frac` of the MAP; within-read GQ stays exact.
fn spread_table(frac: f64, read_len: f64) -> ModelTables {
    let points = (140_u32..=160)
        .map(|c| GridPoint {
            ln_prior: -f64::from(c.abs_diff(150)),
            ..point(c, 0)
        })
        .collect();
    ModelTables {
        points,
        frd_rates: vec![1e-9; 3],
        pirr_counts: Vec::new(),
        n_local: 3,
        dropout: None,
        params: ShortModelParams {
            gq_size_tolerance_frac: frac,
            ..ShortModelParams::default()
        },
        read_len,
        temper: None,
    }
}

#[test]
fn supra_read_gq_tolerates_size_spread() {
    for ploidy in 1..=3 {
        let exact = solve_by_ploidy(ploidy, &spread_table(0.0, 150.0), &[]);
        let tolerant = solve_by_ploidy(ploidy, &spread_table(0.10, 150.0), &[]);
        assert_eq!(exact.map_indices, tolerant.map_indices, "ploidy {ploidy}");
        assert!(exact.gq <= 2, "ploidy {ploidy} exact gq {}", exact.gq);
        assert!(
            tolerant.gq >= 20,
            "ploidy {ploidy} tolerant gq {}",
            tolerant.gq
        );
        // LowSupport keeps the exact-tuple GQ.
        assert_eq!(tolerant.gq_exact, exact.gq, "ploidy {ploidy}");
    }
}

/// RUNX2 38/51 called 38/53 GQ50 PASS, SCA17 29/50 as 29/51 GQ50: per-segment states put 39%
/// and 67% on the MAP total; the 10% window counted all their +-2 neighbours as the call. A
/// supra-read segment state takes the exact GQ; a 1-D one, or one within a read, keeps #18's.
#[test]
fn supra_read_segment_state_gq_stays_exact() {
    for ploidy in 1..=3 {
        let mut tbl = spread_table(0.10, 150.0);
        let one_d = solve_by_ploidy(ploidy, &tbl, &[]);
        assert_eq!(super::segment_supra_gq(&one_d, &tbl), None);
        for pt in &mut tbl.points {
            pt.segments = Some(vec![pt.repcn]);
        }
        let post = solve_by_ploidy(ploidy, &tbl, &[]);
        let exact = solve_by_ploidy(ploidy, &spread_table(0.0, 150.0), &[]).gq;
        assert!(
            post.gq >= 20 && exact <= 2,
            "ploidy {ploidy} gq {}",
            post.gq
        );
        assert_eq!(
            super::segment_supra_gq(&post, &tbl),
            Some(exact),
            "ploidy {ploidy}"
        );
        tbl.read_len = 1000.0;
        assert_eq!(
            super::segment_supra_gq(&post, &tbl),
            None,
            "ploidy {ploidy}"
        );
    }
}

#[test]
fn within_read_gq_stays_exact() {
    for ploidy in 1..=3 {
        let exact = solve_by_ploidy(ploidy, &spread_table(0.0, 1000.0), &[]).gq;
        let tolerant = solve_by_ploidy(ploidy, &spread_table(0.10, 1000.0), &[]).gq;
        assert_eq!(tolerant, exact, "ploidy {ploidy}");
    }
}

/// TCF4 v3: a spanning pair's 127 bp repeat-side tail reads 10 bases of its far flank at the
/// 117 bp allele (+14.6, peak; +12.6 at 120 bp). That allele keeps factor 1, one unit longer or
/// shorter pays the ratio gap (floored), an allele holding the whole tail takes the floor; a
/// peak below `spanning_far_min_llr` leaves the unit bound (`None`). Zero floors stay finite.
#[test]
fn spanning_far_tail_places_the_repeat_end() {
    use super::spanning_far_weight;
    use crate::genotype::fragment::SpanningPairFrag;
    let p = ShortModelParams::default();
    let weighed = crate::genotype::short_grid::ActiveBranch {
        canonical_motifs: vec![b"CCG".to_vec()],
        edge_units: [vec![b"CGG".to_vec()], vec![b"CGG".to_vec()]],
        runs: crate::genotype::uncounted_states::UncountedRuns::default(),
        far_weighed: std::sync::OnceLock::new(),
        ..cgg_branch()
    };
    let mut far = vec![-5.0; 20];
    far[0] = 0.0;
    (far[7], far[10], far[13]) = (12.6, 14.6, 8.9);
    let f = SpanningPairFrag {
        obs_ref_span: 400,
        min_repeat_bp: 117,
        mapq: 60,
        far_tail: Some((partial_tail(127, far), 14.6)),
    };
    let w = |l: u32, p: &ShortModelParams| spanning_far_weight(&f, l, &weighed, p).unwrap_or(-1.0);
    assert!((w(117, &p) - 1.0).abs() < 1e-12);
    assert!((w(120, &p) - (-2.0_f64).exp()).abs() < 1e-9);
    assert!((w(114, &p) - p.short_floor_eps).abs() < 1e-12);
    assert!((w(130, &p) - p.short_floor_eps).abs() < 1e-12);
    let zero = ShortModelParams {
        short_floor_eps: 0.0,
        spanning_step_factor: 0.0,
        ..p
    };
    assert!(w(114, &zero).is_finite() && w(130, &zero) >= 0.0);
    let weak = SpanningPairFrag {
        far_tail: Some((partial_tail(127, Vec::new()), 4.9)),
        ..f.clone()
    };
    assert!(spanning_far_weight(&weak, 130, &weighed, &p).is_none());
}

/// WS-3T: at an unfitted motif `GC`, missing in-repeat reads do not count against a long
/// allele (its anchored-IRR share of `big_lambda` scales down to the observed `IRR`s).
#[test]
fn unfitted_gc_makes_missing_irrs_uninformative() {
    let long = GridPoint {
        big_lambda: 53.0,
        irr_lambda: 50.0,
        ..point(100, 0)
    };
    let mut tbl = ModelTables {
        points: vec![point(10, 0), long],
        frd_rates: vec![1e-9; 3],
        pirr_counts: Vec::new(),
        n_local: 3,
        dropout: None,
        params: ShortModelParams::default(),
        read_len: 150.0,
        temper: None,
    };
    let fitted = score_genotype_tuple(&[0, 1], &tbl) - score_genotype_tuple(&[0, 0], &tbl);
    tbl.dropout = Some(IrrDropout {
        s_min: 0.01,
        first_airr: 3,
        n_airr: 0.0,
        k_pure: 0,
        active: true,
    });
    let unfitted = score_genotype_tuple(&[0, 1], &tbl) - score_genotype_tuple(&[0, 0], &tbl);
    assert!(
        fitted < -20.0,
        "fitted GC: 50 missing IRRs exclude the long allele ({fitted})"
    );
    assert!(
        unfitted > -2.0,
        "unfitted GC: they barely count ({unfitted})"
    );
}

/// FXS `(CGG)n(AGG)n` on a pure CGG tract: a spanning pair's 136 bp tail (132 bp repeat + 4 flank
/// bases) decomposed to the first segment alone places the repeat end as a partial's does
/// (`tail_weighed`); the unit bound gave the true 44 units the step factor and 46 units 1.0.
/// A tail with units of both segments keeps the unit bound.
#[test]
fn spanning_one_segment_tail_is_weighed_on_a_two_segment_branch() {
    use super::spanning_far_weight;
    use crate::genotype::fragment::{FlankingPartialFrag, SpanningPairFrag};
    let p = ShortModelParams::default();
    let fxs = crate::genotype::short_grid::ActiveBranch {
        canonical_motifs: vec![b"CCG".to_vec(), b"AGG".to_vec()],
        unit_seqs: vec![b"CGG".to_vec(), b"AGG".to_vec()],
        edge_units: [vec![b"CGG".to_vec()], vec![b"AGG".to_vec()]],
        runs: crate::genotype::uncounted_states::UncountedRuns::default(),
        far_weighed: std::sync::OnceLock::new(),
        ..cgg_branch()
    };
    let mut far = vec![-5.0; 20];
    (far[0], far[4]) = (0.0, 11.0);
    let tail = |segments: Vec<u32>| FlankingPartialFrag {
        ev: None,
        min_units: 45,
        overhang_bp: 136,
        mapq: 60,
        branch_id: "b".to_owned(),
        segments,
        from_seg0: true,
        far_llrs: far.clone(),
        closes_count: false,
        crosses_literal: false,
        branch_lns: Vec::new(),
        class_fit: Vec::new(),
        units: Vec::new(),
        unique_anchor: true,
        open_end: None,
    };
    let pair = |segments| SpanningPairFrag {
        obs_ref_span: 400,
        min_repeat_bp: 135,
        mapq: 60,
        far_tail: Some((tail(segments), 11.0)),
    };
    let one = pair(vec![45, 0]);
    assert_eq!(spanning_far_weight(&one, 132, &fxs, &p), Some(1.0));
    let w138 = spanning_far_weight(&one, 138, &fxs, &p);
    assert!(w138.is_some_and(|w| (w - p.short_floor_eps).abs() < 1e-12));
    assert!(spanning_far_weight(&pair(vec![40, 5]), 132, &fxs, &p).is_none());
}

/// A one-segment flanking tail on [`cgg_branch`] with far-flank ratios `far`.
fn partial_tail(overhang_bp: u32, far: Vec<f64>) -> crate::genotype::fragment::FlankingPartialFrag {
    crate::genotype::fragment::FlankingPartialFrag {
        ev: None,
        min_units: 42,
        overhang_bp,
        mapq: 60,
        branch_id: "b".to_owned(),
        segments: vec![42],
        from_seg0: true,
        far_llrs: far,
        closes_count: false,
        crosses_literal: false,
        branch_lns: Vec::new(),
        class_fit: Vec::new(),
        units: Vec::new(),
        unique_anchor: true,
        open_end: None,
    }
}

/// WS-3T: the units an allele fills in `bp` invert `len_bp`, uncounted bases included (a pack
/// with 60 uncounted bp and 3 bp units shows 30 units in 150 bp, not 150 * 100 / 360 = 41).
#[test]
fn units_within_inverts_len_bp() {
    let b = crate::genotype::short_grid::ActiveBranch {
        uncounted_bp: 60,
        ..cgg_branch()
    };
    assert_eq!(b.len_bp(100), Some(360));
    assert_eq!(b.units_within(150), 30);
    assert_eq!(b.units_within(152), 30);
    assert_eq!(b.units_within(40), 0, "fixed bases past the bound");
    for c in [5_u32, 30, 77] {
        assert_eq!(b.len_bp(c).map(|bp| b.units_within(bp)), Some(c));
    }
}
