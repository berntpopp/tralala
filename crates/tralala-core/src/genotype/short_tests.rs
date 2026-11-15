use super::{GridPoint, ModelTables, solve_diploid, solve_triploid};

fn point(repcn: u32, branch_idx: usize) -> GridPoint {
    GridPoint {
        repcn,
        len_bp: 3 * repcn,
        branch_idx,
        ln_prior: 0.0,
        big_lambda: 3.0,
        frag_rates: vec![0.1; 3],
        motif_mu_irr: Vec::new(),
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
    };
    assert!(solve_diploid(&tbl).gq >= 90);
    let gq = solve_triploid(&tbl).gq;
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
    let (short, long) = (
        super::integrated_local_rate(300, 3, &prof),
        super::integrated_local_rate(600, 3, &prof),
    );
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
        counted_fixed_bp: 0,
        uncounted_bp: 0,
        unit_bp: 4,
        bp_offset: 0,
        canonical_motifs: Vec::new(),
        unit_seqs: vec![b"CAGG".to_vec(), b"CAGA".to_vec(), b"CA".to_vec()],
        unit_kmers: crate::genotype::unit_kmers::UnitKmers::default(),
    };
    let part = FlankingPartialFrag {
        min_units: 43,
        overhang_bp: 139,
        mapq: 60,
        branch_id: "b".to_owned(),
    };
    let fits = super::flanking_partial_point_rate(&part, 35, &branch, &prof);
    let too_short = super::flanking_partial_point_rate(&part, 30, &branch, &prof);
    assert!(
        fits > 10.0 * too_short,
        "fits {fits} vs too_short {too_short}"
    );
    assert!((fits - super::flanking_partial_point_rate(&part, 48, &branch, &prof)).abs() < 1e-12);
}

/// C9orf72 reseq2: a 151 bp read is 5 bp of repeat-like flank + the 144 bp allele + 2 bp flank,
/// unanchorable, so it counts as an IRR with 149 repeat bp. Within the 9 bp slack its chance does
/// not grow with allele length, so 144 and 150 must score alike; far beyond, placements grow.
#[test]
fn irr_rate_is_flat_within_the_slack_zone() {
    use crate::catalog::parse_trgt_catalog;
    use crate::genotype::calibrate::SampleProfile;
    use crate::genotype::fragment::AnchoredIrrFrag;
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
        counted_fixed_bp: 0,
        uncounted_bp: 0,
        unit_bp: 6,
        bp_offset: 0,
        canonical_motifs: vec![b"CCCCGG".to_vec()],
        unit_seqs: vec![b"GGCCCC".to_vec()],
        unit_kmers: crate::genotype::unit_kmers::UnitKmers::default(),
    };
    let irr = AnchoredIrrFrag {
        anchor_dist_bp: 168,
        irr_repeat_bp: 149,
        anchor_mapq: 60,
        canonical_motif: b"CCCCGG".to_vec(),
    };
    let rate = |l| super::anchored_irr_point_rate(&irr, l, &branch, &prof);
    let (r144, r150, r400) = (rate(144), rate(150), rate(400));
    assert!(
        r144 > 0.0 && (r150 / r144) < 1.3,
        "144 {r144} vs 150 {r150}"
    );
    assert!(r400 > 3.0 * r150, "400 {r400} vs 150 {r150}");
}
