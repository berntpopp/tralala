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
