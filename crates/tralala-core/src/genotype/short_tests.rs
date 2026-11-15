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
