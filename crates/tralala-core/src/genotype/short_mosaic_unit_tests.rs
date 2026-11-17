use super::super::{GridPoint, ModelTables};
use super::{het_as_mosaic, het_contest, het_gq_vs_mosaic, switch_margin};
use crate::genotype::params::ShortModelParams;

fn point(repcn: u32, big_lambda: f64, frag_rates: Vec<f64>) -> GridPoint {
    GridPoint {
        repcn,
        len_bp: 3 * repcn,
        branch_idx: 0,
        ln_prior: 0.0,
        big_lambda,
        frag_rates,
        motif_mu_irr: Vec::new(),
        segments: None,
        joint: false,
    }
}

/// SCA12-like 18/33 het (WS-3I): `lean` fragments that fit the 18 1.5 times better (spanning
/// pairs in a wide insert's tail), 7 reads only the 18 explains and 2 only the 33 does, and a
/// larger expected count for the longer allele.
fn sca12_like(lean: usize, resolving: bool, params: &ShortModelParams) -> ModelTables {
    let (mut ra, mut rb) = (vec![0.015; lean], vec![0.01; lean]);
    if resolving {
        for (x, y, n) in [(0.1, 1e-6, 7), (1e-6, 0.1, 2)] {
            ra.extend(std::iter::repeat_n(x, n));
            rb.extend(std::iter::repeat_n(y, n));
        }
    }
    ModelTables {
        frd_rates: vec![1e-9; ra.len()],
        n_local: ra.len(),
        points: vec![point(18, 28.9, ra), point(33, 31.7, rb)],
        pirr_counts: Vec::new(),
        params: *params,
        read_len: 150.0,
    }
}

#[test]
fn het_switches_only_on_resolving_reads() {
    let d = ShortModelParams::default();
    let tbl = sca12_like(40, true, &d);
    let c = het_contest(&[0, 1], &tbl).expect("eligible het");
    let gain = c.mosaic_ll - c.het_ll;
    let read = c.read_llr.expect("resolving reads");
    // Past the total switch gain, but the resolving reads carry well under 2 nats of it.
    assert!(gain >= d.mosaic_switch_min_llr, "gain {gain}");
    assert!(
        (0.0..d.mosaic_switch_min_read_llr).contains(&read),
        "{read}"
    );
    assert!(het_as_mosaic(&c, &tbl).is_none());
    let loose = ShortModelParams {
        mosaic_switch_min_read_llr: 0.0,
        ..d
    };
    let tbl = sca12_like(40, true, &loose);
    let c = het_contest(&[0, 1], &tbl).expect("eligible het");
    assert!(het_as_mosaic(&c, &tbl).is_some());
}

#[test]
fn het_without_resolving_reads_never_switches() {
    let loose = ShortModelParams {
        mosaic_switch_min_read_llr: 0.0,
        mosaic_switch_min_llr: 0.0,
        ..ShortModelParams::default()
    };
    let tbl = sca12_like(60, false, &loose);
    let c = het_contest(&[0, 1], &tbl).expect("eligible het");
    assert!(c.read_llr.is_none());
    assert!(c.mosaic_ll > c.het_ll, "the lean alone favours the mosaic");
    assert!(switch_margin(&c, &tbl) < 0.0);
}

/// WS-4D: a kept het the mosaic outfits on all reads by more than the prior odds (SCA12-like
/// 7:2 resolving split, a ~20 % share) is not a confident het although it is short of the
/// strict switch: its `GQ` is the mosaic's odds, near zero.
#[test]
fn het_gq_capped_by_mosaic_odds_not_switch_shortfall() {
    let d = ShortModelParams::default();
    let tbl = sca12_like(40, true, &d);
    let c = het_contest(&[0, 1], &tbl).expect("eligible het");
    assert!(c.mosaic_ll - c.het_ll > d.pass_gq.mosaic_prior_nats);
    assert!(het_gq_vs_mosaic(&c, 60, &tbl) < 3);
}

/// A balanced het (7:7 resolving reads) that beats the mosaic by more than
/// `mosaic_competitive_nats` keeps the pre-WS-4D cap (`mosaic_prior_nats` = 1e9); with the
/// cap always on (`k` = 1e9) its `GQ` drops.
#[test]
fn balanced_het_gq_not_capped() {
    let mut d = ShortModelParams::default();
    let (mut ra, mut rb) = (Vec::new(), Vec::new());
    for (x, y) in [(0.1, 1e-6), (1e-6, 0.1)] {
        ra.extend(std::iter::repeat_n(x, 7));
        rb.extend(std::iter::repeat_n(y, 7));
    }
    let mut tbl = ModelTables {
        frd_rates: vec![1e-9; ra.len()],
        n_local: ra.len(),
        points: vec![point(18, 1.4, ra), point(33, 1.4, rb)],
        pirr_counts: Vec::new(),
        params: d,
        read_len: 150.0,
    };
    let c = het_contest(&[0, 1], &tbl).expect("eligible het");
    // 7:7 loses to the best mosaic share (0.3) by 1.22 nats: exempt at k = 1.
    d.pass_gq.mosaic_competitive_nats = 1.0;
    tbl.params = d;
    assert!(c.mosaic_ll - c.het_ll < -1.0);
    let gq = het_gq_vs_mosaic(&c, 60, &tbl);
    d.pass_gq.mosaic_prior_nats = 1e9;
    tbl.params = d;
    assert_eq!(gq, het_gq_vs_mosaic(&c, 60, &tbl));
    d.pass_gq.mosaic_prior_nats = 5.5;
    d.pass_gq.mosaic_competitive_nats = 1e9;
    tbl.params = d;
    assert!(het_gq_vs_mosaic(&c, 60, &tbl) < gq, "always-on cap bites");
}
