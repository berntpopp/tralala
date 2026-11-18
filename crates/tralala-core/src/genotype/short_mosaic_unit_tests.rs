use super::super::{GridPoint, ModelTables};
use super::{het_as_mosaic, het_contest, het_gq_vs_mosaic, switch_margin};
use crate::genotype::params::ShortModelParams;

fn point(repcn: u32, big_lambda: f64, frag_rates: Vec<f64>) -> GridPoint {
    GridPoint {
        long_rates: Vec::new(),
        repcn,
        len_bp: 3 * repcn,
        branch_idx: 0,
        ln_prior: 0.0,
        big_lambda,
        irr_lambda: 0.0,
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
        partial_runs: (0, Vec::new()),
        frd_rates: vec![1e-9; ra.len()],
        n_local: ra.len(),
        points: vec![point(18, 28.9, ra), point(33, 31.7, rb)],
        pirr_counts: Vec::new(),
        dropout: None,
        params: *params,
        read_len: 150.0,
        temper: None,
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

/// DM1-like 19/19 with a 34-unit minority (WS-7G): 10 reads only the 19 explains, 2 only the
/// 34, 30 neutral. The mosaic fits better than the het but short of the `GT` switch, so the
/// kept het's `GQ` must not clear the short-read `LowGQ` floor on the switch bar alone.
#[test]
fn het_that_fits_worse_than_its_mosaic_keeps_no_pass_gq() {
    let mut d = ShortModelParams::default();
    d.mosaic_gq.min_llr = 5.5; // opt-in: the default keeps the switch bar
    let (mut ra, mut rb) = (vec![0.05; 30], vec![0.05; 30]);
    for (x, y, n) in [(0.1, 1e-16, 10), (1e-16, 0.1, 2)] {
        ra.extend(std::iter::repeat_n(x, n));
        rb.extend(std::iter::repeat_n(y, n));
    }
    let mut tbl = sca12_like(0, false, &d);
    (tbl.frd_rates, tbl.n_local) = (vec![1e-10; ra.len()], ra.len());
    tbl.points = vec![point(19, 30.0, ra), point(34, 30.0, rb)];
    let c = het_contest(&[0, 1], &tbl).expect("eligible het");
    let gain = c.mosaic_ll - c.het_ll;
    assert!(
        (0.0..d.mosaic_switch_min_llr).contains(&gain),
        "gain {gain}"
    );
    assert!(het_as_mosaic(&c, &tbl).is_none());
    let gq = het_gq_vs_mosaic(&c, 41, &tbl);
    assert!(gq < d.pass_gq.low_gq_below_short, "GQ {gq}");
}
