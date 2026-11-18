use super::*;

/// C9 13/23 called 13/13 at `GQ` 21: a 22-unit partial is no stutter read of 13, so it takes
/// the long floor; a run within `long_partial_gap_units` of the allele keeps `short_floor_eps`.
#[test]
fn partial_run_past_stutter_takes_the_long_floor() {
    let g = ReadGuardParams {
        long_partial_floor: 1e-4,
        ..ReadGuardParams::DEFAULT
    };
    let eps = 0.05;
    let off = ReadGuardParams {
        long_partial_floor: 1.0,
        ..g
    };
    assert!((off.partial_floor(eps, 22, 13) - eps).abs() < 1e-15, "off");
    assert!((g.partial_floor(eps, 22, 13) - g.long_partial_floor).abs() < 1e-15);
    assert!(g.long_partial_floor < eps);
    assert!((g.partial_floor(eps, 16, 13) - eps).abs() < 1e-15);
    assert!((g.partial_floor(eps, 17, 13) - g.long_partial_floor).abs() < 1e-15);
    assert!(
        (g.partial_floor(1e-4, 22, 13) - 1e-4).abs() < 1e-15,
        "never raises a floor"
    );
}

/// FXS 30/30 with one chimeric 22-unit enclosing read: its background rises to the outlier
/// share of its best rate, so it costs `ln 1e3`, not the stutter tail (`e^-14`). Two reads
/// within a unit of each other found an allele and keep their background, and a lone read
/// among fewer than `enclosing_outlier_min_others` others is no outlier.
#[test]
fn lone_enclosing_read_floors_at_share_of_best_rate() {
    let g = ReadGuardParams::DEFAULT;
    // Reads: 0 best at 22 (alone, shortest), 1-3 best at 30 or 31, 4 past `n_enc`.
    let (c22, c30, c31) = (
        [0.08_f64, 1e-14, 1e-14, 1e-14, 0.5],
        [1e-14_f64, 0.04, 0.01, 0.04, 0.5],
        [1e-14_f64, 0.01, 0.04, 0.01, 0.5],
    );
    let pts = [(22, &c22[..]), (30, &c30[..]), (31, &c31[..])];
    let mut frd = vec![1e-11; 5];
    g.floor_enclosing(&mut frd, 4, &pts.into_iter());
    assert!((frd[0] - 8e-5).abs() < 1e-12, "{frd:?}");
    assert!(
        frd[1..].iter().all(|&x| (x - 1e-11).abs() < 1e-20),
        "{frd:?}"
    );
    let mut frd = vec![1e-11; 5];
    g.floor_enclosing(&mut frd, 4, &[(30, &c30[..]), (36, &c22[..])].into_iter());
    assert!(
        (frd[0] - 1e-11).abs() < 1e-20,
        "a lone longer read keeps it: {frd:?}"
    );
    // SCA2 22/32 (CTG,TTG) at 30x: one read at 22, two at 32. Two others are no majority the
    // lone read stands out from: the guard stays off.
    let mut frd = vec![1e-11; 5];
    g.floor_enclosing(&mut frd, 3, &[(22, &c22[..]), (32, &c30[..])].into_iter());
    assert!(
        (frd[0] - 1e-11).abs() < 1e-20,
        "a lone read among 2 others keeps it: {frd:?}"
    );
    let off = ReadGuardParams {
        enclosing_outlier_frac: 0.0,
        ..g
    };
    let mut frd = vec![1e-11; 5];
    off.floor_enclosing(&mut frd, 4, &pts.into_iter());
    assert!((frd[0] - 1e-11).abs() < 1e-20);
}

/// The long floor is per genotype: it bites only when fewer than `min_reads` partials outgrow
/// the genotype's longest allele. A lone 22-unit partial on C9 13/13 has no allele and no
/// mosaic to stand on; many on a hom are a mosaic expansion's, which the share fit absorbs.
#[test]
fn long_floor_bites_only_on_few_unexplained_partials() {
    let g = ReadGuardParams {
        long_partial_floor: 1e-4,
        ..ReadGuardParams::DEFAULT
    };
    assert!(g.few_long(&[15, 22, 9], 13, 2), "one 22 past 13+3");
    assert!(!g.few_long(&[15, 22, 9], 23, 2), "23 explains the 22");
    assert!(!g.few_long(&[15, 16, 9], 13, 2), "stutter only");
    assert!(
        !g.few_long(&[34, 33, 35, 19], 19, 2),
        "a mosaic's many long partials"
    );
    let off = ReadGuardParams {
        long_partial_floor: 1.0,
        ..g
    };
    assert!(!off.few_long(&[22], 13, 2), "off");
}
