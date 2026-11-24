//! The homolog hypothesis of a partial's far-flank ratios ([`super::homolog_mix`]): a paralog
//! tail that matches the far flank only at a homolog's divergence reads flat, while a tail that
//! continues the repeat or reads the reference flank keeps its weights.

use super::{far_end_llrs, partial_far_weight};
use crate::genotype::params::ShortModelParams;
use crate::rng::RngStream;

const FLOOR: f64 = 0.05;
const UNIT: &[u8] = b"GATA";

/// A 120 bp random left flank; `diverge`: every such base of it replaced by another (a paralog).
fn flanks(diverge: usize) -> (Vec<u8>, Vec<u8>) {
    let mut rng = RngStream::new(11, "tralala-caller/1\0farflank");
    let mut base = || b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)];
    let flank: Vec<u8> = (0..120).map(|_| base()).collect();
    let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
    let paralog = (flank.iter().enumerate())
        .map(|(i, &b)| if i % diverge == 0 { other(b) } else { b })
        .collect();
    (flank, paralog)
}

/// Log weights of a right-anchored partial's `tail` (its overhang first, `units` of `GATA` up to
/// the near junction) for every allele of `0..=tail` bp, at `prior`.
fn log_weights(tail: &[u8], flank: &[u8], prior: f64) -> Vec<f64> {
    let p = ShortModelParams {
        partial_far_homolog_prior: prior,
        ..ShortModelParams::default()
    };
    let qual = vec![37; tail.len()];
    let k_max = p.partial_far_flank_max_bp.min(tail.len()).min(flank.len());
    let far = far_end_llrs((tail, &qual), (flank, true, k_max), (UNIT.len(), 0.9), &p);
    (0..=tail.len())
        .map(|len| partial_far_weight(&far, (tail.len(), len), FLOOR).ln())
        .collect()
}

fn tail(overhang: &[u8], units: usize) -> Vec<u8> {
    [overhang, &UNIT.repeat(units)].concat()
}

/// HG002 chr7:69088306: a paralog's tail reads 60 bp like the far flank at 80% identity after
/// 9 units. It scored that allele 20+ nats over one a unit longer, more than 6 enclosing reads;
/// as a homolog's it now reads flat.
#[test]
fn a_paralog_tail_does_not_outweigh_enclosing_reads() {
    let (flank, paralog) = flanks(5);
    let t = tail(&paralog[60..], 9);
    let (fit, longer) = (9 * UNIT.len(), 10 * UNIT.len());
    let old = log_weights(&t, &flank, 0.0);
    assert!(
        old[fit] - old[longer] > 20.0,
        "old {} {}",
        old[fit],
        old[longer]
    );
    let new = log_weights(
        &t,
        &flank,
        ShortModelParams::default().partial_far_homolog_prior,
    );
    let spread = new.iter().fold(f64::NEG_INFINITY, |m, &x| m.max(x))
        - new.iter().fold(f64::INFINITY, |m, &x| m.min(x));
    assert!(spread < 1.0, "spread {spread}: {new:?}");
}

/// A long allele's partial whose tail continues the repeat to the read end keeps every weight:
/// alleles holding it 1, shorter ones the floor (the evidence long alleles rest on).
#[test]
fn a_tail_continuing_the_repeat_keeps_its_evidence() {
    let (flank, _) = flanks(5);
    let t = UNIT.repeat(30);
    let old = log_weights(&t, &flank, 0.0);
    let new = log_weights(
        &t,
        &flank,
        ShortModelParams::default().partial_far_homolog_prior,
    );
    for (len, (a, b)) in old.iter().zip(&new).enumerate() {
        assert!((a - b).abs() < 1e-12, "len {len}: {a} vs {b}");
    }
}

/// A tail reading the reference far flank (one Q37 error in 40 bases) keeps its best allele and
/// its ratios against alleles a unit or two off; only alleles it rejects by more than about
/// `-ln(prior)` nats are capped there.
#[test]
fn a_reference_flank_tail_keeps_its_near_allele_ratios() {
    let (flank, _) = flanks(5);
    let mut overhang = flank[80..].to_vec();
    overhang[10] = if overhang[10] == b'A' { b'C' } else { b'A' };
    let t = tail(&overhang, 10);
    let fit = 10 * UNIT.len();
    let old = log_weights(&t, &flank, 0.0);
    let new = log_weights(
        &t,
        &flank,
        ShortModelParams::default().partial_far_homolog_prior,
    );
    let best = |w: &[f64]| (0..w.len()).fold(0, |m, i| if w[i] > w[m] { i } else { m });
    assert_eq!((best(&old), best(&new)), (fit, fit));
    for len in fit - 2 * UNIT.len()..=fit + 2 * UNIT.len() {
        let (a, b) = (old[fit] - old[len], new[fit] - new[len]);
        assert!((a - b).abs() < 0.05 || b > 20.0, "len {len}: {a} vs {b}");
    }
}
