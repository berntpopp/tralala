//! The homolog gate of a partial's far-flank ratios ([`super::homolog_gate`]): a paralog tail
//! that fits a diverged flank far better than the far flank reads flat, while a tail that
//! continues the repeat or reads the far flank (with a few errors) keeps its weights exactly.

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
/// the near junction) for every allele of `0..=tail` bp, at homolog margin `margin`.
fn log_weights(tail: &[u8], flank: &[u8], margin: f64) -> Vec<f64> {
    let p = ShortModelParams {
        partial_far_homolog_margin: margin,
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

fn margin() -> f64 {
    ShortModelParams::default().partial_far_homolog_margin
}

/// Weights equal to the old scoring (no homolog hypothesis), bit for bit.
fn assert_unchanged(t: &[u8], flank: &[u8]) {
    let (old, new) = (
        log_weights(t, flank, f64::INFINITY),
        log_weights(t, flank, margin()),
    );
    for (len, (a, b)) in old.iter().zip(&new).enumerate() {
        assert_eq!(a.to_bits(), b.to_bits(), "len {len}: {a} vs {b}");
    }
}

/// HG002 chr7:69088306: a paralog's tail reads 60 bp like the far flank at 80% identity after
/// 9 units. It scored that allele 20+ nats over one a unit longer, more than 6 enclosing reads;
/// as a homolog's its far end now says nothing.
#[test]
fn a_paralog_tail_is_flattened() {
    let (flank, paralog) = flanks(5);
    let t = tail(&paralog[60..], 9);
    let (fit, longer) = (9 * UNIT.len(), 10 * UNIT.len());
    let old = log_weights(&t, &flank, f64::INFINITY);
    assert!(
        old[fit] - old[longer] > 20.0,
        "old {} {}",
        old[fit],
        old[longer]
    );
    let new = log_weights(&t, &flank, margin());
    assert!(new.iter().all(|&x| x == 0.0), "{new:?}");
}

/// A long allele's partial whose tail continues the repeat to the read end keeps every weight.
#[test]
fn a_tail_continuing_the_repeat_keeps_its_evidence() {
    let (flank, _) = flanks(5);
    assert_unchanged(&UNIT.repeat(30), &flank);
}

/// A clean read of 80 reference far-flank bases supports its allele by 100+ nats, uncapped.
#[test]
fn a_clean_flank_read_keeps_its_full_support() {
    let (flank, _) = flanks(5);
    let t = tail(&flank[40..], 10);
    let w = log_weights(&t, &flank, margin());
    assert!(w[10 * UNIT.len()] > 100.0, "{}", w[10 * UNIT.len()]);
    assert_unchanged(&t, &flank);
}

/// CHM chr1:27489453 style: a read of a duplicated, locus-like flank with a few errors (4 in
/// 70 bases) fits a homolog only slightly better than the locus; it keeps its weights.
#[test]
fn a_flank_read_with_a_few_errors_is_not_flattened() {
    let (flank, _) = flanks(5);
    let mut overhang = flank[50..].to_vec();
    for i in [5, 22, 39, 56] {
        overhang[i] = if overhang[i] == b'A' { b'C' } else { b'A' };
    }
    assert_unchanged(&tail(&overhang, 11), &flank);
}
