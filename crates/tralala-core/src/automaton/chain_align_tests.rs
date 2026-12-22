//! The bit-parallel distance and the banded alignment against the full tables they replace.

use super::reference;
use super::{ChainPattern, align_chain_to_guide};
use crate::rng::RngStream;

fn pick(rng: &mut RngStream, n: usize) -> usize {
    usize::try_from(rng.below(u64::try_from(n).unwrap_or(1))).unwrap_or(0)
}

fn symbol(rng: &mut RngStream, n: usize) -> u16 {
    u16::try_from(pick(rng, n)).unwrap_or(0)
}

/// A copy of `c` with `rate` per mille each of relabelled, lost and extra units.
fn noisy(rng: &mut RngStream, c: &[u16], (alphabet, rate): (usize, usize)) -> Vec<u16> {
    let mut out = Vec::new();
    for &u in c {
        match pick(rng, 1000) {
            x if x < rate => out.push(symbol(rng, alphabet)),
            x if x < 2 * rate => {}
            x if x < 3 * rate => out.extend([u, symbol(rng, alphabet)]),
            _ => out.push(u),
        }
    }
    out
}

/// Random chain pairs (unrelated, or noisy copies; pure runs to eight symbols; 0-200 units,
/// so across 64-bit words) get the full tables' distance, and the very same slot mapping with
/// every tie broken alike, whatever slots are `lone`.
#[test]
fn chain_alignment_equals_the_full_tables() {
    let mut rng = RngStream::new(4, "chain-align");
    let mut scratch = Vec::new();
    for case in 0..4_000 {
        let alphabet = 1 + pick(&mut rng, 8);
        let max_len = [6, 70, 200][pick(&mut rng, 3)];
        let len = pick(&mut rng, max_len);
        // Mostly one motif, as in a pure tract, or uniform.
        let mostly_pure = pick(&mut rng, 2) == 0;
        let guide: Vec<u16> = (0..len)
            .map(|_| {
                if mostly_pure && pick(&mut rng, 10) > 0 {
                    0
                } else {
                    symbol(&mut rng, alphabet)
                }
            })
            .collect();
        let read = if pick(&mut rng, 4) == 0 {
            let l = pick(&mut rng, max_len);
            (0..l).map(|_| symbol(&mut rng, alphabet)).collect()
        } else {
            let rate = [2, 20, 100, 250][pick(&mut rng, 4)];
            noisy(&mut rng, &guide, (alphabet, rate))
        };
        let lone: Vec<bool> = match pick(&mut rng, 3) {
            0 => Vec::new(),
            1 => vec![true; len],
            _ => (0..len).map(|_| pick(&mut rng, 5) == 0).collect(),
        };
        let pattern = ChainPattern::new(&guide);
        assert_eq!(
            pattern.distance(&read, &mut scratch),
            reference::unit_chain_distance(&guide, &read),
            "case {case}: distance of {guide:?} and {read:?}"
        );
        assert_eq!(
            align_chain_to_guide(&read, (&guide, &pattern), &lone),
            reference::align_chain_to_guide(&read, &guide, &lone),
            "case {case}: {read:?} on {guide:?}, lone {lone:?}"
        );
    }
}
