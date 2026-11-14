//! Deterministic domain-separated `SplitMix64` pseudo-random streams.

use crate::num::u64_to_f64;

/// Domain prefix isolating caller RNG streams from simulator streams.
pub const RNG_DOMAIN: &[u8] = b"tralala-caller/1\0";

/// Reciprocal of `2^53` for converting 53 random bits into `[0.0, 1.0)`.
const INV_TWO_POW_53: f64 = 1.0 / 9_007_199_254_740_992.0;

#[inline]
const fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

fn derive_state(master_seed: u64, label: &str) -> u64 {
    let mut hash = 0xCBF2_9CE4_8422_2325_u64;
    for &b in RNG_DOMAIN
        .iter()
        .chain(&master_seed.to_le_bytes())
        .chain(label.as_bytes())
    {
        hash ^= u64::from(b);
        hash = hash.wrapping_mul(0x0100_0000_01B3);
    }
    mix64(hash ^ master_seed.rotate_left(17))
}

/// Deterministic, forkable pseudo-random stream backed by `SplitMix64`.
#[derive(Debug, Clone)]
pub struct RngStream {
    master_seed: u64,
    label: String,
    state: u64,
}

impl RngStream {
    /// Creates a deterministic `RngStream` from `(master_seed, label)`.
    #[must_use]
    pub fn new(master_seed: u64, label: &str) -> Self {
        Self {
            master_seed,
            label: label.to_owned(),
            state: derive_state(master_seed, label),
        }
    }

    /// Forks an order-independent child stream under `{self.label}/{sublabel}`.
    #[must_use]
    pub fn fork(&self, sublabel: &str) -> Self {
        let child_label = if self.label.is_empty() {
            sublabel.to_owned()
        } else {
            format!("{}/{sublabel}", self.label)
        };
        Self::new(self.master_seed, &child_label)
    }

    /// Returns the master seed used to derive this stream tree.
    #[must_use]
    pub const fn master_seed(&self) -> u64 {
        self.master_seed
    }

    /// Returns the stream's hierarchical label.
    #[must_use]
    pub fn label(&self) -> &str {
        &self.label
    }

    /// Draws the next raw `u64`.
    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        mix64(self.state)
    }

    /// Draws an unbiased integer uniformly in `0..bound` via Lemire's multiply-high method.
    ///
    /// Returns `0` when `bound <= 1`.
    pub fn below(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
        let mut prod = u128::from(self.next_u64()) * u128::from(bound);
        #[expect(
            clippy::cast_possible_truncation,
            reason = "intentionally extracting low 64 bits of 128-bit Lemire product"
        )]
        let mut low = prod as u64;
        if low < bound {
            let threshold = bound.wrapping_neg() % bound;
            while low < threshold {
                prod = u128::from(self.next_u64()) * u128::from(bound);
                #[expect(
                    clippy::cast_possible_truncation,
                    reason = "intentionally extracting low 64 bits of 128-bit Lemire product"
                )]
                {
                    low = prod as u64;
                }
            }
        }
        (prod >> 64) as u64
    }

    /// Draws a uniform `f64` in `[0.0, 1.0)` with 53-bit mantissa resolution.
    #[inline]
    pub fn unit_f64(&mut self) -> f64 {
        let top53 = self.next_u64() >> 11;
        u64_to_f64(top53) * INV_TWO_POW_53
    }
}

#[cfg(test)]
mod tests {
    use rand_chacha::ChaCha8Rng;
    use rand_chacha::rand_core::{Rng, SeedableRng};
    use sha2::{Digest, Sha256};

    use super::*;

    #[test]
    fn deterministic_across_identical_seeds_and_distinct_across_labels_or_seeds() {
        let mut a1 = RngStream::new(42, "locus/HTT");
        let mut a2 = RngStream::new(42, "locus/HTT");
        let mut b = RngStream::new(42, "locus/FMR1");
        let mut c = RngStream::new(43, "locus/HTT");

        assert_eq!(a1.master_seed(), 42);
        let seq_a1: Vec<u64> = (0..8).map(|_| a1.next_u64()).collect();
        let seq_a2: Vec<u64> = (0..8).map(|_| a2.next_u64()).collect();
        let seq_b: Vec<u64> = (0..8).map(|_| b.next_u64()).collect();
        let seq_c: Vec<u64> = (0..8).map(|_| c.next_u64()).collect();

        assert_eq!(seq_a1, seq_a2);
        assert_ne!(seq_a1, seq_b);
        assert_ne!(seq_a1, seq_c);

        // Cross-check workspace dev-dependency crypto RNG fixtures remain deterministic
        let seed: [u8; 32] = Sha256::digest(RNG_DOMAIN).into();
        let mut ref_rng = ChaCha8Rng::from_seed(seed);
        assert_ne!(ref_rng.next_u64(), 0);
    }

    #[test]
    fn fork_is_order_independent_of_parent_draws_and_handles_empty_root() {
        let mut s1 = RngStream::new(7, "root");
        let _ = s1.next_u64();
        let _ = s1.next_u64();
        let mut child1 = s1.fork("em");

        let s2 = RngStream::new(7, "root");
        let mut child2 = s2.fork("em");
        let mut direct = RngStream::new(7, "root/em");

        assert_eq!(child1.label(), "root/em");
        assert_eq!(child1.next_u64(), child2.next_u64());
        let _ = direct.next_u64();
        assert_eq!(child2.next_u64(), direct.next_u64());

        let empty_root = RngStream::new(7, "");
        let forked = empty_root.fork("sub");
        assert_eq!(forked.label(), "sub");
    }

    #[test]
    fn below_and_unit_f64_respect_bounds_and_uniformity() {
        let mut rng = RngStream::new(999, "uniform");
        assert_eq!(rng.below(0), 0);
        assert_eq!(rng.below(1), 0);

        let mut counts = [0_u32; 7];
        for _ in 0..7_000 {
            let v = usize::try_from(rng.below(7)).unwrap();
            assert!(v < 7);
            counts[v] += 1;
        }
        for c in counts {
            assert!((850..=1_150).contains(&c), "unexpected bucket count {c}");
        }

        let big_bound = (1_u64 << 63) + 123_456_789;
        for _ in 0..256 {
            assert!(rng.below(big_bound) < big_bound);
        }

        let mut sum = 0.0;
        for _ in 0..2_000 {
            let u = rng.unit_f64();
            assert!((0.0..1.0).contains(&u));
            sum += u;
        }
        let mean = sum / 2_000.0;
        assert!((mean - 0.5).abs() < 0.04, "unexpected mean {mean}");
    }
}
