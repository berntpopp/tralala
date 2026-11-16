//! Design-B fixtures T1-T7 (issue #53): the realigner's best count is the truth.

use super::{LN_INS, best_count, count_profile, step_row};
use crate::rng::RngStream;
use crate::seq::revcomp_bytes;

const K: usize = 64;

fn rng(label: &str) -> RngStream {
    RngStream::new(53, &format!("tralala-caller/1\0{label}"))
}

fn random_dna(r: &mut RngStream, n: usize) -> Vec<u8> {
    (0..n)
        .map(|_| b"ACGT"[usize::from(r.below(4) == 1) + usize::from(r.below(4) >= 2) * 2])
        .collect()
}

/// Read bases with deterministic 0.5 % substitutions (Q30 everywhere).
fn with_errors(r: &mut RngStream, seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .map(|&b| {
            if r.below(200) == 0 {
                if b == b'A' { b'C' } else { b'A' }
            } else {
                b
            }
        })
        .collect()
}

struct Locus {
    left: Vec<u8>,
    right: Vec<u8>,
    unit: Vec<u8>,
}

impl Locus {
    fn new(label: &str, left_tail: &[u8], unit: &[u8]) -> Self {
        let mut r = rng(label);
        let mut left = random_dna(&mut r, 200 - left_tail.len());
        left.extend_from_slice(left_tail);
        Self {
            left,
            right: random_dna(&mut r, 200),
            unit: unit.to_vec(),
        }
    }

    fn haplotype(&self, repeat: &[u8]) -> Vec<u8> {
        [&self.left[..], repeat, &self.right[..]].concat()
    }

    fn profile(&self, read: &[u8]) -> Vec<f64> {
        let tpl = (
            &self.left[self.left.len() - K..],
            &self.unit[..],
            &self.right[..K],
        );
        count_profile(
            read,
            &vec![30; read.len()],
            tpl,
            read.len().div_ceil(self.unit.len()) + 1,
        )
    }
}

/// A 150 bp read starting `left_bp` before the repeat.
fn read_at(hap: &[u8], repeat_start: usize, left_bp: usize) -> Vec<u8> {
    let s = repeat_start - left_bp;
    hap[s..(s + 150).min(hap.len())].to_vec()
}

#[test]
fn t1_tcf4_period3_flank_piece_lengths() {
    let loc = Locus::new("t1", b"GGAGGAGGAGGA", b"GCA");
    let hap = loc.haplotype(&b"GCA".repeat(25));
    for piece in [9, 11, 12, 13] {
        let read = read_at(&hap, 200, piece);
        assert_eq!(best_count(&loc.profile(&read)), Some(25), "piece {piece}");
    }
}

#[test]
fn t2_gag_soft_clip_is_flank() {
    let loc = Locus::new("t2", &b"GAG".repeat(6), b"CAG");
    for n in [12, 20, 30] {
        let hap = loc.haplotype(&b"CAG".repeat(n));
        let read = read_at(&hap, 200, 25);
        assert_eq!(best_count(&loc.profile(&read)), Some(n), "n {n}");
    }
}

#[test]
fn t3_near_repeat_flank_end_is_a_lower_bound() {
    // Right flank is CAA x 7 (one mismatch per CAG unit), then unique; the read never reaches L.
    let mut loc = Locus::new("t3", b"", b"CAG");
    loc.right.splice(0..0, b"CAA".repeat(7));
    let n = 60;
    let hap = loc.haplotype(&b"CAG".repeat(n));
    let read = hap[200 + 3 * n - 130..200 + 3 * n + 20].to_vec();
    let prof = loc.profile(&read);
    let best = prof.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let k = best_count(&prof).unwrap_or(0);
    assert!(
        k <= 44,
        "lower bound {k} must not exceed the units in the read"
    );
    assert!(
        (prof[prof.len() - 1] - best).abs() < 1e-9,
        "profile must stay flat above k"
    );
    assert!(prof[k - 1] < best - 1.0, "k - 1 units must be rejected");
}

#[test]
fn t4_frda_poly_a_both_strands() {
    let loc = Locus::new("t4", &b"A".repeat(12), b"GAA");
    // Minus-strand view of the same locus: TTC repeat, poly-T now on the right.
    let rc_loc = Locus {
        left: revcomp_bytes(&loc.right),
        right: revcomp_bytes(&loc.left),
        unit: b"TTC".to_vec(),
    };
    for k in [8, 19, 33, 34] {
        let hap = loc.haplotype(&b"GAA".repeat(k));
        let lb = (150 - 3 * k).saturating_sub(20).clamp(15, 40);
        let read = read_at(&hap, 200, lb);
        assert_eq!(best_count(&loc.profile(&read)), Some(k), "fwd k {k}");
        let mate = revcomp_bytes(&read);
        assert_eq!(best_count(&rc_loc.profile(&mate)), Some(k), "rc k {k}");
        // The off-target mate arrives reverse-complemented; the oriented read is its rc.
        assert_eq!(
            best_count(&loc.profile(&revcomp_bytes(&mate))),
            Some(k),
            "rc k {k}"
        );
    }
}

#[test]
fn t5_snp_in_poly_a_single_and_shared() {
    let k = 20;
    for d in 1..=6 {
        let mut loc = Locus::new("t5", &b"A".repeat(12), b"GAA");
        let snp = loc.left.len() - d;
        let mut hap = loc.haplotype(&b"GAA".repeat(k));
        hap[snp] = b'G';
        // (a) single read with the SNP against the reference flank.
        assert_eq!(
            best_count(&loc.profile(&read_at(&hap, 200, 25))),
            Some(k),
            "single d {d}"
        );
        // (b) shared SNP: every read of a 10-read set (errors drawn per read) still calls k.
        let mut r = rng(&format!("t5/{d}"));
        for _ in 0..10 {
            let lb = 20 + usize::try_from(r.below(20)).unwrap_or(0);
            let read = with_errors(&mut r, &read_at(&hap, 200, lb));
            assert_eq!(best_count(&loc.profile(&read)), Some(k), "shared d {d}");
        }
        loc.left[snp] = b'G';
        assert_eq!(
            best_count(&loc.profile(&read_at(&hap, 200, 25))),
            Some(k),
            "patched d {d}"
        );
    }
}

#[test]
fn t6_interruption_inside_repeat_counts_as_repeat() {
    let loc = Locus::new("t6", b"", b"CAG");
    let rep = [b"CAG".repeat(10), b"CAA".to_vec(), b"CAG".repeat(9)].concat();
    let read = read_at(&loc.haplotype(&rep), 200, 30);
    assert_eq!(best_count(&loc.profile(&read)), Some(20));
}

#[test]
fn t7_thread_and_order_invariance() {
    let loc = Locus::new("t7", &b"A".repeat(12), b"GAA");
    let hap = loc.haplotype(&b"GAA".repeat(19));
    let mut r = rng("t7");
    let reads: Vec<Vec<u8>> = (0..16)
        .map(|i| with_errors(&mut r, &read_at(&hap, 200, 10 + i * 3)))
        .collect();
    let serial: Vec<Vec<u64>> = reads
        .iter()
        .map(|x| loc.profile(x).iter().map(|v| v.to_bits()).collect())
        .collect();
    let threaded: Vec<Vec<u64>> = std::thread::scope(|s| {
        let hs: Vec<_> = reads
            .iter()
            .rev()
            .map(|x| {
                s.spawn(|| {
                    loc.profile(x)
                        .iter()
                        .map(|v| v.to_bits())
                        .collect::<Vec<u64>>()
                })
            })
            .collect();
        hs.into_iter()
            .rev()
            .map(|h| h.join().unwrap_or_default())
            .collect()
    });
    assert_eq!(serial, threaded);
}

#[test]
fn t8_tail_decomposition_matches_full_dp_per_count() {
    let loc = Locus::new("t8", &b"A".repeat(12), b"GAA");
    let hap = loc.haplotype(&b"GAA".repeat(19));
    let mut r = rng("t8");
    for lb in [0, 7, 30, 60] {
        let read = with_errors(&mut r, &read_at(&hap, 200, lb));
        let prof = loc.profile(&read);
        let emis = vec![crate::automaton::qual_emission_ln(30); read.len()];
        for (n, &got) in prof.iter().enumerate() {
            let tpl = [
                &loc.left[loc.left.len() - K..],
                &loc.unit.repeat(n)[..],
                &loc.right[..K],
            ]
            .concat();
            let m = read.len();
            let mut row: Vec<f64> = (0..=m)
                .map(|j| LN_INS * f64::from(u32::try_from(j).unwrap_or(0)))
                .collect();
            let (mut cur, mut best) = (Vec::new(), row[m]);
            for &b in &tpl {
                step_row(&row, &mut cur, b, (&read, &emis));
                std::mem::swap(&mut row, &mut cur);
                best = best.max(row[m]);
            }
            assert!((got - best).abs() < 1e-9, "lb {lb} n {n}: {got} vs {best}");
        }
    }
}
