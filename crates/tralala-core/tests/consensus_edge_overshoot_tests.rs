//! A copy whose last unit ends in the trailing partial unit's base (`(GT)14 GG` + `G`) is not
//! called one base long (#97): its reads parsed the extra `G` into an inner unit (`GTG`), so the
//! unit slots already held it when the tract's edge `G` was added (#96), and the #92 half-unit
//! tie credit counted that `GTG` as a tie, rounding the unit target up.

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{GenotypeConfig, TechMode, genotype_locus};
use tralala_core::rng::RngStream;

#[path = "long_common.rs"]
mod long_common;
use long_common::*;

/// `truth` with each base substituted, deleted or doubled at `err / 3` each (`err = 0`: clean).
fn noisy(truth: &[u8], err: f64, rng: &mut RngStream) -> Vec<u8> {
    let mut out = Vec::with_capacity(truth.len() + 4);
    for &b in truth {
        let roll = rng.unit_f64();
        if roll < err / 3.0 {
            out.push(if b == b'A' { b'C' } else { b'A' });
        } else if roll < 2.0 * err / 3.0 {
        } else if roll < err {
            out.extend_from_slice(&[b, b]);
        } else {
            out.push(b);
        }
    }
    out
}

/// Allele sizes (bp, sorted) of 30 reads of `hap` at the `(GT)34 G` interval, on `tech` with
/// per-base error `err`.
fn call_sizes(hap: &[u8], (tech, err, seed): (TechMode, f64, u64)) -> TestResult<Vec<u32>> {
    let bed = "chr15\t74894039\t74894108\tID=MPI_AC;MOTIFS=GT;STRUC=(GT)n\n";
    let locus = parse_trgt_catalog(bed)?.remove(0);
    let tract = [b"GT".repeat(34), b"G".to_vec()].concat();
    let win = build_long_window(locus, &tract, 97)?;
    let mut rng = RngStream::new(seed, "tralala-caller/1\0");
    let q = if err > 0.0 { (0.95, 20) } else { (0.999, 35) };
    let reads: Vec<_> = (0..30)
        .map(|i| {
            let seq = noisy(hap, err, &mut rng);
            make_spanning_long_read(format!("r{i}").as_bytes(), &win, &seq, None, q)
        })
        .collect();
    let cfg = GenotypeConfig {
        tech,
        ..GenotypeConfig::default()
    };
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    let mut sizes: Vec<u32> = call.alleles.iter().map(|a| a.allele_bp).collect();
    sizes.sort_unstable();
    Ok(sizes)
}

/// Sim referee `lastT_copyflank_G` (`(GT)n` at n = 10/15/24, the interval holding the trailing
/// `G`): the copy `(GT)(n-1) GGG` and the plain `(GT)n G` are both `2n + 1` bp, clean (`HiFi`)
/// and with 3 % indel-and-substitution noise (ONT).
#[test]
fn copy_ending_in_the_edge_base_keeps_its_read_length() -> TestResult {
    for n in [10, 15, 24] {
        let want = vec![u32::try_from(2 * n + 1)?; 2];
        for hap in [
            [b"GT".repeat(n - 1), b"GGG".to_vec()].concat(),
            [b"GT".repeat(n), b"G".to_vec()].concat(),
        ] {
            let at = String::from_utf8_lossy(&hap).into_owned();
            assert_eq!(
                call_sizes(&hap, (TechMode::HiFi, 0.0, 1))?,
                want,
                "HiFi {at}"
            );
            for seed in [3, 4, 5] {
                let got = call_sizes(&hap, (TechMode::Ont, 0.03, seed))?;
                assert_eq!(got, want, "ONT {at} seed {seed}");
            }
        }
    }
    Ok(())
}
