//! Three-copy genotypes (47,XXX) at depth (#41): the third allele must not drop out of the
//! candidate list because every state but the best has a haploid probability of `0.0`.
//! Synthetic, error-free 150 bp pairs.

use std::error::Error;

use tralala_core::catalog::{Karyotype, parse_trgt_catalog};
use tralala_core::genotype::{GenotypeConfig, LocusCall, genotype_locus};

#[path = "short_common.rs"]
mod short_common;
use short_common::{add_flank_background_pairs, build_synth_window, tile_haplotype_short_pairs};

type TestResult = Result<(), Box<dyn Error>>;

/// `truth` (units) tiled every `step` bp, `reps` times.
fn call(truth: [usize; 3], (step, reps): (usize, usize)) -> Result<LocusCall, Box<dyn Error>> {
    let locus = parse_trgt_catalog("chrX\t2000\t2060\tID=X3;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let win = build_synth_window(locus[0].clone(), &b"CAG".repeat(20), 77)?;
    let mut reads = Vec::new();
    add_flank_background_pairs(&mut reads, &win, 100, 420);
    for (h, units) in truth.iter().enumerate() {
        for r in 0..reps {
            let tag = format!("h{h}r{r}");
            let tiling = (step, 420 + 3 * r);
            tile_haplotype_short_pairs(&mut reads, &win, &b"CAG".repeat(*units), &tag, tiling);
        }
    }
    let cfg = GenotypeConfig {
        sex: Karyotype::Xxx,
        ..GenotypeConfig::default()
    };
    Ok(genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None))
}

/// 15x to 300x per copy. A long allele keeps the short-read model's one-unit bias at depth.
#[test]
fn every_allele_of_a_deep_triple_is_called() -> TestResult {
    let truths = [
        [20_usize, 24, 60],
        [20, 21, 30],
        [30, 30, 38],
        [20, 30, 80],
        [20, 20, 20],
    ];
    for truth in truths {
        for depth in [(20, 1), (4, 1), (4, 4)] {
            let c = call(truth, depth)?;
            assert_eq!(c.alleles.len(), 3, "{truth:?} {depth:?}");
            for (a, t) in c.alleles.iter().zip(truth) {
                let slack = u32::from(t > 50);
                let t = u32::try_from(t)?;
                assert!(a.repcn.abs_diff(t) <= slack, "{truth:?} {depth:?}: {c:?}");
                // Gaps in the candidate list used to widen an enclosed allele's interval (8-52).
                assert!(a.ci_hi - a.ci_lo <= 2 * slack, "{truth:?} {depth:?}: {c:?}");
            }
        }
    }
    Ok(())
}
