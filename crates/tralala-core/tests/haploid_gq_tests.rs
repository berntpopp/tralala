//! A hemizygous (`ploidy` 1) short-read call is scored as one allele at the full locus depth
//! (#82): at the same per-copy depth it is never less certain than a diploid hom call.

use std::error::Error;

use tralala_core::catalog::{Karyotype, parse_trgt_catalog};
use tralala_core::genotype::{GenotypeConfig, LocusCall, genotype_locus};

type TestResult = Result<(), Box<dyn Error>>;

#[path = "short_common.rs"]
mod short_common;
use short_common::*;

/// `copies` tilings of `(CGG)units` at one pair per `step` bp on a chrX locus called as `sex`.
fn call_cgg(
    units: usize,
    sex: Karyotype,
    step: usize,
    copies: usize,
) -> Result<LocusCall, Box<dyn Error>> {
    let specs = parse_trgt_catalog("chrX\t2000\t2090\tID=FMR1_X;MOTIFS=CGG;STRUC=(CGG)n\n")?;
    let win = build_synth_window(specs[0].clone(), &b"CGG".repeat(30), 606)?;
    let mut reads = Vec::new();
    add_flank_background_pairs(&mut reads, &win, 15, 420);
    for c in 0..copies {
        let tag = format!("h{c}");
        tile_haplotype_short_pairs(&mut reads, &win, &b"CGG".repeat(units), &tag, (step, 420));
    }
    let cfg = GenotypeConfig {
        sex,
        ..GenotypeConfig::default()
    };
    Ok(genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None))
}

#[test]
fn haploid_at_half_depth_is_as_certain_as_a_diploid_copy() -> TestResult {
    // 35 units: enclosed by 150 bp reads; 44 units (132 bp): past read length - 2 anchors.
    for units in [35_usize, 44] {
        let cn = u32::try_from(units)?;
        // Step 7 bp ~ 43x per copy, step 14 bp ~ 21x per copy (a hemizygous chrX at 43x WGS).
        for step in [7, 14] {
            let hap = call_cgg(units, Karyotype::Xy, step, 1)?;
            let dip = call_cgg(units, Karyotype::Xx, step, 2)?;
            assert_eq!(hap.ploidy, 1);
            assert_eq!(
                hap.alleles.iter().map(|a| a.repcn).collect::<Vec<_>>(),
                [cn]
            );
            assert_eq!(
                dip.alleles.iter().map(|a| a.repcn).collect::<Vec<_>>(),
                [cn, cn]
            );
            assert!(
                hap.gq >= dip.gq,
                "u{units} step {step}: hap {} < dip {}",
                hap.gq,
                dip.gq
            );
            assert!(hap.gq >= 40, "u{units} step {step}: hap gq {}", hap.gq);
        }
    }
    Ok(())
}
