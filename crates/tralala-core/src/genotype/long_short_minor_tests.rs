//! A few-read minority far below the major allele is the short allele (lrp ONT panel).

use super::tests::split_sizes;
use crate::genotype::types::AssayMode;

#[test]
fn two_reads_far_below_the_major_allele_are_the_short_allele() -> Result<(), String> {
    // lrp SCA_EP400 2 x 30 under 7 x 106 and SCA7_ATXN7 2 x 11 under 4 x 30 were called homozygous.
    for (short, long, n) in [(30, 106, 7), (11, 30, 4)] {
        let units = [vec![short; 2], vec![long; n]].concat();
        assert_eq!(
            split_sizes(&units, AssayMode::Wgs)?,
            Some((2, n)),
            "{short}/{long}"
        );
    }
    Ok(())
}

#[test]
fn two_reads_less_than_half_shorter_stay_homozygous() -> Result<(), String> {
    // Not past the single-read ratio (2) of the major allele: no allele from two reads.
    let units = [vec![20; 2], vec![30; 28]].concat();
    assert_eq!(split_sizes(&units, AssayMode::Wgs)?, None);
    Ok(())
}
