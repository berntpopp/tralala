//! The names a call can carry in `INFO/STR_FLAGS` and in a repeat record's `FILTER`: one list,
//! so that a reader of the outputs (`tralala report`) can be tested against all of them.

use crate::genotype::amplicon_bound::LONGER_READS_FLAG;
use crate::genotype::expansion_evidence::EXPANSION_EVIDENCE_FLAG;
use crate::genotype::hemizygous::HEMIZYGOUS_FLAG;
use crate::genotype::long::second_allele::{
    MISSING_HAPLOTYPE_FLAG, SECOND_ALLELE_FLAG, SECOND_COPY_FLAG, UNREAD_FLAG,
};
use crate::genotype::no_reads::THIN_EVIDENCE_FLAG;
use crate::genotype::par_split::PAR_UNRESOLVED_FLAG;
use crate::genotype::paralog_tie::PARALOG_UNRESOLVED_FLAG;
use crate::genotype::pass_gq::{SIZE_UNCERTAIN_FLAG, THIN_PM1_FLAG, UNENCLOSABLE_FLAG};
use crate::genotype::pool_only::{CAPTURE_POOL_EMPTY_FLAG, POOL_ONLY_FLAG};
use crate::genotype::pool_shared::POOL_SHARED_FLAG;
use crate::genotype::reference_mismatch::REFERENCE_MISMATCH_FLAG;
use crate::genotype::satellite::SATELLITE_FLAG;
use crate::genotype::short::PARTIAL_CLASS_FLAG;

/// Every `STR_FLAGS` name. One ending in `_` is a prefix, completed by a band
/// (`MOSAIC_PATHOGENIC`) or a class (`PARTIAL_CLASS_PURE`).
pub const STR_FLAGS: [&str; 26] = [
    "CLASS_UNRESOLVED",
    "SINGLE_READ_ALLELE",
    "LOWER_BOUND_SIZE",
    "MOSAIC_",
    "LongGqHomLean",
    "LongGqSomaticSe",
    "LongGqMixedMotif",
    SIZE_UNCERTAIN_FLAG,
    THIN_EVIDENCE_FLAG,
    CAPTURE_POOL_EMPTY_FLAG,
    UNENCLOSABLE_FLAG,
    THIN_PM1_FLAG,
    POOL_ONLY_FLAG,
    POOL_SHARED_FLAG,
    PAR_UNRESOLVED_FLAG,
    REFERENCE_MISMATCH_FLAG,
    SATELLITE_FLAG,
    EXPANSION_EVIDENCE_FLAG,
    HEMIZYGOUS_FLAG,
    PARALOG_UNRESOLVED_FLAG,
    PARTIAL_CLASS_FLAG,
    SECOND_ALLELE_FLAG,
    SECOND_COPY_FLAG,
    MISSING_HAPLOTYPE_FLAG,
    UNREAD_FLAG,
    LONGER_READS_FLAG,
];

/// Every `FILTER` name of a repeat (`TR`) record other than `PASS`.
pub const TR_FILTERS: [&str; 14] = [
    "NoReads",
    "NotAssessable",
    "LowGQ",
    "WideCI",
    "LowSupport",
    "LowDepth",
    "SumRidge",
    "LowerBound",
    "MosaicSwitch",
    "PoolOnly",
    "PoolShared",
    "ParUnresolved",
    "ReferenceMismatch",
    "SatelliteFlank",
];

#[cfg(test)]
mod tests {
    use super::{STR_FLAGS, TR_FILTERS};

    /// The string literals that follow `lead` in `text`, each up to its closing quote.
    fn literals_after<'a>(text: &'a str, lead: &str) -> Vec<&'a str> {
        text.split(lead)
            .skip(1)
            .filter_map(|rest| rest.split('"').next())
            .collect()
    }

    /// A flag constant added to the genotyper without a row here would reach users unexplained.
    #[test]
    fn every_flag_constant_of_the_genotyper_is_listed() {
        let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/src/genotype");
        let mut seen = 0;
        for entry in std::fs::read_dir(dir).unwrap() {
            let path = entry.unwrap().path();
            if path.extension().is_none_or(|e| e != "rs") {
                continue;
            }
            let text = std::fs::read_to_string(&path).unwrap();
            for flag in literals_after(&text, "_FLAG: &str = \"") {
                seen += 1;
                assert!(STR_FLAGS.contains(&flag), "{}: {flag}", path.display());
            }
        }
        assert!(seen >= 16, "only {seen} flag constants found");
    }

    #[test]
    fn every_repeat_record_filter_is_listed() {
        let pushed = literals_after(include_str!("vcf_mut.rs"), "filters.push(\"");
        assert!(pushed.len() >= 10, "{pushed:?}");
        let no_calls = ["NoReads", "NotAssessable"];
        for f in pushed.into_iter().chain(no_calls) {
            assert!(TR_FILTERS.contains(&f), "{f}");
        }
    }
}
