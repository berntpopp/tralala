//! Unified locus catalog loaders for `tralala-locus-pack/1`, TRGT, `ExpansionHunter`, and BED.

pub mod band_mass;
pub mod bed;
pub mod contig;
pub mod eh;
mod merge;
pub mod pack;
mod pack_check;
mod pack_raw;
mod pack_segments;
mod ploidy;
mod strand;
pub(crate) mod struc;
pub mod trgt;
pub mod types;

pub use band_mass::BandMasses;
pub use bed::parse_bed_catalog;
pub use contig::{SexInferenceParams, SexReport, canonical_human_contig_id};
pub use eh::parse_eh_catalog;
pub use merge::merge_pack_overrides;
pub use pack::{load_pack_json, load_pack_json_with_ref, load_packs_from_strs};
pub use strand::opposite_strand_note;
pub use trgt::parse_trgt_catalog;
pub use types::{
    BRANCH_WEIGHT_FLOOR, BuildPatch, ChromClass, ClassBranch, ClinicalClass, CompiledSegment,
    DEFAULT_BRANCH_ID, DEFAULT_FLANK_BP, GenomicInterval, IntraUnitVariant, Karyotype,
    LocusCatalog, LocusSpec, SegmentLengthPrior, TRANSITION_EPSILON, UnitDef, UnitEdit,
    VariantKind, VariantRule,
};
