//! Unified short-read, long-read, and targeted `Amplicon`/`Cas9` repeat genotyping engine.

pub mod adapters;
pub mod amplicon;
pub mod amplicon_bound;
mod amplicon_tail;
mod assay_detect;
mod background;
mod batch;
mod branch_calib;
pub mod calibrate;
mod catalog_mc;
pub mod class_motif;
pub mod compound_split;
pub mod depth_temper;
mod edge_chance;
pub mod expansion_evidence;
mod flank_depth;
pub mod flank_realign;
mod flank_span;
pub mod fragment;
mod fragment_anchor;
mod fragment_span;
mod gc_dropout;
pub mod haplotags;
pub mod hemizygous;
mod insert_kde;
mod insert_window;
mod irr_robust;
mod ln_product;
mod local_pairs;
mod locus_timing;
pub mod long;
pub(crate) mod long_phase;
pub(crate) mod long_slip_kernel;
mod markdup;
mod mate_merge;
mod mc_split;
mod mosaic_gq;
mod motif_tally;
pub mod no_reads;
mod open_end;
mod opt_in;
pub mod par_split;
pub mod paralog_tie;
pub mod params;
mod partial_tail;
pub mod pass_gq;
pub mod pool_only;
pub mod pool_shared;
mod pool_split;
mod posterior;
mod pure_pad;
mod read_bag;
pub mod read_evidence;
pub mod read_guard;
mod read_tail;
pub mod reference_mismatch;
mod repeat_piece;
mod run_soft;
pub mod satellite;
mod segment_states;
pub mod short;
mod short_allele;
mod short_grid;
mod short_joint;
mod short_rates;
pub mod sink_gate;
mod split;
mod tail_anchor;
pub mod tract_survival;
pub mod types;
mod uncounted_states;
mod unique_anchor;
mod unit_kmers;
mod weak_anchor;

pub use batch::*;
#[cfg(test)]
use batch::{
    Allocs, initial_locus_motif_weights, iterate_to_fixed_point, on_target_reads,
    refine_shared_locus_weight,
};
use batch::{LocalPairs, ShortPrep, genotype_locus_internal, prep_needs_reads, with_locus_input};
pub use calibrate::SampleProfile;
pub use local_pairs::LocusPairRule;
pub use params::ShortModelParams;
pub use read_bag::{HeldLocusInput, HeldRead, LocusSource, ReadBag};
use short::AllocatedIrrEvidence;
pub use types::{
    AssayMode, CalledAllele, EvidenceCounts, GenotypeConfig, GlobalIrrPool, LocusCall,
    LocusRefContext, MAX_PHRED, PcrMode, RawReadRecord, TechMode, UnitSpread, sort_coupled_alleles,
};
pub use unit_kmers::short_unit_tuple_kmers;

#[cfg(test)]
#[path = "mod_tests.rs"]
mod tests;
