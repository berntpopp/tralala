//! Every integration test of the crate, linked once instead of once per file.
//! `scripts/check.sh` fails when a file in `tests/` is not listed here.

mod bam_bgzf_integration;
mod bam_gap_tests;
mod fasta_slab_tests;
mod fasta_tests;
mod fastq_bait_tests;
mod frag_gc_tests;
mod harvest_integration;
mod harvest_wave2_tests;
mod index_reach;
mod samtools_and_fastq_integration;
mod sex_inference_tests;
mod span_plan_tests;
