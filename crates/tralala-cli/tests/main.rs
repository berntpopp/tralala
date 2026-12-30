//! Every integration test of the crate, linked once instead of once per file.
//! `scripts/check.sh` fails when a file in `tests/` is not listed here.
//! `cli_golden.rs` stays a binary of its own: release.yml runs it by name, on older tags too.

mod cli_call_integration;
mod cli_cram_integration;
mod cli_dbg_timing;
mod cli_haplotags;
mod cli_input_warnings;
mod cli_lr_batch_tests;
mod cli_multi_reads;
mod cli_outputs;
mod cli_provenance;
mod cli_reference_mismatch;
mod cli_scale_guard;
mod cli_sinks_default;
mod cli_smoke;
mod cli_sr_batch_tests;
mod cli_trio_tests;
mod common;
#[allow(dead_code, reason = "bcftools gate uses a subset of golden_sim")]
mod golden_sim;
mod packs_env_tests;
mod vcf45_cli_tests;
mod vcf45_cohort_cli_tests;
