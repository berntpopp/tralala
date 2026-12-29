# Agent Engineering Guidelines (`tralala`)

## Mission & Architecture
`tralala` is a clean-room, pure-Rust (`MIT`, Rust 1.99.1, Edition 2024) generalized high-performance tandem repeat caller unifying STRs, interrupted repeats, motif switches, degenerate coding repeats, and coding VNTR intra-unit frameshifts across short-read and long-read sequencing assays.

## Workspace Layout
- `crates/tralala-core`: Pure, deterministic, OS-free domain core (log-space statistics, deterministic `SplitMix64` `RngStream` fixtures, dual-bitplane DNA & scalar 64-bit bit-parallel Myers alignment in `src/simd/` (no SIMD intrinsics, no runtime dispatch), catalog/pack compilation, wraparound grammar decomposition, Bayesian genotyping, VCFv4.2 formatting).
- `crates/tralala-io`: Coalesced indexed BGZF/BAM/BAI/CSI reader (`zlib-rs`), optional CRAM 3.0/3.1 reader (`cram` feature), cached FASTA reader, and alignment-free streaming FASTQ baiting.
- `crates/tralala-cli`: Thin `lexopt` CLI and deterministic Rayon worker orchestration.

## Non-Negotiable Quality Budgets
1. **Clean-Room Zero-C**: Only approved permissive pure-Rust dependencies in `Cargo.toml` (`cargo deny check` and `cargo shear` enforced).
2. **Safety & Determinism**:
   - No `unsafe` code: `unsafe_code = "forbid"` workspace-wide, and `#![forbid(unsafe_code)]` in `tralala-core`, `tralala-io`, and `tralala-cli`, which no module can override. Adding SIMD intrinsics would first need a design decision to relax this, plus per-intrinsic `// SAFETY:` invariants and bit-exact parity tests against the scalar kernels.
   - Zero `unwrap_used`, `expect_used`, `panic`, `todo`, `print_stdout`, `print_stderr`, or `float_cmp` in library/CLI code.
   - Thread-count-invariant deterministic outputs (no RNG in the caller; test fixtures use `RngStream`, `"tralala-caller/1\0"`).
3. **Complexity & Size Limits**:
   - `<= 60` lines per function, `<= 700` lines per `.rs` file, cognitive complexity `<= 15`.
4. **Verification**:
   - Follow strict TDD: write failing tests first, implement minimal clean code, and verify `./scripts/check.sh full` passes with zero warnings before committing.

## Developer Guide
Workflow details (quality gate, tests and fixtures, model parameters, output validation, locus packs) are in [docs/development/](docs/development/README.md).
