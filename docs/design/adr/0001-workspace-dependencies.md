# ADR 0001: Pure-Rust Clean-Room Workspace Dependencies

## Status
Accepted

## Context
`tralala` requires high-throughput BGZF/BAM decompression, structured catalog parsing (`JSON`/`BED`), data-parallel locus execution, and zero-C build reproducibility across Linux and macOS without linking `htslib`, `zlib-ng` C toolchains, or `openssl-sys`.

## Decision
We restrict workspace dependencies to a minimal, audited pure-Rust set enforced by `cargo-deny` and `cargo-shear`:

1. `flate2` (`default-features = false, features = ["zlib-rs"]`): Pure-Rust SIMD-accelerated inflate/deflate for BGZF blocks.
2. `rayon`: Work-stealing data parallelism with deterministic output ordering.
3. `rustc-hash`: Fast non-cryptographic `FxHashMap` strictly for ephemeral internal lookup tables (never iterated directly into user-visible output).
4. `serde`, `serde_json` (`float_roundtrip`): Structured serialization for `tralala-locus-pack/1` catalogs and JSON evidence reports.
5. `thiserror`: Zero-cost structured error types across `tralala-core` and `tralala-io`.
6. `sha2` (`tralala-cli`): Pure-Rust SHA-256 digests for provenance manifests (`call --json`, `report`) and bundled sink verification. *(Removed in #37: `toml` and `rand_chacha` had no production use; output never depended on `--seed`, which was removed too.)*
7. `lexopt`: Minimal zero-bloat POSIX/GNU CLI parser for `tralala-cli`.
8. `noodles-cram`, `noodles-sam`, `noodles-bam`, `noodles-fasta`, `noodles-core`, `md-5` (v0.2.0, design §4.7): CRAM
   input behind the optional `cram` feature of `tralala-io`/`tralala-cli` (`md-5` verifies CRAM slice reference
   checksums in the direct 3.0/3.1 decoder). Pure Rust: bzip2 via `libbz2-rs-sys`,
   xz via `lzma-rust2`, gzip via `zlib-rs`. `libbz2-rs-sys` carries the permissive `bzip2-1.0.6` licence, which
   is added to the `cargo-deny` allow-list for this reason only. Default builds do not compile these crates.

## Consequences
- Zero C/C++ compiler or `pkg-config` requirements during `cargo build`.
- All transitive crates satisfy permissive licensing (`MIT`, `Apache-2.0`, `BSD`, `Zlib`, `Unicode-3.0`, `ISC`, `CC0-1.0`; `bzip2-1.0.6` with the `cram` feature).
- Each workspace crate imports only the subset of workspace dependencies it directly uses (`cargo shear` enforced).
