# `tralala`

Generalized high-performance tandem repeat caller in pure Rust (`MIT OR Apache-2.0`).

`tralala` unifies genotyping of short tandem repeats (STRs), interrupted repeats, pathogenic motif switches, degenerate coding repeats, and variable number tandem repeat (VNTR) intra-unit frameshifts across short-read (Illumina, Element, Ultima), long-read (PacBio HiFi, ONT), amplicon, hybrid-capture, and Cas9-targeted sequencing assays.

## Workspace Crates

- `tralala-core`: Pure, deterministic statistical, sequence, SIMD alignment, automaton, and genotyping core.
- `tralala-io`: Pure-Rust indexed BGZF/BAM, FASTA, and FASTQ streaming I/O.
- `tralala-cli`: Command-line interface (`tralala`).

## Development & Quality Gates

```bash
# Fast checks (fmt, clippy, LOC <= 700, nextest, doctest)
make check

# Full checks (+ rustdoc, cargo-shear, typos, cargo-deny)
make check-full

# Test coverage
make cov
```

## License

Licensed under either of:

- Apache License, Version 2.0 ([LICENSE-APACHE](LICENSE-APACHE))
- MIT license ([LICENSE-MIT](LICENSE-MIT))

at your option.
