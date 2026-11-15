# `tralala`

Generalized high-performance tandem repeat caller in pure Rust (`MIT OR Apache-2.0`).

`tralala` unifies genotyping of short tandem repeats (STRs), interrupted repeats, pathogenic motif switches, degenerate coding repeats, and variable number tandem repeat (VNTR) intra-unit frameshifts across short-read (Illumina, Element, Ultima), long-read (PacBio HiFi, ONT), amplicon, hybrid-capture, and Cas9-targeted sequencing assays.

## Workspace Crates

- `tralala-core`: Pure, deterministic statistical, sequence, SIMD alignment, automaton, and genotyping core.
- `tralala-io`: Pure-Rust indexed BGZF/BAM, FASTA, and FASTQ streaming I/O.
- `tralala-cli`: Command-line interface (`tralala`).

## Quick Usage

```bash
# Indexed or unindexed BAM with a TRGT / ExpansionHunter / BED catalog or locus pack
tralala call -r sample.bam -f ref.fa -p packs/ADTKD_MUC1/pack.json -o out.vcf --json out.json --tsv out.tsv

# Zero-disk CRAM / stream piping over stdin ('-r -') with bidirectional mate rescue
samtools view -u -T ref.fa sample.cram | tralala call -r - -f ref.fa -p packs/ADTKD_MUC1/pack.json -o out.vcf

# Direct paired-end or long-read FASTQ baiting
tralala call --fastq sample_R1.fq.gz --fastq2 sample_R2.fq.gz -f ref.fa -p packs/ADTKD_MUC1/pack.json -o out.vcf
```

Loci defining `variant_rules` or pathogenic intra-unit `variants` (such as `packs/ADTKD_MUC1/pack.json`) emit a sibling `<VNTRMUT>` `VCFv4.2` record (`ID=<TRID>:VNTRMUT`, `INFO/VMUT_TRID=<TRID>`) with 4-state clinical evaluation (`detected`, `not_detected`, `inconclusive`, `not_evaluated`) alongside the parent repeat copy-number call. Human contig aliases (`chr1..22,X,Y,M/MT`, `1..22,X,Y,MT`, `NC_000001..24`) resolve automatically across catalog, `FASTA`, and `BAM` headers.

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
