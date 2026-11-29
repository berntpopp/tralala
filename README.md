# `tralala`

Generalized high-performance tandem repeat caller in pure Rust (`MIT OR Apache-2.0`).

`tralala` unifies genotyping of short tandem repeats (STRs), interrupted repeats, pathogenic motif switches, degenerate coding repeats, and variable number tandem repeat (VNTR) intra-unit frameshifts across short-read (Illumina, Element, Ultima), long-read (PacBio HiFi, ONT), amplicon, hybrid-capture, and Cas9-targeted sequencing assays.

## Workspace Crates

- `tralala-core`: Pure, deterministic statistical, sequence, bit-parallel (scalar) alignment, automaton, and genotyping core.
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

`--json -` or `--tsv -` writes that report to stdout instead (then give the VCF a file with `-o`).

### Report fields

Pack loci carry the clinical annotation in every output. The VCF has `INFO/STR_BAND`, `INFO/STR_ZYG`,
`INFO/STR_FLAGS` and `FILTER=LowSupport`. Each `--json` locus has `pack_gene`, `str_band` (one band or `null` per
allele), `str_zyg`, `str_flags` and `low_support`. Each JSON allele has `spread`
(`{min, q1, q3, max, support}`, the VCF `ALLR`/`ALIQR`/`SD`), or `null` when the allele has none. The `--tsv`
table ends with the `str_band`, `str_zyg` and `str_flags` columns, which are `.` for catalogue loci. A locus
without alleles is `./.`: `FILTER=NoReads` when it has no reads of its own, `FILTER=NotAssessable` when it has
reads but no call (`STR_FLAGS=THIN_EVIDENCE`: too few for a genotype; `CAPTURE_POOL_EMPTY`: capture assay, an
expansion cannot be assessed). Its JSON locus has `no_reads: true` in all three cases and `no_call_reason`
(`no_reads`, `thin_evidence` or `capture_pool_empty`). A
`<VNTRMUT>` `GT` has one slot per locus ploidy, for example `0/0/1` on a ploidy-3 locus.

### CRAM

Indexed CRAM (`.cram` + `.crai`) is read natively when built with the optional `cram` feature
(`cargo build --release --features tralala-cli/cram`); records decode against the `-f` reference:

```bash
tralala call -r sample.cram -f ref.fa -c catalog.bed --sex XY -o out.vcf
```

`--sex auto` infers karyotype from whole-genome-like BAM index counts. Where those fail (targeted panels, exomes,
CRAM), it compares the median read depth over the called loci and their flanks on non-PAR chrX with that on
autosomes: below `max_xy_locus_depth_ratio` (0.75) is XY, else XX (X0 reads as XY). It needs at least 3 chrX and
10 autosomal loci with reads, otherwise it falls back to XX with a note, so pass `--sex` for small panels. The
karyotype used is reported on stderr (`--sex auto` only), as `##tralala_sex=<Value=XY,Source=auto|fallback|user>` in
the VCF, and as a top-level `"sex"` object in `--json` (with `"method": "index_counts"|"locus_depth"`).
`CRAI` has no per-contig read counts, so CRAM uses the locus-depth path only. Without the
feature, a `.cram` input is rejected with a hint; the stop-gap is to stream it as BAM:
`samtools view -u -T ref.fa sample.cram | tralala call -r - -f ref.fa ...`.

### CPU compatibility

A plain `cargo build --release` targets the baseline `x86-64` (or `aarch64`) CPU, so the binary runs on any
64-bit machine, including older cluster nodes. The repository sets no `target-cpu`. Building for AVX2/FMA CPUs
(`RUSTFLAGS="-C target-cpu=x86-64-v3" cargo build --release`, or `native` for the build machine) cut CPU time by
4–24% on HG002 inputs, with the same output, but that binary stops with an illegal-instruction error on an older CPU.

### Large catalogues

`call` holds every locus's reads in memory at once, so above 50,000 loci it warns. Shard the catalogue
(for example by chromosome) and run one `call` per shard. Sharding is not output-neutral: the sample-wide
pure-IRR pool and its capture efficiency `eta` are computed per shard, so pure in-repeat pairs parked on a
locus in another shard are not attributed across shards. Genome-wide batching is issue #11 (v0.3).

### Short-read model parameters

The short-read genotyper's tunable parameters (Gamma-Poisson `phi`, stutter rates, anchor lengths, purity
cutoffs, candidate-grid widths, ...) live in one config struct, `ShortModelParams`, with every default and its
rationale documented in `crates/tralala-core/src/genotype/params.rs`. `call --model-params <file.json>` overrides
any subset with a JSON object such as `{"short_floor_eps": 0.1, "stutter_theta_pcr": 0.005}`; omitted keys keep
their defaults and an unknown key is an error. The `--sex auto` thresholds sit in its `"sex"` section
(`SexInferenceParams`), e.g. `{"sex": {"max_autosome_density_ratio": 2.5}}`. The VCF records the override file as
`##tralala_model_params=<compact JSON, sorted keys>`; a run without `--model-params` has no such line.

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
