# tralala

<p align="center">
  <a href="https://github.com/berntpopp/tralala/actions/workflows/ci.yml"><img src="https://github.com/berntpopp/tralala/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="https://github.com/berntpopp/tralala/actions/workflows/release.yml"><img src="https://github.com/berntpopp/tralala/actions/workflows/release.yml/badge.svg" alt="Release"></a>
  <a href="#license"><img src="https://img.shields.io/badge/license-MIT-blue" alt="License: MIT"></a>
  <a href="rust-toolchain.toml"><img src="https://img.shields.io/badge/rust-1.99.1-dea584?logo=rust&logoColor=white" alt="Rust 1.99.1"></a>
  <a href="Cargo.toml"><img src="https://img.shields.io/badge/edition-2024-dea584?logo=rust&logoColor=white" alt="Edition 2024"></a>
  <a href="Cargo.toml"><img src="https://img.shields.io/badge/unsafe-forbidden-brightgreen" alt="unsafe forbidden"></a>
  <a href="https://github.com/berntpopp/tralala/releases/tag/v0.6.15"><img src="https://img.shields.io/badge/version-v0.6.15-informational" alt="Version v0.6.15"></a>
</p>

**tralala** is a tandem repeat caller written in pure Rust. It sizes short tandem repeats (STRs) and variable
number tandem repeats (VNTRs) from short reads (Illumina, Element, Ultima) and long reads (PacBio HiFi, ONT), and
it finds mutations inside repeat units, such as the *MUC1* frameshift. Output is VCF, TSV and JSON, plus an
offline HTML review page.

tralala is research software. It is not a medical device and is not certified for clinical diagnostic use; see
[intended use](SECURITY.md#intended-use).

Licensed under [MIT](LICENSE). The locus packs are data under CC BY 4.0 ([`LICENSE-DATA`](LICENSE-DATA)).

## What it does

- **Short and long reads:** one caller for WGS, exome/capture, PCR amplicon and Cas9-targeted data, from BAM,
  CRAM, stdin or FASTQ.
- **Many repeat shapes:** pure STRs, interrupted repeats, compound loci with several segments, pathogenic motif
  switches (for example *RFC1* `AAGGG`), degenerate coding repeats (`GCN` polyalanine) and coding VNTRs.
- **Mutations inside a VNTR:** loci with registered intra-unit variants (such as `packs/ADTKD_MUC1/pack.json`)
  get an extra `<VNTRMUT>` record with a status of `detected`, `not_detected`, `inconclusive` or `not_evaluated`.
- **Locus packs with clinical classes:** each of the 78 packs in [`packs/`](packs/) carries the repeat structure,
  allele classes and clinical bands (`normal`, `intermediate`, `premutation`, `reduced_penetrance`,
  `pathogenic`, ...). Every call on a pack locus reports a band per allele and a status (`affected`, `at_risk`,
  `carrier`, `unaffected` or `inconclusive`).
- **External catalogues:** TRGT-style BED, ExpansionHunter-style JSON and plain BED files.
- **Sex chromosomes and one-copy loci:** `--sex auto` infers the karyotype, chrX/chrY loci get the right
  number of alleles, and on long-read WGS an autosomal pack locus that looks like one copy is flagged
  `HEMIZYGOUS_SUSPECT`.
- **Mosaicism and expansions longer than a read:** somatic spread, minority (mosaic) alleles, and lower bounds
  for alleles longer than the reads.
- **Deterministic output:** the same input gives byte-identical VCF and TSV output at any thread count. The JSON
  run record also holds run times, which `SOURCE_DATE_EPOCH` fixes. The caller uses no random numbers.

## Quick start

Build it (see [installation](docs/user-guide/installation.md) for CRAM support and CPU targets):

```bash
cargo build --release
# the binary is target/release/tralala
```

Call the locus packs on a BAM (indexed or not) and write all three outputs:

```bash
tralala call -r sample.bam -f ref.fa -p packs/ -o out.vcf --json out.json --tsv out.tsv
```

Other inputs:

```bash
# One pack, or an external catalogue (format detected, or set with --catalog-format)
tralala call -r sample.bam -f ref.fa -p packs/ADTKD_MUC1/pack.json -o out.vcf
tralala call -r sample.bam -f ref.fa -c catalog.bed -o out.vcf

# Stream a BAM over stdin ('-r -'), for example from samtools
samtools view -u -T ref.fa sample.cram | tralala call -r - -f ref.fa -p packs/ -o out.vcf

# Paired-end or long-read FASTQ, no alignment needed
tralala call --fastq sample_R1.fq.gz --fastq2 sample_R2.fq.gz -f ref.fa -p packs/ -o out.vcf
```

Then render a review page (add `--read-evidence` to `call` to get read plots):

```bash
tralala report --json out.json -p packs/ -o report.html
```

`--json -` or `--tsv -` writes that output to stdout instead; then give the VCF a file with `-o`. Contig names
such as `chr1`, `1` and `NC_000001` are matched across the catalogue, FASTA and BAM.

`tralala --help` and `tralala <subcommand> --help` list every option. The [user guide](docs/README.md) explains
them.

## Output in short

| Output | What it holds |
| --- | --- |
| VCF (`-o`) | One VCFv4.2 record per locus: `GT`, allele lengths (`AL`), clinical repeat counts (`REPCN`) with 95% intervals (`REPCI`), `GQ`, and on pack loci `STR_BAND`, `STR_ZYG` and `STR_FLAGS`. Plus a `<VNTRMUT>` record per mutation-checked locus. |
| TSV (`--tsv`) | One row per locus: genotype, counts, intervals, read counts by kind, and the clinical columns. |
| JSON (`--json`) | Everything above per allele and locus, the read spread per allele, the sex call and the run provenance. |
| HTML (`report`) | One self-contained page for review, built from the JSON and the packs. |

Field-by-field tables: [output fields](docs/reference/output-fields.md) and [filters and flags](docs/reference/filters-and-flags.md).

## Documentation

| Document | Purpose |
| --- | --- |
| [`docs/README.md`](docs/README.md) | Index of all docs |
| [Installation](docs/user-guide/installation.md) | Build, CRAM support, CPU targets |
| [Short reads](docs/user-guide/short-reads.md) | Call WGS, exome, amplicon and FASTQ data |
| [Long reads](docs/user-guide/long-reads.md) | Call HiFi and ONT data |
| [Catalogues and packs](docs/user-guide/catalogues-and-packs.md) | Locus packs, catalogue formats, large catalogues |
| [CRAM](docs/user-guide/cram.md) | Read CRAM natively or stream it |
| [Sex and karyotype](docs/user-guide/sex-inference.md) | How `--sex auto` works and when to set `--sex` |
| [Review report](docs/user-guide/review-page.md) | The `tralala report` HTML page |
| [Known limits](docs/user-guide/known-limits.md) | What the current release gets wrong |
| [CLI reference](docs/reference/cli.md) | Every subcommand and option |
| [Output fields](docs/reference/output-fields.md) | VCF INFO/FORMAT, TSV columns, JSON keys |
| [Filters and flags](docs/reference/filters-and-flags.md) | Every FILTER and STR_FLAGS value |
| [Model parameters](docs/reference/model-parameters.md) | `--model-params` and where the defaults live |
| [Developer guide](docs/development/README.md) | Build, test and change the code |
| [Design](docs/design/README.md) | Architecture, decision records and design specs |

## CPU and build

A plain `cargo build --release` runs on any 64-bit `x86-64` or `aarch64` CPU. A faster opt-in build for newer
CPUs is described in [installation](docs/user-guide/installation.md#cpu-compatibility).

## Development

| Command | Purpose |
| --- | --- |
| `make check` | Fast checks: fmt, clippy, file length (700 lines), nextest, doctests |
| `make check-full` | Adds rustdoc, cargo-shear, typos and cargo-deny |
| `make cov` | Test coverage |

The [developer guide](docs/development/README.md) has the details; [`AGENTS.md`](AGENTS.md) has the hard rules.

## Workspace

| Crate | Responsibility |
| --- | --- |
| [`tralala-core`](crates/tralala-core) | Pure, deterministic statistics, sequence code, bit-parallel (scalar) alignment, repeat grammar and genotyping |
| [`tralala-io`](crates/tralala-io) | Pure-Rust indexed BGZF/BAM, CRAM (optional), FASTA and FASTQ reading |
| [`tralala-cli`](crates/tralala-cli) | The `tralala` command line |

## License

The code is licensed under the [MIT license](LICENSE). The locus packs in `packs/` are licensed under CC BY 4.0 with their own attribution lines
([`LICENSE-DATA`](LICENSE-DATA)).

## Citation

If you use tralala, please cite it as described in [`CITATION.cff`](CITATION.cff).
