# tralala

<p align="center">
  <a href="https://github.com/berntpopp/tralala/actions/workflows/ci.yml"><img src="https://github.com/berntpopp/tralala/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="#license"><img src="https://img.shields.io/badge/license-MIT-blue" alt="License: MIT"></a>
  <a href="https://github.com/berntpopp/tralala/releases/tag/v0.9.1"><img src="https://img.shields.io/badge/version-v0.9.1-informational" alt="Version v0.9.1"></a>
  <a href="SECURITY.md#intended-use"><img src="https://img.shields.io/badge/use-research%20only-lightgrey" alt="Research use only"></a>
</p>

**tralala** is a tandem repeat caller for Illumina, PacBio HiFi, and Oxford Nanopore (ONT) sequencing data. One
program genotypes short tandem repeats (STRs), interrupted repeats, motif switches, and degenerate coding
repeats. It also detects frameshifts within the repeat units of coding variable number tandem repeats (VNTRs).
tralala is a clean-room implementation in pure Rust, with no C dependencies and `#![forbid(unsafe_code)]` in
every crate.

## What tralala does

| | tralala v0.9.0 |
| --- | --- |
| **Repeat types** | Pure and interrupted STRs, motif switches (*RFC1* `AAGGG`), degenerate coding repeats (`GCN`), and coding VNTR frameshifts (*MUC1*, *CEL*) |
| **Input** | BAM, CRAM, or FASTQ from whole-genome (WGS), exome/capture, amplicon, and Cas9-targeted assays |
| **Locus packs** | 78 curated clinical loci on hg38 and T2T-CHM13; 77 of them also on hg19 (all except *NOTCH2NLC*) |
| **Other catalogs** | TRGT BED, ExpansionHunter JSON, and plain BED |
| **Output** | VCFv4.2 (default) or GA4GH VCFv4.5, TSV, and JSON |
| **Cohorts** | Merge VCFv4.5 files with `bcftools merge -m id` ([read this first](docs/user-guide/known-limits.md#run-level-limits)) |
| **Trios** | `tralala trio` checks inheritance and accounts for confidence intervals and sex chromosomes |
| **Review report** | `tralala report` writes one self-contained HTML file, with an SVG ribbon showing the structure of each repeat |
| **Determinism** | VCF and TSV output is identical at any thread count |

### Measured results

| Test | Result in v0.9.0 |
| --- | --- |
| **Trio consistency**, HG002/HG003/HG004, Illumina and HiFi | 0.200% combined unexplained Mendelian inheritance errors (MIE) |
| **Memory**, 50,000 loci, HG002 Illumina WGS | 1.31 GB peak RSS, down from 11.25 GB (8.6x less), with byte-identical VCF and TSV |
| **Speed**, 50,000 loci, ONT CRAM | 293 s, down from 523 s (1.79x faster) |
| **Unchanged calls**, PureTarget | Output for 69 of 69 samples is byte-identical before and after the long-read speed-up |

The memory and speed rows compare tralala with its own earlier code, not with other callers. The
[changelog](CHANGELOG.md) gives the details. [Known limits](docs/user-guide/known-limits.md) lists error rates
and cases that tralala can get wrong.

## Installation

**Prebuilt binaries.** The [Releases](https://github.com/berntpopp/tralala/releases) page has archives for Linux
(x86_64, aarch64) and macOS (Apple silicon). Each archive includes the locus packs.

**Container.** The image includes CRAM support and the locus packs:

```bash
docker pull ghcr.io/berntpopp/tralala:latest
```

**Bioconda.** tralala is not on Bioconda yet. A draft recipe is in [`conda/recipe/`](conda/recipe/).

**From source.** You need Rust 1.99 or later ([rustup](https://rustup.rs/)). You do not need a C compiler.

```bash
git clone https://github.com/berntpopp/tralala.git
cd tralala
cargo build --release --features tralala-cli/cram
# Binary at target/release/tralala
```

Omit `--features tralala-cli/cram` if you do not need to read CRAM files. See
[Installation](docs/user-guide/installation.md) for CPU and glibc requirements, checksums, and Apptainer.

## Quick start

These examples assume that `tralala` is on your `PATH` and that you run them from a directory containing
`packs/`. You need a coordinate-sorted, indexed BAM or CRAM file and the indexed FASTA file it was aligned to.

### 1. Call repeats

```bash
tralala call -r sample.bam -f ref.fa -p packs/ --read-evidence \
  -o sample.vcf --json sample.json --tsv sample.tsv
```

The default genome build is hg38. For other builds, add `-b hg19` or `-b t2t`. For exome or capture data, add
`--assay capture`. To use your own catalog, replace `-p packs/` with `-c catalog.bed`.

### 2. Build a review report

```bash
tralala report --json sample.json -p packs/ -o sample.html
```

Open `sample.html` in a browser; it works offline. The read plots need `--read-evidence` from step 1.

### 3. Check a trio

Run `call --json` for each family member, then compare the three files:

```bash
tralala trio --proband child.json --mother mother.json --father father.json \
  -p packs/ --tsv trio.tsv
```

Set `--sex` in each `call` if you know it. `trio` leaves sex-chromosome loci unresolved when `--sex auto` had to
fall back to a default.

Run `tralala <subcommand> --help` for all options.

## Documentation

| Section | Contents |
| --- | --- |
| [User guide](docs/README.md#user-guide) | Installation, short and long reads, catalogs, CRAM, reports, and known limits |
| [Reference](docs/README.md#reference) | Command-line options, output fields, filters, and model parameters |
| [Design](docs/README.md#design) | Architecture and decision records |
| [Development](docs/README.md#development) | Quality checks, tests, locus packs, and releases |

## Crates

| Crate | Purpose |
| --- | --- |
| [`tralala-core`](crates/tralala-core/) | Calling logic without file I/O: alignment, repeat decomposition, genotyping, and VCF formatting |
| [`tralala-io`](crates/tralala-io/) | BAM, CRAM, FASTA, and FASTQ readers |
| [`tralala-cli`](crates/tralala-cli/) | The `tralala` command, reports, and parallel execution |

## Contributing

Contributions of code and locus packs are welcome. Read [CONTRIBUTING.md](CONTRIBUTING.md) and the
[code of conduct](CODE_OF_CONDUCT.md) first. Never attach patient data to an issue or pull request. Report
security problems privately, as described in [SECURITY.md](SECURITY.md).

## Citing tralala

If you use tralala in published work, cite the software and the version you used. [CITATION.cff](CITATION.cff)
has the citation metadata, which GitHub also shows under "Cite this repository".

## License

- **Code:** [MIT](LICENSE)
- **Locus packs:** CC BY 4.0. See [LICENSE-DATA](LICENSE-DATA) for upstream attributions.

## Disclaimer

tralala is for research use only. It is not a medical device and is not certified for clinical diagnostic use. Do
not use its calls for patient care without independent validation in an accredited setting.
