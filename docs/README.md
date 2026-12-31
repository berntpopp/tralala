# Documentation

These pages describe the current release. For an overview and quick start, see the project
[README](../README.md).

## User guide

| Page | Contents |
| --- | --- |
| [Installation](user-guide/installation.md) | Prebuilt binaries, container image, source build, and CPU and glibc requirements |
| [Short reads](user-guide/short-reads.md) | Whole-genome (WGS), exome/capture, and amplicon data, and unaligned FASTQ |
| [Long reads](user-guide/long-reads.md) | PacBio (HiFi, CLR) and Oxford Nanopore (ONT) data, including Cas9-targeted runs |
| [Catalogs and packs](user-guide/catalogues-and-packs.md) | Curated locus packs, genome builds, and TRGT, ExpansionHunter, and BED catalogs |
| [CRAM](user-guide/cram.md) | Reading indexed CRAM 3.0/3.1 directly or streaming CRAM as BAM |
| [Sex and karyotype](user-guide/sex-inference.md) | How `--sex auto` works and when to set the sex yourself |
| [VCF formats](user-guide/vcf-formats.md) | Default VCFv4.2 and optional GA4GH VCFv4.5 (`<CNV:TR>`) |
| [Review report](user-guide/review-page.md) | Building, redacting, and reading the offline HTML page |
| [Known limits](user-guide/known-limits.md) | Error rates, failure modes, and advice on merging cohorts |

## Reference

| Page | Contents |
| --- | --- |
| [Command line](reference/cli.md) | Options, defaults, and environment variables for all subcommands (including [`trio`](reference/cli.md#tralala-trio)) |
| [Output fields](reference/output-fields.md) | VCF fields, TSV columns, and JSON keys |
| [Filters and flags](reference/filters-and-flags.md) | When each `FILTER` and `STR_FLAGS` value is set |
| [Model parameters](reference/model-parameters.md) | The `--model-params` JSON format and its sections |

## Design

| Page | Contents |
| --- | --- |
| [Design records](design/README.md) | Index of the architecture specification and decision records |
| [Architecture](design/architecture.md) | Crates, sequence encoding, repeat grammar, genotyping models, and output contract |
| [ADR 0001: workspace dependencies](design/adr/0001-workspace-dependencies.md) | Which third-party crates the workspace may use, and why |

Design records show what was planned at the time. Where one differs from the code or the user guide, trust the
code and the user guide.

## Development

| Page | Contents |
| --- | --- |
| [Developer guide](development/README.md) | Workspace layout, quality checks, tests, and determinism |
| [Adding a locus pack](development/locus-packs.md) | Adding or updating packs and validating the change |
| [Releasing](development/releasing.md) | Updating the version, publishing a release, and verifying its files |
| [Contributing](../CONTRIBUTING.md) | How to propose a change |
| [Agent guidelines](../AGENTS.md) | Engineering rules that every code change must follow |
| [Security policy](../SECURITY.md) | Reporting vulnerabilities, and intended use |
