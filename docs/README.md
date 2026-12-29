# Documentation

These pages describe the current release. See also the project [README](../README.md),
[contributing guide](../CONTRIBUTING.md), and [security policy](../SECURITY.md).

## User guide

| Page | Purpose |
| --- | --- |
| [Installation](user-guide/installation.md) | Install a binary, run the container, or build from source; check CPU and glibc requirements |
| [Short reads](user-guide/short-reads.md) | Call whole-genome (WGS), exome/capture, and amplicon data, or unaligned FASTQ |
| [Long reads](user-guide/long-reads.md) | Call PacBio (HiFi, CLR) and Oxford Nanopore (ONT) data, including Cas9-targeted runs and genome-wide catalogs |
| [Catalogs and packs](user-guide/catalogues-and-packs.md) | Use curated locus packs or TRGT, ExpansionHunter, and BED catalogs |
| [CRAM](user-guide/cram.md) | Read indexed CRAM 3.0/3.1 natively or stream CRAM as BAM |
| [Sex and karyotype](user-guide/sex-inference.md) | Use `--sex auto` or set the sex yourself |
| [Review report](user-guide/review-page.md) | Build, redact, and interpret the offline `tralala report` HTML page |
| [Known limits](user-guide/known-limits.md) | Edge cases and failure modes in the current release |
| [VCF formats](user-guide/vcf-formats.md) | Choose between default VCFv4.2 and opt-in GA4GH VCFv4.5 (`<CNV:TR>`) output |

## Reference

| Page | Purpose |
| --- | --- |
| [CLI](reference/cli.md) | Every subcommand, option, default, and environment variable |
| [Output fields](reference/output-fields.md) | VCF `INFO` / `FORMAT` / `ALT` / `FILTER` headers, TSV columns, and JSON keys |
| [Filters and flags](reference/filters-and-flags.md) | When each `FILTER` and `STR_FLAGS` value is set |
| [Model parameters](reference/model-parameters.md) | `--model-params` JSON format, sections, and where defaults are defined |

## Architecture and design

| Page | Purpose |
| --- | --- |
| [Design index](design/README.md) | Architecture, architecture decision records (ADRs), and past feature designs |
| [Architecture](design/architecture.md) | Core crates, 2-bit encoding, repeat grammar, genotyping models, and output contract |

Design records show what was planned at the time. If one differs from the code or user guide, trust the code and
user guide.

## Development

| Page | Purpose |
| --- | --- |
| [Developer guide](development/README.md) | Workspace layout, quality budgets, local and cluster gates, golden tests, and determinism |
| [Adding a locus pack](development/locus-packs.md) | Add or update packs, regenerate derived files, and validate changes |
| [Releasing](development/releasing.md) | Update the version, publish a release, and verify its files |

Every code change must follow [`CONTRIBUTING.md`](../CONTRIBUTING.md) and [`AGENTS.md`](../AGENTS.md).
