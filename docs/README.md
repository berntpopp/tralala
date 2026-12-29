# Documentation

Find the guide or reference page for your task. Commands match `tralala --help` for the current release,
and field descriptions match the output writers in the source tree. See also the project
[README](../README.md), [contributing guide](../CONTRIBUTING.md), and [security policy](../SECURITY.md).

## Getting started and user guide

| Page | Purpose |
| --- | --- |
| [Installation](user-guide/installation.md) | Install prebuilt binaries, run the GHCR container, check CPU/glibc floors, or build from source |
| [Short reads](user-guide/short-reads.md) | Call Illumina-type WGS, capture/exome, amplicon, and alignment-free FASTQ data |
| [Long reads](user-guide/long-reads.md) | Call PacBio HiFi, CLR, and ONT data, including Cas9-targeted runs and genome-wide catalogues |
| [Catalogues and packs](user-guide/catalogues-and-packs.md) | Use curated locus packs, `$TRALALA_PACKS`, and TRGT / ExpansionHunter / BED catalogues |
| [CRAM](user-guide/cram.md) | Read indexed CRAM 3.0/3.1 natively or stream CRAM as BAM |
| [Sex and karyotype](user-guide/sex-inference.md) | Understand `--sex auto` and when to pass `--sex` explicitly |
| [Review report](user-guide/review-page.md) | Build, redact, and interpret the offline `tralala report` HTML page |
| [Known limits](user-guide/known-limits.md) | Edge cases and failure modes in the current release |
| [VCF formats](user-guide/vcf-formats.md) | Choose between default VCFv4.2 and opt-in GA4GH VCFv4.5 (`<CNV:TR>`) output |

## Reference

| Page | Purpose |
| --- | --- |
| [CLI](reference/cli.md) | Every subcommand, option, default, and environment variable |
| [Output fields](reference/output-fields.md) | VCF `INFO` / `FORMAT` / `ALT` / `FILTER` headers, TSV columns, and JSON keys |
| [Filters and flags](reference/filters-and-flags.md) | When each `FILTER` and `STR_FLAGS` value is set |
| [Model parameters](reference/model-parameters.md) | `--model-params` JSON format, nested sections, and default locations |

## Architecture and design

| Page | Purpose |
| --- | --- |
| [Design index](design/README.md) | Architecture spec, ADRs, and historical feature designs |
| [Architecture](design/architecture.md) | Core crates, 2-bit encoding, repeat grammar, genotyping models, and output contract |

Design records reflect planning-time decisions. Where a design record differs from the code, the code and
the user guide take precedence.

## Development

| Page | Purpose |
| --- | --- |
| [Developer guide](development/README.md) | Workspace layout, quality budgets, local and cluster gates, golden tests, and determinism |
| [Adding a locus pack](development/locus-packs.md) | Vendor upstream packs and schema, regenerate sinks, and validate changes |
| [Releasing](development/releasing.md) | Bump versions, run release workflows, publish GHCR images, and verify assets |

Every code change must follow [`CONTRIBUTING.md`](../CONTRIBUTING.md) and [`AGENTS.md`](../AGENTS.md).

## Archived research

| Page | Purpose |
| --- | --- |
| [Research index](research/README.md) | Note on pruned internal exploratory logs; formal records live in [`design/`](design/README.md) |
