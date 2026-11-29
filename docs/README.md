# Documentation

Pick the part that matches what you want to do. Commands are taken from `tralala --help` for the current
release. Field names in the reference pages are copied from the code that writes them.

## User guide: run the caller

| Page | What it helps you do |
| --- | --- |
| [Installation](user-guide/installation.md) | Build the binary, turn on CRAM, pick a CPU target |
| [Short reads](user-guide/short-reads.md) | Call Illumina-type WGS, exome/capture, amplicon and FASTQ data |
| [Long reads](user-guide/long-reads.md) | Call PacBio HiFi and ONT data, including Cas9-targeted runs |
| [Catalogues and packs](user-guide/catalogues-and-packs.md) | Choose loci: locus packs, TRGT / ExpansionHunter / BED catalogues, large catalogues |
| [CRAM](user-guide/cram.md) | Read CRAM files natively or stream them as BAM |
| [Sex and karyotype](user-guide/sex-inference.md) | Understand `--sex auto` and know when to set `--sex` |
| [Review report](user-guide/review-page.md) | Make and read the `tralala report` HTML page |
| [Known limits](user-guide/known-limits.md) | Cases the current release can get wrong |

## Reference: look something up

| Page | Contents |
| --- | --- |
| [CLI](reference/cli.md) | Every subcommand and option, with defaults |
| [Output fields](reference/output-fields.md) | VCF `INFO` / `FORMAT` / `ALT`, `##tralala_*` header lines, TSV columns, JSON keys |
| [Filters and flags](reference/filters-and-flags.md) | Every `FILTER` value and every `STR_FLAGS` value, and when each is set |
| [Model parameters](reference/model-parameters.md) | `--model-params`: file format, sections, where each default is written down |

## Development: change the code

The [developer guide](development/README.md) covers building, testing, the quality gates and releases.
[`../AGENTS.md`](../AGENTS.md) lists the rules every change must meet.

## Design records and research

| Page | Contents |
| --- | --- |
| [Design index](design/README.md) | Architecture, decision records (ADRs) and design specs |
| [Research index](research/README.md) | Background research and the archived improvement-loop history |

Design records were written when a feature was planned. Where a record and the code differ, the code and the user
guide are current.
