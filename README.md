# tralala

<p align="center">
  <a href="https://github.com/berntpopp/tralala/actions/workflows/ci.yml"><img src="https://github.com/berntpopp/tralala/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="#license"><img src="https://img.shields.io/badge/license-MIT-blue" alt="License: MIT"></a>
  <a href="https://github.com/berntpopp/tralala/releases/tag/v0.8.0"><img src="https://img.shields.io/badge/version-v0.8.0-informational" alt="Version v0.8.0"></a>
</p>

**tralala** is a pure-Rust tandem repeat caller for short-read and long-read sequencing data. It genotypes short
tandem repeats (STRs), interrupted repeats, and motif switches. It also detects frameshifts within the units of
coding variable number tandem repeats (VNTRs).

> **Research use only.** tralala is not a medical device and is not certified for clinical diagnostic use.
> See [intended use](SECURITY.md#intended-use).

## What it does

- **Many repeat types:** pure, interrupted, and compound STRs; motif switches (*RFC1* `AAGGG`); degenerate
  coding repeats (`GCN`); and coding VNTR frameshifts (*MUC1*, *CEL*).
- **Short and long reads:** Illumina, Element, Ultima, PacBio (HiFi, CLR), and Oxford Nanopore (ONT).
- **Common assays and inputs:** whole-genome (WGS), exome/capture, amplicon, and Cas9-targeted data from BAM,
  CRAM, or FASTQ.
- **Curated packs:** 78 clinical locus packs in [`packs/`](packs/), with allele classes and size ranges.
- **Large catalogs:** TRGT BED, ExpansionHunter JSON, and plain BED. Streaming mode scales to about 1M
  long-read loci.
- **Copy number and mosaicism:** infers sex-chromosome karyotype, flags suspected one-copy autosomal loci, and
  reports minority alleles and somatic spread.
- **Long expansions:** reports a lower bound when an expansion is longer than the reads.
- **Standard outputs:** VCFv4.2 (default) or VCFv4.5, TSV, JSON, and an offline HTML review report.
- **Pure Rust and deterministic:** no `unsafe` code or C dependencies. VCF and TSV output is identical at any
  thread count.

## Quick start

Use the container image, download a Linux or macOS binary from
[GitHub Releases](https://github.com/berntpopp/tralala/releases), or build from source. The image includes CRAM
support and the locus packs. See [installation](docs/user-guide/installation.md) for requirements and other
options.

```bash
# Container image (packs preinstalled at $TRALALA_PACKS)
docker pull ghcr.io/berntpopp/tralala:latest

# Or build from source (binary at target/release/tralala)
cargo build --release
```

Call the bundled locus packs and build an HTML review report. If `$TRALALA_PACKS` is set, omit `-p`. For read
plots, add `--read-evidence` to `call`.

```bash
tralala call -r sample.bam -f ref.fa -p packs/ -o out.vcf --json out.json --tsv out.tsv
tralala report --json out.json -p packs/ -o report.html
```

Other inputs:

- External catalog: `-c catalog.bed`
- BAM from stdin: `-r -`
- Unaligned reads: `--fastq` and `--fastq2`

Run `tralala --help` for all options.

## Documentation

| Guide | Purpose |
| --- | --- |
| [Documentation index](docs/README.md) | Full map of user guides, references, and design records |
| [User guide](docs/user-guide/) | Installation, workflows, catalogs, reports, and known limits |
| [Reference](docs/reference/) | CLI options, VCF/TSV/JSON output fields, filters and flags, model parameters |
| [Design](docs/design/) | Architecture, architecture decision records (ADRs), and feature designs |
| [Development](docs/development/) | Workspace layout, quality gates, tests, fixtures, locus packs, and releases |

## Contributing and citing

- [Contribute code or locus packs](CONTRIBUTING.md)
- [Read the code of conduct](CODE_OF_CONDUCT.md)
- [Report a vulnerability privately](SECURITY.md)
- [Cite tralala](CITATION.cff)

## License

- **Code:** [MIT](LICENSE)
- **Locus packs:** CC BY 4.0; see [`LICENSE-DATA`](LICENSE-DATA) for upstream attributions
