# tralala

<p align="center">
  <a href="https://github.com/berntpopp/tralala/actions/workflows/ci.yml"><img src="https://github.com/berntpopp/tralala/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="#license"><img src="https://img.shields.io/badge/license-MIT-blue" alt="License: MIT"></a>
  <a href="https://github.com/berntpopp/tralala/releases/tag/v0.8.0"><img src="https://img.shields.io/badge/version-v0.8.0-informational" alt="Version v0.8.0"></a>
</p>

**tralala** is a pure-Rust tandem repeat caller for short-read and long-read sequencing data. It genotypes short
tandem repeats (STRs), interrupted repeats, motif switches, and coding variable number tandem repeat (VNTR)
intra-unit frameshifts, writing VCF, JSON, TSV, and an offline HTML review report.

> **Research use only.** tralala is research software, not a medical device, and is not certified for clinical
> diagnostic use. See [SECURITY.md](SECURITY.md#intended-use).

## What it does

- **Broad repeat grammar:** genotypes pure STRs, interrupted and compound repeats, pathogenic motif switches
  (such as *RFC1* `AAGGG`), degenerate coding repeats (`GCN`), and coding VNTR intra-unit frameshifts
  (`<VNTRMUT>` in *MUC1* and *CEL*).
- **Short and long reads:** runs one caller across WGS, exome/capture, PCR amplicon, and Cas9-targeted data
  from indexed or streamed BAM, native CRAM, and paired-end or long-read FASTQ (Illumina, Element, Ultima,
  PacBio HiFi, ONT).
- **Curated packs and large catalogues:** ships 78 clinical locus packs in [`packs/`](packs/) with allele
  classes and clinical bands, and reads TRGT BED, ExpansionHunter JSON, and plain BED catalogues, scaling to
  ~1M long-read loci in streaming mode.
- **Sex, one-copy, and mosaic alleles:** infers karyotype (`--sex auto`), flags one-copy autosomal loci
  (`HEMIZYGOUS_SUSPECT`), reports somatic spread and minority alleles, and sets lower bounds for expansions
  longer than a read.
- **Standard and review outputs:** writes VCFv4.2 by default, opt-in GA4GH VCFv4.5 (`--vcf-format 4.5`),
  TSV, JSON, and a self-contained clinical HTML review report (`tralala report`).
- **Pure Rust and deterministic:** compiles with `#![forbid(unsafe_code)]` and zero C dependencies,
  producing thread-count-invariant VCF and TSV output with no RNG in the caller.

## Quick start

Pull the GHCR container image (Debian glibc, CRAM enabled, packs bundled at `$TRALALA_PACKS`), download a
prebuilt binary (Linux or macOS) from [GitHub Releases](https://github.com/berntpopp/tralala/releases), or
build from source. See [installation](docs/user-guide/installation.md) for CPU targets, glibc compatibility,
native CRAM builds, and Bioconda packaging.

```bash
# Container image (packs preinstalled at $TRALALA_PACKS)
docker pull ghcr.io/berntpopp/tralala:latest

# Or build from source (binary at target/release/tralala)
cargo build --release
```

Call the bundled locus packs on a BAM and build an offline HTML review page (omit `-p` when `$TRALALA_PACKS`
is set; add `--read-evidence` to `call` for read plots):

```bash
tralala call -r sample.bam -f ref.fa -p packs/ -o out.vcf --json out.json --tsv out.tsv
tralala report --json out.json -p packs/ -o report.html
```

Use `-c catalog.bed` for external catalogues, `-r -` to stream BAM on stdin, or `--fastq` / `--fastq2` for
unaligned reads. Run `tralala --help` for the full option list.

## Documentation

| Guide | Purpose |
| --- | --- |
| [Documentation index](docs/README.md) | Full map of user guides, references, and design records |
| [User guide](docs/user-guide/) | Installation, short and long reads, catalogues and packs, CRAM, sex inference, review report, known limits |
| [Reference](docs/reference/) | CLI options, VCF/TSV/JSON output fields, filters and flags, model parameters |
| [Design](docs/design/) | Architecture specification, decision records (ADRs), and design specs |
| [Development](docs/development/) | Workspace layout, quality gates, tests, fixtures, locus packs, and releases |

## Contributing and citing

See [CONTRIBUTING.md](CONTRIBUTING.md) for build checks and pull request guidelines,
[CODE_OF_CONDUCT.md](CODE_OF_CONDUCT.md) for community standards, and [SECURITY.md](SECURITY.md) for private
vulnerability reporting.

If you use tralala in your work, cite it using [`CITATION.cff`](CITATION.cff).

## License

- **Code:** licensed under the [MIT License](LICENSE).
- **Locus packs:** curated packs in [`packs/`](packs/) are licensed under CC BY 4.0 with upstream attributions
  in [`LICENSE-DATA`](LICENSE-DATA).
