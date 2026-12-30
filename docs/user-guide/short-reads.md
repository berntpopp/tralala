# Calling short reads

This page covers short reads (Illumina, Element, Ultima) from whole genomes (WGS), exomes, capture panels, and
PCR amplicons, as BAM, CRAM, or FASTQ. For every option see the [CLI reference](../reference/cli.md).

## A basic run

```bash
tralala call -r sample.bam -f ref.fa -p packs/ -o out.vcf --json out.json --tsv out.tsv
```

- `-r` takes a BAM or CRAM. Repeat it to pool several runs of one sample; the VCF header lists them in
  `##tralala_inputs=<a.bam,b.bam>`.
- Index your BAM (`.bai` or `.csi`). Without an index, tralala reads the file in one pass and skips reference
  sink tracts, GC tract survival, and index-based sex. If an index is damaged and there is no good one beside
  it, the run stops; rebuild it with `samtools index`.
- Check stderr for these warnings:
  - no reads at any locus: wrong file or index;
  - index older than its file: re-index;
  - no end-of-file marker: the file is probably truncated;
  - read groups naming several samples: their reads are called as one sample.
- `-f` is the reference FASTA with its `.fai` index. Use the same reference the reads were aligned to.
- `-p` is a pack file or a pack directory; `-c` is an external catalog. See
  [catalogs and packs](catalogues-and-packs.md).
- `-t N` runs `N` worker threads. The output is the same at any `N`.
- `-s NAME` sets the VCF sample column name.

## Streaming over stdin

`-r -` reads a BAM from stdin. Pairs are used even when their mates are far apart in the stream:

```bash
samtools view -u -T ref.fa sample.cram | tralala call -r - -f ref.fa -p packs/ -o out.vcf
```

Stdin cannot be pooled with other `-r` inputs. As for any unindexed BAM, no sink tracts are fetched.

## FASTQ without alignment

```bash
tralala call --fastq sample_R1.fq.gz --fastq2 sample_R2.fq.gz -f ref.fa -p packs/ -o out.vcf
```

tralala selects reads by the flanks and motifs of the loci, so you need no aligner. For single-end or long
reads, omit `--fastq2`. You cannot combine `--fastq` with `-r`.

The two files must be R1 and R2 of one run, in the same read order. Mismatched read names or the same file
given twice stop the run. If both files mark their reads as the same mate (`/1`) but the reads differ, tralala
uses them and prints a note.

## Read technology, assay and PCR

`--tech`, `--assay`, and `--pcr` default to `auto`. Auto detection works per locus from its reads:

| Setting | Auto rule | Set by hand when |
| --- | --- | --- |
| `--tech` | Short reads if the median read is at most 350 bp or at least half the reads are paired | Rarely needed for short reads |
| `--assay` | `amplicon` when most anchored templates (a read pair, or a single read) start or end at the same place (fixed primer ends), else `wgs` | **Always pass `--assay capture` for exomes and hybrid-capture panels** (`wes` is an alias); capture is never detected automatically |
| `--pcr` | `pcr` for amplicon and capture; for WGS, `pcr` when the duplicate share of reads is high, else `pcr_free` | You know the library prep |

The PCR mode sets the stutter model (`stutter_theta_pcr` or `stutter_theta_pcr_free` in the
[model parameters](../reference/model-parameters.md)).

## Which reads count

Each read or read pair at a locus is sorted into one kind. The TSV and JSON report how many of each were used:

| Kind | TSV column | Meaning |
| --- | --- | --- |
| Enclosing | `enclosing` | A read that covers the whole repeat and some flank on both sides |
| Spanning pair | `spanning` | Mates sit in both flanks; the insert size tells the length |
| Flanking partial | (JSON `flanking_partial`) | A read that enters the repeat from one flank but does not leave it |
| Anchored in-repeat pair | `anchored_irr` | One mate in a flank, the other entirely inside the repeat |
| Paired in-repeat pair | `paired_irr` | Both mates entirely inside the repeat, assigned to this locus |

An allele longer than the reads can only be sized from spanning pairs, anchored pairs, and paired in-repeat
pairs. Such sizes have wider intervals (`REPCI`) and may carry `FILTER` values such as `PoolOnly`, `PoolShared`,
or `LowerBound`; see [filters and flags](../reference/filters-and-flags.md).

### Amplicon and Cas9 libraries

- **Choose the right assay.** Use `--assay cas9` only for libraries enriched without PCR. It assumes little
  stutter, so PCR-amplified data can turn a homozygote into a one-unit heterozygote with `PASS`. Use
  `--assay amplicon` for those.
- **Long alleles are lower bounds.** Every template has the same ends, so insert size and in-repeat pairs
  cannot size an allele longer than the reads. Such an allele gets `FILTER=LowerBound`. Size it with another
  assay.
- **Trim adapters before mapping.** tralala cuts known adapters (`adapters` in the
  [model parameters](../reference/model-parameters.md)), even when partial or with an error or two. An unknown
  adapter can pass for repeat. Many such calls are filtered, but a heterozygote can also be called homozygous
  for its longer allele with `PASS`.
- **Single-end amplicons:** pass `--assay amplicon` if the reads reach the end of only one allele. `auto` may
  take the library for `wgs`.

## In-repeat pairs parked elsewhere (sink tracts)

Aligners often place pairs from inside an expanded repeat on another long tract of the same motif, with mapping
quality (MAPQ) 0. tralala also reads these "sink tracts":

- By default it uses the bundled sink list for the build it detects from the length of `chr1` (hg38, hg19, or
  T2T). This works for indexed BAM and CRAM only.
- `tralala sinks -f ref.fa -p packs/ -o sinks.bed` builds a list for your own reference or catalog; pass it
  with `--irr-sinks sinks.bed`.
- `--no-irr-sinks` turns sink fetching off.

The VCF header records which list was used in `##tralala_sinks=`.

## Large catalogs

With an indexed BAM or CRAM, `call` processes a large catalog in batches to limit memory: 1.31 GB peak RSS for
50,000 loci (HG002 Illumina WGS, 16 threads). Do not split the catalog, because that can change the results. See
[large catalogs](catalogues-and-packs.md#large-catalogs).

## What to look at in the output

- `GT`, `REPCN` (clinical repeat count per allele), and `REPCI` (95% interval per allele).
- `GQ` and `FILTER`. A short-read call below `GQ` 15 gets `LowGQ`.
- On pack loci: `STR_BAND`, `STR_ZYG`, and `STR_FLAGS`.
- At coding VNTRs such as *MUC1* and *CEL*: `VMUT_STATUS` in the `<VNTRMUT>` record. `not_detected` means that
  enough wild-type reads cover the inside of the repeat. If reads cover only its edges, the status is
  `inconclusive` with `FILTER=LowDepth` (see
  [`<VNTRMUT>` filters](../reference/filters-and-flags.md#filter-on-the-vntrmut-record)).

The full list is in [output fields](../reference/output-fields.md). Difficult cases are in
[known limits](known-limits.md).
