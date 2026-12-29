# Calling short reads

This page covers Illumina-type paired-end data (Illumina, Element, Ultima): WGS, exome or other capture panels,
PCR amplicons, and FASTQ input. For every option see the [CLI reference](../reference/cli.md).

## A basic run

```bash
tralala call -r sample.bam -f ref.fa -p packs/ -o out.vcf --json out.json --tsv out.tsv
```

- `-r` takes a BAM or CRAM, indexed (`.bai` / `.csi`) or not. Repeat `-r` to pool several runs of one sample;
  the VCF then records their names in `##tralala_inputs=<a.bam,b.bam>`. A BAM without an index is read in one pass,
  without reference sink tracts, GC tract survival and index-based sex, and a note on stderr says so. A damaged
  index is passed over with a note if a good one (`.bai` or `.csi`) lies beside it, else the run stops: make it again
  with `samtools index`.
  Check the warnings on stderr: no read at any locus (wrong file or index), an index older than its file (re-index it), a file without its end-of-file marker
  (probably truncated), and read groups that name several samples (their reads are called as one).
- `-f` is the reference FASTA with its `.fai` index. Use the same reference the reads were aligned to.
- `-p` is a pack file or a pack directory; `-c` is an external catalogue. See
  [catalogues and packs](catalogues-and-packs.md).
- `-t N` runs `N` worker threads. The output is the same at any `N`.
- `-s NAME` sets the VCF sample column name.

## Streaming over stdin

`-r -` reads an unindexed BAM from stdin. Mates are paired up from the stream in both directions, so a pair whose
mates sit far apart is still used:

```bash
samtools view -u -T ref.fa sample.cram | tralala call -r - -f ref.fa -p packs/ -o out.vcf
```

Stdin cannot be pooled with other `-r` inputs. As for any unindexed BAM, no sink tracts are fetched.

## FASTQ without alignment

```bash
tralala call --fastq sample_R1.fq.gz --fastq2 sample_R2.fq.gz -f ref.fa -p packs/ -o out.vcf
```

Reads are baited by the flanks and motifs of the catalogue loci; no aligner is needed. `--fastq2` is optional
(single-end and long-read FASTQ work with `--fastq` alone). `--fastq` and `-r` cannot be combined. The two files must
be the R1 and R2 of one run in the same read order. Differing read names, one file given twice and a copy of it are
errors. Files that both mark their reads as the same mate (`/1` in both) are used if the reads differ, with a note.

## Read technology, assay and PCR

`--tech`, `--assay` and `--pcr` default to `auto`. Auto detection works per locus from its reads:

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

An allele longer than the reads can only be sized from spanning pairs, anchored pairs and paired in-repeat
pairs. Such sizes have wider intervals (`REPCI`) and may carry `FILTER` values such as `PoolOnly`, `PoolShared`
or `LowerBound`; see [filters and flags](../reference/filters-and-flags.md).

Use `--assay cas9` only for libraries enriched without PCR. It assumes little stutter, so in PCR-amplified data a
homozygote can be called a one-unit het with `PASS`; such data belong in `--assay amplicon`.

In an amplicon or Cas9 library every template starts and ends at the same place, so neither the insert size nor
in-repeat pairs can size a long allele. One that no read (or merged pair) encloses is reported as the longest
repeat its reads show, with `FILTER=LowerBound`. Size it with another assay.

Trim the adapters before mapping when you can. A template shorter than the read runs on into the adapter; reads
of an amplicon or Cas9 library are cut there when the adapter is a known one (`adapters` in the
[model parameters](../reference/model-parameters.md)), also with a sequencing error or two or only its first
9 bases. An unknown adapter stays in the read and can pass for repeat: such calls are often filtered or a lower
bound, but the shorter allele of a heterozygote can also be missed, and the longer one called homozygous with
`PASS`. In a single-end library whose reads reach the end of only one allele, pass `--assay amplicon`:
the read ends differ by allele, and `auto` may take the library for `wgs`.

## In-repeat pairs parked elsewhere (sink tracts)

The aligner often places pairs from inside an expanded repeat on another long, pure tract of the same motif, at
MAPQ 0. tralala fetches those "sink tracts" too:

- By default it uses the bundled sink list for the build it detects from the length of `chr1` (hg38, hg19 or
  T2T). This works for indexed BAM and CRAM only.
- `tralala sinks -f ref.fa -p packs/ -o sinks.bed` builds a list for your own reference or catalogue; pass it
  with `--irr-sinks sinks.bed`.
- `--no-irr-sinks` turns sink fetching off.

The VCF header records which list was used in `##tralala_sinks=`.

## Large catalogues

Short-read `call` holds every locus's reads in memory at once and warns above 50,000 loci. See
[large catalogues](catalogues-and-packs.md#large-catalogues) for sharding guidance and how long-read
streaming differs.

## What to look at in the output

- `GT`, `REPCN` (clinical repeat count per allele) and `REPCI` (95% interval per allele).
- `GQ` and `FILTER`. A short-read call below `GQ` 15 gets `LowGQ`.
- On pack loci: `STR_BAND`, `STR_ZYG` and `STR_FLAGS`.
- On coding VNTR pack loci with `<VNTRMUT>` records (such as *MUC1* and *CEL*): `VMUT_STATUS` reports
  `not_detected` only when interior cyclic wild-type depth clears the floor (`#107`); boundary-only depth
  is reported `inconclusive` with `FILTER=LowDepth`
  ([`<VNTRMUT>` filters](../reference/filters-and-flags.md#filter-on-the-vntrmut-record)).

The full list is in [output fields](../reference/output-fields.md). Cases that are still hard are in
[known limits](known-limits.md).
