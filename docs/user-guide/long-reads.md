# Calling long reads

This page covers PacBio HiFi, PacBio CLR and Oxford Nanopore (ONT) data, whole-genome or targeted (PCR amplicon,
Cas9 / PureTarget). The command is the same as for short reads:

```bash
tralala call -r sample.hifi.bam -f ref.fa -p packs/ -o out.vcf --json out.json --tsv out.tsv
```

Long-read FASTQ works too: `--fastq reads.fq.gz` without `--fastq2`.

## Read technology and assay

| Setting | Auto rule | Set by hand when |
| --- | --- | --- |
| `--tech` | Long reads if the median read is over 350 bp and most reads are unpaired. Then `hifi` if any read has `rq >= 0.98` or the median base quality is at least 25, `ont` if it is at least 12, else `clr` | The BAM lacks `rq` tags and base qualities are unusual |
| `--assay` | `cas9` when most anchored reads share fixed ends and the run is PCR-free or carries methylation tags; `amplicon` with fixed ends otherwise; else `wgs` | You know the assay. One-copy detection (below) runs only with `--assay wgs` |
| `--pcr` | `pcr_free` for Cas9, `pcr` for amplicon | You know the library prep |

`--max-long-reads N` caps the long reads used per locus, picked evenly by read name. The default is 500 for WGS
and 10,000 for amplicon and Cas9; `0` means no cap.

## What long reads add

- **Sequence-resolved alleles.** Reads that span the repeat give the allele sequence, its per-motif counts
  (`MC`) and its purity (`AP`).
- **Phasing.** Reads are split into two haplotypes using `HP` tags and flanking heterozygous SNVs.
- **Read spread per allele.** `ALLR` (min-max), `ALIQR` (interquartile range) and `SD` (supporting reads) in the
  VCF, and `spread` (`{min, q1, q3, max, support}`) per allele in the JSON. `spread` is `null` when an allele
  has none.
- **Methylation.** With `MM` / `ML` tags, `METH` reports the mean CpG methylation per haplotype across the
  locus window. When a read's alignment fails to project onto the locus window, when the window contains
  zero CpG sites, or for reads harvested from a paralog span, methylation is omitted (`None` / `.`) rather
  than falling back to a whole-read average.
- **Genome-wide catalogues.** Long-read `call` streams large catalogues in a single pass (`<0.5 GB` RSS on
  ~1 million TRGT loci); see [large catalogues](catalogues-and-packs.md#large-catalogues).
- **Somatic spread.** `SOM_SD` is the somatic spread of an allele in repeat units, when the reads vary more than
  sequencing error explains.
- **Alleles longer than the reads.** Reads that enter the repeat but are soft-clipped inside it still count.
  When the longest allele is sized only from such read ends, its `REPCN` is a lower bound and `STR_FLAGS` has
  `LOWER_BOUND_SIZE`. If those read ends hold a repeat of no motif the pack counts, the call is `inconclusive`
  with `CLASS_UNRESOLVED` and `LowSupport`: a breakpoint into a telomere or satellite looks the same. The same
  holds when the pack's own repeat in them, before the foreign one, is too short for the reported status.
- **One-copy loci.** On `--assay wgs`, an autosomal pack locus whose reads all show one allele at about half the
  expected depth, and are unlikely under two copies, is reported as one allele (`GT` `1`, as on male chrX) and
  flagged `HEMIZYGOUS_SUSPECT`, with `INFO/HEMI_RATIO` and `INFO/HEMI_P`. At a locus whose pack names a paralog,
  only reads placed uniquely (MAPQ at least 1) count. Catalogue loci never take part. See
  [filters and flags](../reference/filters-and-flags.md).

## Haplotags

With `HP` tags (1 and 2) on the reads, tralala uses them to split reads into the two copies. Without them it
splits reads itself, using heterozygous SNVs in the flanks, and where there are none it compares read lengths
with the slip rates measured on real reads (`long_slip`). A heterozygous call whose alleles differ by one repeat
unit is then still missed somewhat more often than with tags, most on ONT dinucleotide repeats at low depth (on
real HG002 ONT at about 14x, 1 to 2.5 points of one-unit het recall at dinucleotides; HiFi shows no difference).

When fewer than half of the primary reads spanning the loci carry `HP` 1 or 2 (`haplotags.warn_below_share`,
`0.5`), a long-read run logs one warning, writes `##tralala_haplotags=` to the VCF header with the tagged share,
and adds the same advice to the JSON `provenance`. The calls themselves do not change. For best results,
haplotag the reads with a read-backed phasing tool before calling.

## Quality and filters

A long-read call below `GQ` 10 gets `FILTER=LowGQ`, and an allele with a 95% interval of 6 or more units gets
`WideCI`. Both are skipped on a pack-locus call with an allele past `normal` when every allele's interval sits
inside one clinical band, no allele is low-support or somatic, and the status is not `inconclusive`: past read
length, the band is what a report needs. Such a call that is still below the `GQ` floor carries
`STR_FLAGS=SizeUncertain`: an exact size, or one allele against two of close lengths, is uncertain, the bands are not.

`GQ` is platform-calibrated and capped by four independent checks:

- **Size uncertainty.** Tolerant 95% CI width maps to `GQ` via `long_gq.hifi_size_gq` (`[30, 11, 3, 1]`)
  on HiFi and `long_gq.ont_size_gq` (`[15, 11, 3, 1]`) on ONT, CLR, and Auto.
- **Untagged homozygous allele dropout.** A diploid or polyploid homozygous spanning call is capped at the
  binomial allele-dropout Phred `-10 log10(0.5^(n - 1))` over spanning reads consistent with the called
  allele. The cap is lifted when both `HP=1` and `HP=2` carry at least 2 reads.
- **Right-censored alleles (`LOWER_BOUND_SIZE`).** An unspanned allele is capped at `GQ` 22 when spanning
  support is present with at least 2 censored reads, 12 with at least 3 censored reads and no spanning reads,
  and `long_gq.ambiguous_gq` (9) below that.
- **Het-vs-hom margin.** `GQ` is also at most the Phred chance that the other het-or-hom reading of the
  reads is the right one: a call at the edge between a het and a hom gets 3 and is filtered, while a clear
  one keeps its `GQ` (`long_gq.margin_phred_scale`). A hom whose two haplotypes are separated by haplotags
  or flank SNVs and share one length is not at that edge and keeps its `GQ`.

An allele seen in one or two spanning reads, or shown by haplotags alone on under 1 % of the reads, gets
`STR_FLAGS=SINGLE_READ_ALLELE` and `STR_ZYG=inconclusive`.

A call of one allele says when it may have missed a second one:

- `SECOND_ALLELE_SUSPECT`: a few reads show a clearly different length, or end inside a clearly longer repeat,
  but are too few to call. `STR_ZYG` is `inconclusive` when that allele would change it. How many reads count
  grows with depth, so a chimeric read in a deep sample does not.
- `SECOND_COPY_UNSEEN`: a status that needs both copies (`unaffected`, or a disease that needs two expanded ones) is
  `inconclusive` because the reads may all come from one copy: 6 or fewer with
  neither haplotags nor flank SNVs showing both copies, or any number haplotagged to one haplotype.
- `HAPLOTYPE_MISSING`: the haplotagged reads are almost all of one haplotype. Check for allele dropout.

## Sink tracts on long reads

Long-read aligners can park a short-flank read of an expanded allele on a long, degenerate tract dominated by
the same motif. `tralala sinks` lists those tracts with a fifth column `long`; only long-read runs use them. See
[short reads](short-reads.md#in-repeat-pairs-parked-elsewhere-sink-tracts) for how sink lists are chosen.

Cases that are still hard on long reads, mostly ONT dinucleotide hets, are in [known limits](known-limits.md).
