# Calling long reads

This page covers PacBio HiFi, PacBio CLR, and Oxford Nanopore (ONT) data, whole-genome or targeted (PCR
amplicon, Cas9 / PureTarget). The command is the same as for short reads:

```bash
tralala call -r sample.hifi.bam -f ref.fa -p packs/ -o out.vcf --json out.json --tsv out.tsv
```

Long-read FASTQ works too: `--fastq reads.fq.gz` without `--fastq2`.

## Read technology and assay

| Setting | Auto rule | Set by hand when |
| --- | --- | --- |
| `--tech` | Long reads: median length over 350 bp and most reads unpaired. Then `hifi` if any read has `rq >= 0.98` or median base quality is 25 or more; `ont` if it is 12 to under 25; else `clr` | The BAM lacks `rq` tags and base qualities are unusual |
| `--assay` | `cas9` when most anchored reads share fixed ends and the run is PCR-free or carries methylation tags; `amplicon` with fixed ends otherwise; else `wgs` | You know the assay. One-copy detection (below) runs only with `--assay wgs` |
| `--pcr` | `pcr_free` for Cas9, `pcr` for amplicon | You know the library prep |

`--max-long-reads N` caps the long reads used per locus, picked evenly by read name. The default is 500 for WGS
and 10,000 for amplicon and Cas9; `0` means no cap.

## What long reads add

- **Sequence-resolved alleles.** Reads that span the repeat give the allele sequence, its per-motif counts
  (`MC`), and its purity (`AP`).
- **Phasing.** Reads are split into two haplotypes using `HP` tags and flanking heterozygous SNVs.
- **Read spread per allele.** In the VCF: `ALLR` (min-max), `ALIQR` (interquartile range), and `SD`
  (supporting reads). In the JSON: `spread` (`{min, q1, q3, max, support}`), or `null` if there is none.
- **Methylation.** With `MM` / `ML` tags, `METH` reports the mean CpG methylation per haplotype across the
  locus window. It is missing (`.`) when the window has no CpG site, the read's alignment does not map onto
  the window, or the read comes from a paralog.
- **Genome-wide catalogs.** No sharding needed; see [large catalogs](catalogues-and-packs.md#large-catalogs).
- **Somatic spread.** `SOM_SD` is the somatic spread of an allele in repeat units, when the reads vary more
  than sequencing error explains.
- **Alleles longer than the reads.** Reads that enter the repeat but are soft-clipped inside it still count.
  If the longest allele is sized only from such reads, `REPCN` is a lower bound and `STR_FLAGS` has
  `LOWER_BOUND_SIZE`. The call is `inconclusive`, with `CLASS_UNRESOLVED` and `LowSupport`, if the read ends
  hold a repeat the pack does not count, or too little of the pack's own repeat to support the status. A
  breakpoint into a telomere or satellite looks the same.
- **One-copy loci.** With `--assay wgs`, an autosomal pack locus with one allele at about half the expected
  depth can be reported as a single copy (`GT` `1`). It is flagged `HEMIZYGOUS_SUSPECT`, with
  `INFO/HEMI_RATIO` and `INFO/HEMI_P`. Where the pack names a paralog, only uniquely placed reads (mapping
  quality at least 1) count. Catalog loci are not tested. See
  [filters and flags](../reference/filters-and-flags.md).

## Haplotags

For best results, haplotag the reads with a read-backed phasing tool before calling. Where a locus has reads of several phase sets (`PS`), only the tags of the set with the most reads count. tralala uses `HP` tags 1
and 2 to separate the two copies. Without tags, it uses heterozygous SNVs in the flanks or, failing that, read
lengths and measured slip rates (`long_slip`).

Without tags, more one-unit heterozygotes are missed at ONT dinucleotide repeats at low depth (see
[known limits](known-limits.md#long-reads)). HiFi shows no difference.

If fewer than half of the primary reads spanning the loci are tagged (`haplotags.warn_below_share`), the run
warns once and records this in the VCF header (`##tralala_haplotags=`) and the JSON `provenance`. The calls do
not change.

## Quality and filters

A long-read call below `GQ` 10 gets `FILTER=LowGQ`, and an allele with a 95% interval of 6 or more units gets
`WideCI`. Neither filter applies to a pack locus with an allele outside `normal` if all of these hold:

- each allele's interval lies within one clinical band;
- no allele is low-support or somatic;
- the status is not `inconclusive`.

Here the band is certain even if the exact size is not. If `GQ` is still below 10, the call gets
`STR_FLAGS=SizeUncertain`: the exact size, or whether there are one or two alleles of similar length, is
uncertain.

`GQ` is the lowest value allowed by these checks:

- **Size uncertainty.** A wider 95% interval gives a lower `GQ`: `long_gq.hifi_size_gq` (`[30, 11, 3, 1]`) on
  HiFi, `long_gq.ont_size_gq` (`[15, 11, 3, 1]`) otherwise.
- **Missed second allele.** A homozygous call is capped by the chance that the other allele was not sampled:
  `-10 log10(0.5^(n - 1))` for `n` spanning reads that fit the allele. There is no cap if `HP=1` and `HP=2`
  each have at least 2 reads.
- **Alleles no read spans (`LOWER_BOUND_SIZE`).** The cap is 22 with spanning reads and at least 2 reads that
  end inside the repeat, 12 with no spanning reads and at least 3 such reads, and 9 otherwise
  (`long_gq.ambiguous_gq`).
- **Heterozygous or homozygous.** If both explain the reads almost equally well, `GQ` drops to 3 and the call
  is filtered (`long_gq.margin_phred_scale`). This does not apply to a homozygote whose two haplotypes are
  separated by tags or flank SNVs.

An allele seen in one or two spanning reads, or shown only by haplotags on under 1% of the reads, gets
`STR_FLAGS=SINGLE_READ_ALLELE` and `STR_ZYG=inconclusive`.

These flags mark a one-allele call that may have missed a second allele:

- `SECOND_ALLELE_SUSPECT`: a few reads show a clearly different length or end inside a clearly longer repeat,
  but too few to call. `STR_ZYG` is `inconclusive` if that allele would change it. The number of reads needed
  grows with depth, so one chimeric read in a deep sample does not trigger it.
- `SECOND_COPY_UNSEEN`: all reads may come from one copy, so a status that needs both copies is
  `inconclusive`. This applies to 6 or fewer reads when neither haplotags nor flank SNVs show both copies, or
  to any number of reads tagged to one haplotype.
- `HAPLOTYPE_MISSING`: the haplotagged reads are almost all of one haplotype. Check for allele dropout.
- `READS_WITHOUT_REPEAT`: at least 20% of the reads across the locus show no readable repeat, so an allele with
  a deletion or a large insertion may be left out. `GQ` is below the `PASS` floor, and a status that needs both
  copies is `inconclusive`.

## Sink tracts on long reads

Long-read aligners can park a short-flank read of an expanded allele on a long, degenerate tract dominated by
the same motif. `tralala sinks` lists those tracts with a fifth column `long`; only long-read runs use them.
See [short reads](short-reads.md#in-repeat-pairs-parked-elsewhere-sink-tracts) for how sink lists are chosen.

Difficult cases on long reads, mostly ONT dinucleotide heterozygotes, are in
[known limits](known-limits.md).
