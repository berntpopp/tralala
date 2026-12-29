# Filters and flags

`FILTER` says whether a call can be used as it stands. `STR_FLAGS` (`INFO/STR_FLAGS`, TSV `str_flags`, JSON
`str_flags`) says why a call needs a closer look. A call can carry several of each. The exact header text of
each value is in [output fields](output-fields.md#filter); this page explains when each is set, from the code
that sets it.

## FILTER on the repeat record

| FILTER | Set when |
| --- | --- |
| `PASS` | None of the below apply. A locus with ploidy 0 (for example chrY in an `XX` sample, or a pseudoautosomal chrY locus that the reference masks, which is called on chrX) is also `PASS` with a missing `GT`, unless `ParUnresolved` or `ReferenceMismatch` applies |
| `NoReads` | The locus has no alleles and no informative reads of its own (pooled pairs do not count) |
| `NotAssessable` | The locus has no alleles but does have reads: too few for a genotype (`STR_FLAGS=THIN_EVIDENCE`), or a capture locus without in-repeat pairs, where an expansion cannot be assessed (`STR_FLAGS=CAPTURE_POOL_EMPTY`) |
| `LowGQ` | `GQ` is below the floor of the read type: 15 for short reads, 10 for long reads (`pass_gq.low_gq_below_short` / `low_gq_below_long`, written in `##tralala_low_gq_below`). Not set on a band-certain long-read call (see below) |
| `WideCI` | An allele's 95% interval spans 6 or more repeat units. Not set on a band-certain long-read call |
| `LowSupport` | A second allele at `GQ` 5 or less with no enclosing or in-repeat support (short reads), a short-read het whose minor allele has at most 2 reads at under 15% of 10 or more enclosing reads (`pass_gq.thin_het_max_minor_reads`, `thin_het_max_minor_share`, `thin_het_min_enclosing`; an enclosing read counts for the allele nearer its length in bp, and partial reads past the other allele count for a longer minor allele), an allele from a single spanning long read, or a pack-locus allele that only long reads ending in a repeat of no motif the pack counts show |
| `LowDepth` | Fewer than 4 reads or pairs of any kind, and no paired in-repeat pairs |
| `SumRidge` | A biallelic expansion longer than the fragments: only the sum of the two alleles is well defined (`INFO/BIALLELIC_RIDGE`, `SUMCN`, `SUMCI`, `BOTH_GE`) |
| `LowerBound` | An allele is longer than the reads can show (`lower_bound_bp` in the JSON). The motif GC lies outside the flank GC the sample was fitted on, and too few pure in-repeat pairs show that such reads survive, so the size is a lower bound. `REPCI` stays the interval that set `STR_BAND`. In amplicon and Cas9 short reads: no read encloses the allele, only partial reads and pairs that reach past every enclosed one; `REPCN` is what they show and the upper end of `REPCI` is open |
| `PoolOnly` | An allele longer than a fragment is sized only by pooled in-repeat pairs, with too few anchored in-repeat pairs at the locus itself (`STR_FLAGS=POOL_ONLY`); `GQ` is capped |
| `PoolShared` | The long allele is sized by pooled in-repeat pairs that another locus of the same motif pool also claims, and neither has enclosing or spanning reads: the split between them cannot be told. `REPCI` then runs from the locus's own reads to the whole shared pool (`STR_FLAGS=POOL_SHARED`) |
| `ParUnresolved` | Pseudoautosomal locus, and the reference has its chrY copy unmasked: reads of either copy can lie on both, so an allele may be missing here or lie on the other record (`STR_FLAGS=PAR_UNRESOLVED`). `STR_ZYG` is not `unaffected`. Also set, with `GQ` 0, on the chrY record of a sample without a Y chromosome. See [pseudoautosomal regions](../user-guide/sex-inference.md#pseudoautosomal-regions) |
| `ReferenceMismatch` | The reference does not hold the pack's repeat at the locus, so the reads there may come from unrelated sequence (`STR_FLAGS=REFERENCE_MISMATCH`). `STR_ZYG` is `inconclusive` whatever the alleles, and so is a `<VNTRMUT>` record, with the same `FILTER`. See [the genome build](../user-guide/catalogues-and-packs.md#the-genome-build) |
| `SatelliteFlank` | The locus flank is itself a satellite of the motif, so in-repeat pairs are unusable and an allele longer than a read is a lower bound (`STR_FLAGS=SATELLITE_FLANK`) |
| `MosaicSwitch` | `GT` is a majority homozygote that replaced a het, because the longer allele fits better as a minority (mosaic) share (`INFO/MOSAIC_REPCN`). Allelic bias can look the same |

**Band-certain long-read calls.** On a long-read pack-locus call, `LowGQ` and `WideCI` are skipped when an
allele is past `normal`, every allele's 95% interval sits inside one clinical band (none `uncertain` or
missing), no allele is low-support or somatic, and `STR_ZYG` is not `inconclusive`
(`pass_gq.long_band_pass`, default on). If such a call's `GQ` is under the floor it carries
`STR_FLAGS=SizeUncertain`.

## FILTER on the `<VNTRMUT>` record

| FILTER | Set when |
| --- | --- |
| `LowDepth` | The reads cannot rule a mutation out. Short reads: single-copy depth or interior cyclic wild-type depth is below the floor (`#107`: boundary-only reads cannot exclude an interior frameshift, so `not_detected` requires sufficient interior wild-type coverage). Long reads: fewer than 4 spanning reads per copy (without 3 spanning reads a mutation can be found but never ruled out), or a het carrier could show as few mutant reads as were seen with a chance above `mut_long.max_carrier_miss` (1 %), given how many units these reads read cleanly |
| `AlleleDropout` | Suspected loss of one allele: under 5 spanning reads of the rarer haplotype in an amplicon or in a sample phased as het, or haplotagged long reads (at least 8, and half of the spanning reads) of which under 10 % come from one of the two copies (`mut_long.dropout_*`, `mut_long.hap_min_tagged_frac`) |
| `StrandBias` | All mutant support is on one sequencing strand |
| `NovelReview` | A mutation not in the catalogue, found by the frame rule; needs review |
| `HpNoise` | Long-read homopolymer slips in this sample are too frequent to rule out a het frameshift in that run: some reads show the edit, too few to call it and too many to exclude a carrier. Absence is not evidence |
| `WideCI` | Short reads: a weak call on an allele whose 95% interval is too wide to place it |
| `ReferenceMismatch` | As on the repeat record. No mutation is reported |

**When long reads say `not_detected`.** A sample without a call is `not_detected` only when, for a mutation no
read shows and for every catalogued one that some reads show, a het carrier would show that few mutant reads
with a chance of at most `mut_long.max_carrier_miss`. The carrier's expected share is the share of units read
without an indel, halved for two copies. Reads split by haplotype (two allele lengths, or haplotags) are
tested per haplotype, which needs fewer reads and improves split-haplotype carrier sensitivity (such as ONT
*MUC1* `dupC`, `#108`). Error-free reads need 8 spanning reads; reads with many indels need more, and very noisy
ones never reach it. When haplotags split alleles of one length, `VMUT_HAP` is the `HP` tag.

## STR_FLAGS

| Flag | Meaning |
| --- | --- |
| `CLASS_UNRESOLVED` | The allele class was not seen in the reads; the worst plausible band is reported. Also set, with `STR_ZYG` `inconclusive` and `LowSupport`, when a longest allele no long read spans rests on read ends in a repeat of no motif the pack counts (telomere, satellite or other microsatellite), or in too little of the pack's own repeat before one for the status: a breakpoint or chimeric reads can look like that |
| `SINGLE_READ_ALLELE` | An allele comes from one or two spanning long reads beside a better-supported one, or haplotags alone show it on fewer reads than the support floor (`long_min_allele_fraction`, 1 % of the spanning reads); `STR_ZYG` is `inconclusive` (also `FILTER=LowSupport`) |
| `SECOND_ALLELE_SUSPECT` | Long reads: one allele is called, but some reads left out of it span a clearly different length, or end inside a clearly longer repeat, and at this depth a real second allele could have given that few (`long_second_allele.min_het_p`: 1 read of up to 10, 2 of up to 38, 5 of 60, 80 of 500), or haplotags put them alone on the other haplotype. The call stands. When that allele would change `STR_ZYG`, `STR_ZYG` is `inconclusive`, `FILTER=LowSupport` and `GQ` is at most 3, as for `SINGLE_READ_ALLELE` |
| `SECOND_COPY_UNSEEN` | Long reads: the clinical status needs both copies (`unaffected`, or a biallelic rule), but there are so few reads that all may come from one copy (chance above `long_second_allele.max_one_copy_p`, 0.01: 6 reads or fewer) and neither haplotags nor flank SNVs show both, or the reads, however many, are haplotagged to one haplotype only: `STR_ZYG` is `inconclusive` |
| `HAPLOTYPE_MISSING` | Long reads: one allele is called, at least 80% of the reads carry `HP` tags and almost all name one haplotype (`long_second_allele.missing_hap_max_p`: none of 10 reads on the other, 1 of 14, 2 of 20). Points to allele dropout or a deletion. Advisory: no other field changes |
| `LOWER_BOUND_SIZE` | The longest allele is sized only from long-read ends inside the repeat. Its `REPCN` is a lower bound (the longest in-repeat tail seen) and the upper end of its `REPCI` is an extrapolation |
| `MOSAIC_<BAND>` | A mosaic allele (`INFO/MOSAIC_REPCN`) falls in that band, for example `MOSAIC_PATHOGENIC`. At premutation or worse, `STR_ZYG` is not `unaffected` |
| `LongGqHomLean` | Long-read `GQ` capped: one-sided reads one unit off |
| `LongGqSomaticSe` | Long-read `GQ` capped: the somatic median is imprecise |
| `LongGqMixedMotif` | Long-read `GQ` capped: an impure mixed-motif allele |
| `SizeUncertain` | A band-certain long-read call that passes on its bands but whose `GQ` is under the floor: either its size is not confident even to `long_gq.size_tolerance_frac`, or the reads hardly tell one allele from two of close lengths (`long_gq.margin_phred_scale`). The bands hold in both cases |
| `THIN_EVIDENCE` | Reads at the locus, but too few for a genotype (`FILTER=NotAssessable`) |
| `CAPTURE_POOL_EMPTY` | Capture locus covered, but without in-repeat pairs an expansion cannot be assessed (`FILTER=NotAssessable`) |
| `UNENCLOSABLE` | Short reads: no read encloses the locus and an allele is longer than a read can enclose, with no partial read through its counted repeat. Its exact size rests on partial reads and pairs, so `GQ` is capped under the floor (`pass_gq.unenclosable_max_gq`, 14) and `FILTER=LowGQ` |
| `THIN_PM1` | A het one unit apart whose minor allele has at most 3 enclosing fragments (`pass_gq.thin_pm1_max_minor_fragments`): `GQ` is capped at the floor |
| `LONGER_READS` | Amplicon or Cas9 short reads: at least 5 % of the templates (`amplicon.longer_min_share`, and two of them) do not enclose the repeat and reach past the longest called allele, but are too few to call a longer one. A poorly amplified expansion or chimeric templates: `GQ` is capped at 14 (`LowGQ`) and `STR_ZYG` is not `unaffected` |
| `POOL_ONLY` | See `FILTER=PoolOnly` |
| `POOL_SHARED` | See `FILTER=PoolShared` |
| `PAR_UNRESOLVED` | See `FILTER=ParUnresolved` |
| `REFERENCE_MISMATCH` | See `FILTER=ReferenceMismatch` |
| `SATELLITE_FLANK` | See `FILTER=SatelliteFlank` |
| `EXPANSION_EVIDENCE` | Capture: a thin, inconclusive call is kept rather than made a no-call, because enough distinct molecules carry a pure repeat tract past the normal band (`sink_gate.pool_only.capture_min_expansion_molecules`) |
| `HEMIZYGOUS_SUSPECT` | Long reads, `--assay wgs`, autosomal pack locus: all reads show one allele at a depth that is unlikely for two copies (`INFO/HEMI_RATIO`, `INFO/HEMI_P`). Reported as one allele (`GT` `1`), not a hom. Points to a heterozygous deletion of the locus |
| `PARALOG_UNRESOLVED` | Short reads at a locus whose pack names a paralog: every read of the short allele maps equally well to the paralog (MAPQ at most `paralog_tie.max_tied_mapq`). Next to an expansion no read encloses, that allele is unresolved (`GT` `./1`) |
| `PARTIAL_CLASS_<CLASS>` | Advisory only: partial reads suggest a different class for an allele. The call itself (`GT`, `REPCN`, `REPCI`, `GQ`, `STR_BAND`, `STR_ZYG`) ignores them |

The parameter names in this table are keys of [`--model-params`](model-parameters.md).
