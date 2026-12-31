# Filters and flags

`FILTER` says whether a call can be used as it stands. `STR_FLAGS` (`INFO/STR_FLAGS`, TSV `str_flags`, JSON
`str_flags`) says why a call needs a closer look. A call can carry several of each. This page explains when
each is set; the exact header text is in [output fields](output-fields.md#filter). *Het* and *hom* mean
heterozygous and homozygous.

## FILTER on the repeat record

| FILTER | Set when |
| --- | --- |
| `PASS` | No other filter applies. A locus with ploidy 0 also passes, with a missing `GT`: for example chrY in an `XX` sample, or a pseudoautosomal chrY locus that the reference masks (called on chrX instead) |
| `NoReads` | The locus has no alleles and no informative reads of its own (pooled pairs do not count) |
| `NotAssessable` | The locus has no alleles but does have reads: too few for a genotype (`STR_FLAGS=THIN_EVIDENCE`), or a capture locus without in-repeat pairs, where an expansion cannot be assessed (`STR_FLAGS=CAPTURE_POOL_EMPTY`) |
| `LowGQ` | `GQ` is below the floor of the read type: 15 for short reads, 10 for long reads (`pass_gq.low_gq_below_short` / `low_gq_below_long`, written in `##tralala_low_gq_below`). Not set on a band-certain long-read call (see below) |
| `WideCI` | An allele's 95% interval spans 6 or more repeat units. Not set on a band-certain long-read call |
| `LowSupport` | Any of:<br>• Short reads: a second allele at `GQ` 5 or less with no enclosing or in-repeat support.<br>• Short reads: a het whose minor allele has at most 2 reads, and under 15% of 10 or more enclosing reads (`pass_gq.thin_het_max_minor_reads`, `thin_het_max_minor_share`, `thin_het_min_enclosing`). Each enclosing read counts for the allele nearer its length; partial reads past the other allele count for a longer minor allele.<br>• Long reads: an allele from one or two spanning reads beside a better-supported allele (`SINGLE_READ_ALLELE`).<br>• Long reads: a possible second allele that would change `STR_ZYG` (`SECOND_ALLELE_SUSPECT`).<br>• Long reads: a pack-locus allele seen only in reads that end in a repeat the pack does not count |
| `LowDepth` | Fewer than 4 reads or pairs of any kind, and no paired in-repeat pairs |
| `SumRidge` | A biallelic expansion longer than the fragments: only the sum of the two alleles is well defined (`INFO/BIALLELIC_RIDGE`, `SUMCN`, `SUMCI`, `BOTH_GE`) |
| `LowerBound` | An allele is longer than the reads can show (`lower_bound_bp` in the JSON), so its size is a lower bound. Either:<br>• The motif's GC content is outside the flank GC range fitted for the sample, and too few pure in-repeat pairs show that such reads survive. `REPCI` stays the interval that set `STR_BAND`.<br>• Amplicon and Cas9 short reads: no read encloses the allele; only partial reads and pairs reach past the enclosed ones. `REPCN` is what they show, and the upper end of `REPCI` is open |
| `PoolOnly` | An allele longer than a fragment is sized only by pooled in-repeat pairs, with too few anchored in-repeat pairs at the locus itself (`STR_FLAGS=POOL_ONLY`); `GQ` is capped |
| `PoolShared` | The long allele is sized by pooled in-repeat pairs that another locus of the same motif pool also claims, and neither has enclosing or spanning reads, so the pairs cannot be divided between them. `REPCI` then runs from the locus's own reads to the whole shared pool (`STR_FLAGS=POOL_SHARED`) |
| `ParUnresolved` | A pseudoautosomal locus whose chrY copy is not masked in the reference. Reads from either copy can align to the other, so an allele may be missing here or appear on the other record (`STR_FLAGS=PAR_UNRESOLVED`). `STR_ZYG` is not `unaffected`. Also set, with `GQ` 0, on the chrY record of a sample without a Y chromosome. See [pseudoautosomal regions](../user-guide/sex-inference.md#pseudoautosomal-regions) |
| `ReferenceMismatch` | The reference does not hold the pack's repeat at the locus, so the reads there may come from unrelated sequence (`STR_FLAGS=REFERENCE_MISMATCH`). `STR_ZYG` is always `inconclusive`. A `<VNTRMUT>` record is also `inconclusive` and gets the same `FILTER`. See [the genome build](../user-guide/catalogues-and-packs.md#the-genome-build) |
| `SatelliteFlank` | The locus flank is itself a satellite of the motif, so in-repeat pairs are unusable and an allele longer than a read is a lower bound (`STR_FLAGS=SATELLITE_FLANK`) |
| `MosaicSwitch` | `GT` is a majority homozygote that replaced a het, because the longer allele fits better as a minority (mosaic) share (`INFO/MOSAIC_REPCN`). Allelic bias can look the same |

**Band-certain long-read calls.** A long-read call at a pack locus skips `LowGQ` and `WideCI`
(`pass_gq.long_band_pass`, on by default) when all of these hold:

- An allele is past `normal`.
- Every allele's 95% interval sits inside one clinical band, none of them `uncertain` or missing.
- No allele is low-support or somatic.
- `STR_ZYG` is not `inconclusive`.

If `GQ` is under the floor, the call carries `STR_FLAGS=SizeUncertain`.

## FILTER on the `<VNTRMUT>` record

| FILTER | Set when |
| --- | --- |
| `LowDepth` | The reads cannot rule out a mutation.<br>• Short reads: single-copy depth, or wild-type depth inside the repeat, is below the floor. Reads at the repeat's edges cannot exclude a frameshift inside it.<br>• Long reads: fewer than 4 spanning reads per copy, or a het carrier could show this few mutant reads with a chance above 1% (`mut_long.max_carrier_miss`), given how cleanly the reads cover the units |
| `AlleleDropout` | One allele may be lost. Either:<br>• The rarer haplotype has under 5 spanning reads, in an amplicon or a sample phased as het.<br>• At least 8 long reads, and half of the spanning reads, are haplotagged, but under 10% of them come from one copy (`mut_long.dropout_*`, `mut_long.hap_min_tagged_frac`) |
| `StrandBias` | All mutant support is on one sequencing strand |
| `NovelReview` | A mutation not in the catalog, found by the frame rule; needs review |
| `HpNoise` | Long-read homopolymer slips in this sample are too frequent to rule out a het frameshift in that run: too few reads show the edit to call it, but too many to exclude a carrier. Do not read this as a negative result |
| `WideCI` | Short reads: a weak call on an allele whose 95% interval is too wide to place it |
| `ReferenceMismatch` | As on the repeat record. No mutation is reported |

**When long reads say `not_detected`.** The reads must make a het carrier unlikely. For a mutation no read
shows, and for each cataloged mutation that some reads show, the chance that a carrier would show so few mutant
reads must be at most `mut_long.max_carrier_miss`.

- The expected share of mutant reads is the share of units read without an indel, halved for two copies.
- Reads split by haplotype (two allele lengths, or haplotags) are tested per haplotype. This needs fewer reads.
- Error-free reads need 8 spanning reads. Reads with many indels need more, and very noisy reads never qualify.
- When haplotags split alleles of one length, `VMUT_HAP` is the `HP` tag.

## STR_FLAGS

| Flag | Meaning |
| --- | --- |
| `CLASS_UNRESOLVED` | The allele class was not seen in the reads, so the worst plausible band is reported.<br>Also set, with `STR_ZYG=inconclusive` and `FILTER=LowSupport`, when no long read spans the longest allele and the read ends supporting it either lie in a repeat the pack does not count (telomere, satellite, or another microsatellite), or show too little of the pack's repeat before one to set the status. A breakpoint or chimeric reads can look like this |
| `SINGLE_READ_ALLELE` | An allele has only one or two spanning long reads beside a better-supported allele, or only haplotags show it, on fewer reads than the support floor (`long_min_allele_fraction`, 1% of the spanning reads). `STR_ZYG` is `inconclusive` and `FILTER` is `LowSupport` |
| `SECOND_ALLELE_SUSPECT` | Long reads: one allele is called, but other reads hint at a second. They span a clearly different length or end inside a clearly longer repeat. Either a real second allele could give this few reads at this depth (`long_second_allele.min_het_p`: 1 read of up to 10, 2 of up to 38, 5 of 60, 80 of 500; for a length only two to four units away 2 of up to 13), or haplotags place them alone on the other haplotype. The call stands. If the second allele would change `STR_ZYG`, then `STR_ZYG` is `inconclusive`, `FILTER` is `LowSupport`, and `GQ` is at most 3 |
| `SECOND_COPY_UNSEEN` | Long reads: the status needs both copies (`unaffected`, or a biallelic rule), but the reads may show only one. `STR_ZYG` is `inconclusive`. Either:<br>• There are too few reads (6 or fewer; `long_second_allele.max_one_copy_p`, 0.01) and neither haplotags nor flank SNVs show both copies.<br>• All reads, however many, are haplotagged to one haplotype |
| `HAPLOTYPE_MISSING` | Long reads: one allele is called, at least 80% of the reads carry `HP` tags, and almost all of those name one haplotype. The other may have at most 0 of 10 reads, 1 of 14, or 2 of 20 (`long_second_allele.missing_hap_max_p`). Points to allele dropout or a deletion. Advisory: no other field changes |
| `READS_WITHOUT_REPEAT` | Long reads: one allele is called, but two or more reads, and at least 20% (`long_second_allele.max_unread_share`) of the uniquely placed reads across the locus, show no readable repeat. It is deleted with its flank edges, or replaced or interrupted by other sequence. `GQ` is at most 9 (`FILTER` is `LowGQ`), and a `STR_ZYG` that needs both copies is `inconclusive` |
| `LOWER_BOUND_SIZE` | The longest allele is sized only from long-read ends inside the repeat. Its `REPCN` is a lower bound (the longest in-repeat tail seen) and the upper end of its `REPCI` is an extrapolation |
| `MOSAIC_<BAND>` | A mosaic allele (`INFO/MOSAIC_REPCN`) falls in that band, for example `MOSAIC_PATHOGENIC`. At premutation or worse, `STR_ZYG` is not `unaffected` |
| `LongGqHomLean` | Long-read `GQ` capped: one-sided reads one unit off |
| `LongGqSomaticSe` | Long-read `GQ` capped: the somatic median is imprecise |
| `LongGqMixedMotif` | Long-read `GQ` capped: an impure mixed-motif allele |
| `SizeUncertain` | A band-certain long-read call that passes on its bands but whose `GQ` is under the floor: either its size is uncertain even within `long_gq.size_tolerance_frac`, or the reads barely distinguish one allele from two of similar length (`long_gq.margin_phred_scale`). The clinical bands are reliable in both cases |
| `THIN_EVIDENCE` | Reads at the locus, but too few for a genotype (`FILTER=NotAssessable`) |
| `CAPTURE_POOL_EMPTY` | Capture locus covered, but without in-repeat pairs an expansion cannot be assessed (`FILTER=NotAssessable`) |
| `UNENCLOSABLE` | Short reads: no read encloses the locus and an allele is longer than a read can enclose, with no partial read through its counted repeat. Its exact size rests on partial reads and pairs, so `GQ` is capped under the floor (`pass_gq.unenclosable_max_gq`, 14) and `FILTER=LowGQ` |
| `THIN_PM1` | A het one unit apart whose minor allele has at most 3 enclosing fragments (`pass_gq.thin_pm1_max_minor_fragments`): `GQ` is capped at the floor |
| `LONGER_READS` | Amplicon or Cas9 short reads: at least 5% of the templates, and at least two, reach past the longest called allele without enclosing the repeat (`amplicon.longer_min_share`). They are too few or too inconsistent to call a longer allele. The cause may be a poorly amplified expansion or chimeric templates. `GQ` is capped at 14 (`LowGQ`) and `STR_ZYG` is not `unaffected` |
| `POOL_ONLY` | See `FILTER=PoolOnly` |
| `POOL_SHARED` | See `FILTER=PoolShared` |
| `PAR_UNRESOLVED` | See `FILTER=ParUnresolved` |
| `REFERENCE_MISMATCH` | See `FILTER=ReferenceMismatch` |
| `SATELLITE_FLANK` | See `FILTER=SatelliteFlank` |
| `EXPANSION_EVIDENCE` | Capture: a thin, inconclusive call is kept rather than made a no-call, because enough distinct molecules carry a pure repeat tract past the normal band (`sink_gate.pool_only.capture_min_expansion_molecules`) |
| `HEMIZYGOUS_SUSPECT` | Long reads, `--assay wgs`, autosomal pack locus: all reads show one allele at a depth that is unlikely for two copies (`INFO/HEMI_RATIO`, `INFO/HEMI_P`). Reported as one allele (`GT` `1`), not as homozygous. Suggests a heterozygous deletion of the locus |
| `PARALOG_UNRESOLVED` | Short reads at a locus whose pack names a paralog: every read of the short allele maps equally well to the paralog (MAPQ at most `paralog_tie.max_tied_mapq`). If the other allele is an expansion that no read encloses, the short allele is unresolved (`GT` `./1`) |
| `PARTIAL_CLASS_<CLASS>` | Advisory only: partial reads suggest a different class for an allele. The call itself (`GT`, `REPCN`, `REPCI`, `GQ`, `STR_BAND`, `STR_ZYG`) ignores them |

The parameter names in this table are keys of [`--model-params`](model-parameters.md).
