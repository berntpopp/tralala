# Known limits

These are the known limits of the current release (v0.6.18), taken from its
[release notes](https://github.com/berntpopp/tralala/releases/tag/v0.6.18). Each one links to its issue where
there is one. Check the release notes of the version you run; this page is updated with each release.

## Long reads

- At `(TA)12 T` before a poly-T run (chr1:188849976), ONT can call one allele two bases long, which gives a false
  het ([#98](https://github.com/berntpopp/tralala/issues/98)).
- On ONT at 15–20x, one-unit hets in dinucleotide repeats of 20–40 units are uncertain in both directions: about
  5–17% are called hom, and a similar share of homs are called het
  ([#106](https://github.com/berntpopp/tralala/issues/106)).
- On ONT, about 1% of repeats without a variant are still called non-reference (16 of 1,640 SNV-free HG002
  holdout loci) ([#95](https://github.com/berntpopp/tralala/issues/95)).
- Without haplotags, ONT one-unit hets at dinucleotide repeats at about 14x are found 1–2.5 points less often
  than with tags. The real-read slip kernels cover periods 2–4 in their trained length range; hets at period 5–6
  or at long alleles use the older length test ([#106](https://github.com/berntpopp/tralala/issues/106)).
- At *MUC1* and *CEL* on ONT, a wild-type sample is reported `inconclusive` (`LowDepth` or `HpNoise`), not
  `not_detected`, unless its reads rule out a het carrier. In simulated *MUC1* reads that is most samples at 15x with 1.5%
  base errors, few at 30x, and every sample at 4.5%. The setting is `mut_long.max_carrier_miss`
  ([#28](https://github.com/berntpopp/tralala/issues/28)).
- `GQ` is lower where a het and a hom of nearly equal length explain the reads about equally well. In simulated untagged
  reads, 24–44% of correct one-unit hets at 10 reads fall below `GQ` 10 for most motifs, 5–8% at 20 reads and 0–3% at
  30; ONT `AC` repeats lose more (88%, 41% and 17%). `long_gq.margin_phred_scale: 0` turns this off
  ([#44](https://github.com/berntpopp/tralala/issues/44)).
- At 10 reads or fewer, a single chimeric read past a pathogenic threshold makes a locus `inconclusive`
  (`SECOND_ALLELE_SUSPECT`).
- Two adjacent SNVs just outside a repeat can still shift one allele by a unit
  ([#105](https://github.com/berntpopp/tralala/issues/105)).
- Hets whose alleles have the same length and that have no flanking SNVs can still be called homozygous at the
  repeat edge on HiFi.

## Short reads

- A heterozygous SNV inside a repeat is called heterozygous only where its bases reach Q20; at lower base
  quality it is still genotyped homozygous ([#101](https://github.com/berntpopp/tralala/issues/101)).
- At polyalanine (GCN) loci, the two sequences of a same-length het can be wrong by 1–7 bp, and some same-length
  hets are still called homozygous ([#103](https://github.com/berntpopp/tralala/issues/103)).
- At catalogue loci whose span ends in a partial unit, a same-length allele can be phased the wrong way
  ([#102](https://github.com/berntpopp/tralala/issues/102)).
- Catalogue loci whose reference span ends in a partial repeat unit still have about 4× the length-error rate of
  whole-unit loci (0.88% vs 0.23% in HG002) ([#100](https://github.com/berntpopp/tralala/issues/100)).
- A homozygous VNTR frameshift with about one haplotype's worth of reads can be called heterozygous.
- On real HG002 Illumina at 30x, about 0.25% of repeats without a variant are still called non-reference, and
  0.08% pass with a length at least one unit off (21 of 25,491 SNV-free loci). A second allele
  with 1–2 reads at a locus with fewer than 10 enclosing reads (e.g. 2 of 8) still passes, because real hets show
  the same split. The other way round, 12 of 7,443 real hets (0.16%) with only 1–2 reads on one allele are now
  `LowSupport` instead of PASS
  ([#111](https://github.com/berntpopp/tralala/issues/111)).
- In amplicon and Cas9 data, an allele longer than the reads is only a lower bound. Homozygous alleles close to the read
  length, or with many templates cut into the adapter, can also get `LONGER_READS` and a low `GQ`
  ([#38](https://github.com/berntpopp/tralala/issues/38)).
- Reads from a paralogous copy that map with low `MAPQ` can still make a second allele. A rule on `MAPQ` alone
  would also drop real alleles whose haplotype matches the paralog, so none is applied
  ([#111](https://github.com/berntpopp/tralala/issues/111)).
- At about 10x, a het expansion with only 1–3 reads spanning the normal allele can be called homozygous at one
  in-between length; these calls are filtered (`LowGQ;WideCI`) ([#110](https://github.com/berntpopp/tralala/issues/110)).

## Run-level limits

- `call` holds every locus's reads in memory at once and warns above 50,000 loci. Sharding a catalogue changes
  the sample-wide in-repeat pair pool; see [large catalogues](catalogues-and-packs.md#large-catalogues).
- `--sex auto` falls back to `XX` on small panels; pass `--sex` there
  ([sex and karyotype](sex-inference.md)).
- chrX and chrY loci in the pseudoautosomal regions: pass the FASTA the reads were aligned to. Reads aligned to a
  reference with an unmasked chrY, called with one whose chrY copy is masked, lose the chrY copy's reads without a
  warning ([sex and karyotype](sex-inference.md)).
- Exome and capture data are not detected automatically; pass `--assay capture`
  ([short reads](short-reads.md#read-technology-assay-and-pcr)).
