# Known limits

These are the known limits of the current release (v0.6.15), taken from its
[release notes](https://github.com/berntpopp/tralala/releases/tag/v0.6.15). Each one links to its issue where
there is one. Check the release notes of the version you run; this page is updated with each release.

## Long reads

- At `(TA)12 T` before a poly-T run (chr1:188849976), ONT can call one allele two bases long, which gives a false
  het ([#98](https://github.com/berntpopp/tralala/issues/98)).
- On ONT at 15–20x, one-unit hets in dinucleotide repeats of 20–40 units are uncertain in both directions: about
  5–17% are called hom, and a similar share of homs are called het
  ([#66](https://github.com/berntpopp/tralala/issues/66)).
- On ONT, about 1% of repeats without a variant are still called non-reference (16 of 1,640 SNV-free HG002
  holdout loci) ([#95](https://github.com/berntpopp/tralala/issues/95)).
- Without haplotags, ONT one-unit hets at dinucleotide repeats at about 14x are found 1–2.5 points less often
  than with tags. The real-read slip kernels cover periods 2–4 in their trained length range; hets at period 5–6
  or at long alleles use the older length test ([#106](https://github.com/berntpopp/tralala/issues/106)).
- At *MUC1* on unphased ONT at about 15x, a wild-type sample can be reported as allele dropout (inconclusive)
  instead of not detected; with no reads at all from the mutant copy it is still reported not detected
  ([#108](https://github.com/berntpopp/tralala/issues/108)).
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

## Run-level limits

- `call` holds every locus's reads in memory at once and warns above 50,000 loci. Sharding a catalogue changes
  the sample-wide in-repeat pair pool; see [large catalogues](catalogues-and-packs.md#large-catalogues).
- `--sex auto` falls back to `XX` on small panels; pass `--sex` there
  ([sex and karyotype](sex-inference.md)).
- Exome and capture data are not detected automatically; pass `--assay capture`
  ([short reads](short-reads.md#read-technology-assay-and-pcr)).
