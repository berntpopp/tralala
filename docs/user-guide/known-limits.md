# Known limits

These are the known limits of the current release (v0.8.0), taken from its
[release notes](https://github.com/berntpopp/tralala/releases/tag/v0.8.0). Each one links to its issue where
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
- `GQ` is platform-calibrated for size uncertainty (`long_gq.hifi_size_gq`, default `[30, 11, 3, 1]` on HiFi;
  `long_gq.ont_size_gq`, default `[15, 11, 3, 1]` on ONT/CLR/Auto), capped for untagged diploid homozygotes by
  binomial allele-dropout Phred (`-10 log10(0.5^(n - 1))`, uncapped when both `HP=1` and `HP=2` have `>= 2` reads),
  capped for right-censored (`LOWER_BOUND_SIZE`) alleles (`22` with spanning support, `12` with `>= 3` censored reads
  and no spanners, `long_gq.ambiguous_gq` below), and lower where a het and a hom of nearly equal length explain the
  reads about equally well, so fewer one-unit hets `PASS`, right ones included. In simulated reads without haplotags or
  flank SNVs (8 motifs, 320 loci per cell),
  correct `PASS` calls went from 254 to 204 at 15x HiFi, 308 to 299 at 30x HiFi, 143 to 95 at 15x ONT and 221 to 192
  at 30x ONT; wrong `PASS` calls went from 28 to 16, 1 to 1, 55 to 29 and 42 to 28. Dinucleotide repeats lose most.
  With haplotags or two flank SNVs the loss is at most 10% at 15x. `long_gq.margin_phred_scale: 0` turns this off
  ([#44](https://github.com/berntpopp/tralala/issues/44)).
- A recessive status (for example `affected` at *FXN*) is `inconclusive` where the reads do not show both copies. In
  simulated 8x HiFi data, 7 of 25 homozygous *FXN* 300/300 samples lose `affected` this way; they have 2–6 reads.
- Four to six reads that all show a normal length are still `unaffected` with `PASS`, although 3–12% of hets look like
  that at this depth. Read the depth together with the status.
- At 10 reads or fewer, a single chimeric read past a pathogenic threshold makes a locus `inconclusive`
  (`SECOND_ALLELE_SUSPECT`).
- Two or more reads that break off beside a locus and go on in a foreign repeat of a motif its pack counts cannot be
  told from an expansion (for example an `AC` repeat beside *TYMS*).
- In long reads that break off beside a locus, an expansion longer than about 20 kb can be missed with `PASS` when the
  flank next to it is deleted. With ONT, an allele slightly over the bound that no read spans can also be missed.
- Two adjacent SNVs immediately outside a repeat can still shift one allele by a unit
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
- In amplicon and Cas9 data, an allele longer than the reads is only a lower bound. An expansion in about 2% of the
  reads can still be missed with `PASS`. Trim adapters first: with one that tralala does not know, a het can be
  missed or a size be off with `PASS`. `--assay auto` can take a single-end amplicon whose alleles differ much in
  length for WGS (*DM1* 5/34 is then called 34/34); pass `--assay amplicon`. An expansion whose mates
  end within a few bases of the short allele can be missed with `PASS` (*RAI1* 24/81 and *TCF4* 27/87 in
  simulations), and at 12% stutter or more a homozygote of a long unit can be called a one-unit het
  ([#38](https://github.com/berntpopp/tralala/issues/38)).
- Reads from a paralogous copy that map with low `MAPQ` can still make a second allele. A rule on `MAPQ` alone
  would also drop real alleles whose haplotype matches the paralog, so none is applied
  ([#111](https://github.com/berntpopp/tralala/issues/111)).
- At about 10x, a het expansion with only 1–3 reads spanning the normal allele can be called homozygous at one
  in-between length; these calls are filtered (`LowGQ;WideCI`) ([#110](https://github.com/berntpopp/tralala/issues/110)).

## Run-level limits

- Short-read `call` holds every locus's reads in memory at once and warns above 50,000 loci; sharding a
  short-read catalogue changes the sample-wide in-repeat pair pool. Long-read `call` streams large
  catalogues in a single pass (`<0.5 GB` RSS on ~1 million TRGT loci) and does not require sharding. See
  [large catalogues](catalogues-and-packs.md#large-catalogues).
- `--sex auto` falls back to `XX` on small panels; pass `--sex` there
  ([sex and karyotype](sex-inference.md)).
- chrX and chrY loci in the pseudoautosomal regions: pass the FASTA the reads were aligned to. Reads aligned to a
  reference with an unmasked chrY, called with one whose chrY copy is masked, lose the chrY copy's reads without a
  warning ([sex and karyotype](sex-inference.md)).
- Exome and capture data are not detected automatically; pass `--assay capture`
  ([short reads](short-reads.md#read-technology-assay-and-pcr)).
- Do not merge default VCFv4.2 single-sample `tralala` VCFs with `bcftools merge`. Symbolic `<STRn>` ALT IDs
  are record-local, so `bcftools merge` can silently merge different motif classes that share a copy count
  (such as pathogenic `AAGGG` and benign `AAAGG` at *RFC1*), and sample-level flags and diagnostics live
  in site `INFO`/`FILTER` fields rather than per-sample `FORMAT` keys. Use opt-in GA4GH VCFv4.5 output
  (`--vcf-format 4.5` or `--vcf-format ga4gh`) or `call --json` when combining per-sample outputs downstream.
