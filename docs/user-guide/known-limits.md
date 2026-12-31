# Known limits

This page lists known limits of the current release (v0.10.0). Unless stated otherwise, error rates come from
the validation run in the linked issue and may predate this release. *Het* and *hom* mean heterozygous and
homozygous.

## Long reads

- At `(TA)12 T` before a poly-T run (chr1:188849976), ONT can call one allele two bases long, which gives a
  false het ([#98](https://github.com/berntpopp/tralala/issues/98)).
- On ONT at 15–20x, one-unit hets in dinucleotide repeats of 20–40 units are uncertain in both directions:
  about 5–17% are called hom, and a similar share of homs are called het
  ([#106](https://github.com/berntpopp/tralala/issues/106)).
- On ONT, about 1% of repeats without a variant are called non-reference (16 of 1,640 SNV-free HG002
  holdout loci) ([#95](https://github.com/berntpopp/tralala/issues/95)).
- On ONT at about 14x, recall of one-unit hets at dinucleotide repeats is 1–2.5 percentage points lower without
  haplotags than with them. The slip rates measured on real reads cover motifs of 2–4 bp up to a limited
  length. Longer motifs and alleles use a simpler length test ([#106](https://github.com/berntpopp/tralala/issues/106)).
- At *MUC1* and *CEL* on ONT, a sample without a mutation is `inconclusive` (`LowDepth` or `HpNoise`) unless
  its reads rule out a het carrier. In simulated *MUC1* reads with 1.5% base errors, this affects most samples
  at 15x and few at 30x. With 4.5% errors, it affects all. To tune it, set `mut_long.max_carrier_miss`
  ([#28](https://github.com/berntpopp/tralala/issues/28)).
- Some correct one-unit hets are filtered because a het and a hom explain the reads about equally well.
  Dinucleotide repeats lose most. In simulated reads without haplotags or flank SNVs, this check removed about
  20% of correct `PASS` calls on HiFi at 15x, 3% on HiFi at 30x, 34% on ONT at 15x, and 13% on ONT at 30x. It
  also cut wrong `PASS` calls in every group except HiFi at 30x. With haplotags or two flank SNVs, the loss is
  at most 10% at 15x. To turn it off, set `long_gq.margin_phred_scale: 0`. See
  [quality and filters](long-reads.md#quality-and-filters)
  ([#44](https://github.com/berntpopp/tralala/issues/44)).
- Any status that needs both copies (such as `unaffected`, or recessive `affected` at *FXN*) becomes
  `inconclusive` (`SECOND_COPY_UNSEEN`) with 6 or fewer untagged reads (without flank SNVs showing both copies)
  or when all reads are haplotagged to one haplotype. In simulated 8x HiFi data, this affected 7 of 25
  homozygous *FXN* 300/300 samples, each with 2–6 reads. Above 6 reads, check the depth if the reads are
  untagged.
- At 10 reads or fewer, a single chimeric read past a pathogenic threshold makes a locus `inconclusive`
  (`SECOND_ALLELE_SUSPECT`).
- If two or more reads break off beside a locus and continue in another repeat with a motif the pack counts,
  tralala cannot tell this from an expansion (for example an `AC` repeat beside *TYMS*).
- An expansion longer than about 20 kb can be missed with `PASS` if the flank next to it is deleted. On ONT, an
  allele just above 20 kb can also be missed if no read spans it.
- Two adjacent SNVs immediately outside a repeat can shift one allele by a unit
  ([#105](https://github.com/berntpopp/tralala/issues/105)).
- Hets whose alleles have the same length and that have no flanking SNVs can be called homozygous at the
  repeat edge on HiFi.
- Two alleles that differ by less than one repeat unit can be called homozygous, at one of the two lengths.
- `READS_WITHOUT_REPEAT` can also appear where no large change exists: in HG002 HiFi, 1 of the 6 flagged loci
  with a known truth.

## Short reads

- A heterozygous SNV inside a repeat is called heterozygous only where its bases reach Q20; at lower base
  quality it is genotyped homozygous ([#101](https://github.com/berntpopp/tralala/issues/101)).
- At polyalanine (GCN) loci, the two sequences of a same-length het can be wrong by 1–7 bp, and some
  same-length hets are called homozygous ([#103](https://github.com/berntpopp/tralala/issues/103)).
- At catalog loci whose span ends in a partial unit, a same-length allele can be phased the wrong way
  ([#102](https://github.com/berntpopp/tralala/issues/102)).
- Before v0.9.0, the length-error rate in HG002 was 0.88% at catalog loci whose reference span ends in a
  partial repeat unit, and 0.23% at whole-unit loci; v0.9.0 reduced partial-unit errors, and the post-fix rate
  has not been re-measured on the full genome ([#100](https://github.com/berntpopp/tralala/issues/100)).
- A homozygous VNTR frameshift with about one haplotype's worth of reads can be called heterozygous.
- On real HG002 Illumina at 30x, about 0.25% of repeats without a variant are called non-reference, and
  0.08% pass with a length at least one unit off (21 of 25,491 SNV-free loci). With fewer than 10 enclosing
  reads, a second allele with only 1–2 reads passes, because real hets can look the same. Conversely, 12
  of 7,443 real hets (0.16%) are filtered as `LowSupport` because one allele has only 1–2 reads
  ([#111](https://github.com/berntpopp/tralala/issues/111)).
- In amplicon and Cas9 data ([#38](https://github.com/berntpopp/tralala/issues/38)):
  - An allele longer than the reads is only a lower bound.
  - An expansion can be missed with `PASS` if it is in only about 2% of the reads, or if its mates end within
    a few bases of the short allele (*RAI1* 24/81 and *TCF4* 27/87 in simulations).
  - An unknown adapter can hide a het or shift a size with `PASS`. Trim adapters first.
  - `--assay auto` can take a single-end amplicon for WGS if its alleles differ much in length (*DM1* 5/34 is
    then called 34/34). Pass `--assay amplicon`.
  - At 12% stutter or more, a homozygote with a long repeat unit can be called a one-unit het.
- Reads from a paralog with low mapping quality (`MAPQ`) can create a false second allele. tralala does not
  filter on `MAPQ` alone, because that would also remove real alleles
  ([#111](https://github.com/berntpopp/tralala/issues/111)).
- At about 10x, a het expansion with only 1–3 reads spanning the normal allele can be called homozygous at one
  in-between length; these calls are filtered (`LowGQ;WideCI`)
  ([#110](https://github.com/berntpopp/tralala/issues/110)).

## Run-level limits

- Splitting a short-read catalog into separate runs can change results, because in-repeat pairs are pooled
  across all loci in a run. Run the whole catalog in one `call`
  ([large catalogs](catalogues-and-packs.md#large-catalogs)).
- `--sex auto` falls back to `XX` on small panels; pass `--sex` there
  ([sex and karyotype](sex-inference.md)).
- In the pseudoautosomal regions, reads on chrY are ignored without a warning if they were aligned to an
  unmasked reference but your FASTA is masked. Pass the FASTA used for alignment
  ([sex and karyotype](sex-inference.md#pseudoautosomal-regions)).
- Exome and capture data are not detected automatically; pass `--assay capture`
  ([short reads](short-reads.md#read-technology-assay-and-pcr)).
- **Do not combine default VCFv4.2 files with `bcftools merge`.** It can silently merge different motif
  classes with the same copy count, such as pathogenic `AAGGG` and benign `AAAGG` at *RFC1*, and it mixes
  sample-level flags and statuses stored in `INFO` and `FILTER`. To merge a cohort with `bcftools`:
  - Call every sample with `--vcf-format 4.5`, which keeps per-sample annotations in `FORMAT`
    ([VCF formats](vcf-formats.md#gt-and-format)).
  - Run **`bcftools merge -m id`**. The `-m id` option keeps `<VNTRMUT>` records separate from the `<CNV:TR>`
    records at the same `POS`.
  - Do not compare alleles by `ALT` or `GT` after the merge, because `bcftools merge` collapses the symbolic
    `<CNV:TR>` alleles of different samples. Read the per-sample `FORMAT` fields `AL`, `REPCN`, `REPCI`,
    `CLASS`, `STR_BAND`, `STR_ZYG`, `STR_FLAGS`, `FT`, and `VMUT_*`, or combine the `call --json` files.
