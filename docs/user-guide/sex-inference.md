# Sex and karyotype

The karyotype sets how many alleles each chrX and chrY locus gets (for example one on chrX for `XY`, none on
chrY for `XX`). Set it with `--sex`, or let `--sex auto` (the default) infer it.

## Values

`--sex` takes `auto`, `XX`, `XY`, `X0`, `XXY`, `XYY`, `XXX`, `female` (= `XX`) or `male` (= `XY`).

## Pseudoautosomal regions

The X and Y chromosomes share these regions, so how a locus in PAR1 or PAR2 is called depends on whether the
reference holds the chrY copy too. `tralala` looks at the bases of the FASTA in use:

| chrY regions in the reference | chrX locus | chrY locus |
| --- | --- | --- |
| Masked with `N`, or no chrY | As many alleles as the sample has X and Y chromosomes together: two for `XX` and `XY`, one for `X0`, three for `XXY`, `XYY` and `XXX` | No alleles (a missing `GT`), so that no copy is counted twice |
| Present, or a chrY of no known assembly | The copies of the X chromosome only, with `FILTER=ParUnresolved` | The copies of the Y chromosome only, with `FILTER=ParUnresolved` |

**Use a reference with masked chrY regions** for these loci: `N` in PAR1 and PAR2 of chrY, as in the common
alignment sets of GRCh37 and GRCh38. Many plain downloads are not masked. There, the aligner puts a read on
whichever copy fits better, or on either, whatever chromosome it comes from. Both alleles of a male can lie on one
record, which has room for one, and an allele of a female can lie on chrY, where she has no copy. No call can tell,
so none passes, not even the chrY record without alleles of a female. `STR_ZYG` is `inconclusive` instead of `unaffected`, and `STR_FLAGS` has `PAR_UNRESOLVED`. Read the
chrX and the chrY record together. Mask the reference, align again and call the chrX coordinates to resolve it.

Pass the FASTA the reads were aligned to. With reads from an unmasked reference and a masked FASTA, the reads on chrY
are not seen, and `tralala` does not notice.

The regions are known for GRCh37, GRCh38 and T2T-CHM13v2.0, told apart by the length of the sex chromosome in the
reference. On any other reference, a locus there is treated as the rest of chrX or chrY. A locus across the
boundary of a region is not pseudoautosomal.

## How `--sex auto` works

1. **Index counts.** On whole-genome-like BAM input, it compares the reads per bp on chrX and chrY, from the BAM
   index, with those on the autosomes. This also tells `X0`, `XXY`, `XYY` and `XXX` apart.
2. **Locus depth.** Where the index counts do not look whole-genome (targeted panels, exomes, CRAM), it compares
   the median read depth over the called loci and their flanks on non-PAR chrX with that on autosomes. Below
   `max_xy_locus_depth_ratio` (0.75) is `XY`, else `XX`. `X0` reads as `XY` here. This needs at least 3 chrX
   and 10 autosomal loci with reads.
3. **Fallback.** If neither works, it uses `XX` and prints a note. So for small panels, pass `--sex`.

A `.crai` index has no per-contig read counts, so CRAM uses the locus-depth method only.

## Where the result is reported

- On stderr (with `--sex auto` only).
- In the VCF header as `##tralala_sex=<Value=XY,Source=auto|fallback|user>`.
- In `--json` as a top-level `"sex"` object: `value`, `source` (`auto`, `fallback` or `user`), `method`
  (`"index_counts"` or `"locus_depth"`, only for `auto`), `x_auto_ratio` and `y_auto_ratio`.

## Tuning

The thresholds live in the `"sex"` section of the model parameters (`SexInferenceParams`), for example:

```json
{"sex": {"max_autosome_density_ratio": 2.5}}
```

Pass it with `--model-params`. See [model parameters](../reference/model-parameters.md#sex-inference) for every
key and its default.
