# Sex and karyotype

The karyotype sets how many alleles each chrX and chrY locus gets (for example one on chrX for `XY`, none on
chrY for `XX`). Set it with `--sex`, or let `--sex auto` (the default) infer it.

## Values

`--sex` takes `auto`, `XX`, `XY`, `X0`, `XXY`, `XYY`, `XXX`, `female` (= `XX`), or `male` (= `XY`).

## Pseudoautosomal regions

The X and Y chromosomes share two pseudoautosomal regions, PAR1 and PAR2. Calls there depend on whether the
chrY copy is masked in your FASTA:

| chrY regions in the reference | chrX locus | chrY locus |
| --- | --- | --- |
| Masked with `N`, or no chrY | As many alleles as the sample has X and Y chromosomes together: two for `XX` and `XY`, one for `X0`, three for `XXY`, `XYY`, and `XXX` | No alleles (a missing `GT`), so that no copy is counted twice |
| Present, or a chrY of no known assembly | The copies of the X chromosome only, with `FILTER=ParUnresolved` | The copies of the Y chromosome only, with `FILTER=ParUnresolved` |

**For these loci, use a reference with PAR1 and PAR2 of chrY masked with `N`.** The common GRCh37 and GRCh38
alignment sets are masked; many plain downloads are not.

Without masking, the aligner can put a read on either copy, whichever chromosome it came from. Both alleles of
an `XY` sample can land on one record, and reads of an `XX` sample can land on chrY. No call there passes:
`STR_FLAGS` has `PAR_UNRESOLVED`, and `STR_ZYG` is `inconclusive` instead of `unaffected`.

To resolve it, mask the reference, realign, and call the chrX coordinates. Until then, read the chrX and chrY
records together.

**Always pass the FASTA the reads were aligned to.** If the reads were aligned to an unmasked reference but
your FASTA is masked, reads on chrY are ignored without a warning.

tralala knows these regions for GRCh37, GRCh38, and T2T-CHM13v2.0, which it recognizes by chromosome length. On
other references, and for loci that cross a region boundary, it applies the normal chrX and chrY rules.

## How `--sex auto` works

1. **Index counts.** For whole-genome BAMs, it compares read density on chrX and chrY with the autosomes,
   using the BAM index. This can also detect `X0`, `XXY`, `XYY`, and `XXX`.
2. **Locus depth.** For panels, exomes, and CRAM, it compares median depth at chrX loci outside the
   pseudoautosomal regions with autosomal loci. A ratio below 0.75 (`max_xy_locus_depth_ratio`) means `XY`,
   otherwise `XX`. `X0` is reported as `XY`. This needs reads at 3 or more chrX loci and 10 or more autosomal
   loci.
3. **Fallback.** If neither works, it uses `XX` and prints a note. **For small panels, pass `--sex`.**

A `.crai` index has no per-contig read counts, so CRAM uses the locus-depth method only.

## Where the result is reported

- On stderr (with `--sex auto` only).
- In the VCF header as `##tralala_sex=<Value=XY,Source=auto|fallback|user>`.
- In `--json` as a top-level `"sex"` object: `value`, `source` (`auto`, `fallback`, or `user`), `method`
  (`"index_counts"` or `"locus_depth"`, only for `auto`), `x_auto_ratio`, and `y_auto_ratio`.

## Tuning

The thresholds live in the `"sex"` section of the model parameters (`SexInferenceParams`), for example:

```json
{"sex": {"max_autosome_density_ratio": 2.5}}
```

Pass it with `--model-params`. See [model parameters](../reference/model-parameters.md#sex-inference) for every
key and its default.
