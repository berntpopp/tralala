# Sex and karyotype

The karyotype sets how many alleles each chrX and chrY locus gets (for example one on chrX for `XY`, none on
chrY for `XX`). Set it with `--sex`, or let `--sex auto` (the default) infer it.

## Values

`--sex` takes `auto`, `XX`, `XY`, `X0`, `XXY`, `XYY`, `XXX`, `female` (= `XX`) or `male` (= `XY`).

## Pseudoautosomal regions

A locus inside PAR1 or PAR2 of chrX has as many alleles as the sample has X and Y chromosomes together: two for
`XX` and `XY`, one for `X0`, three for `XXY`, `XYY` and `XXX`. The same locus on chrY gets none (a missing `GT`),
so that no copy is counted twice: call the chrX coordinates. Alignment references usually mask the chrY copy, and
all reads map to chrX. If yours does not, the reads are split between the two copies and the chrX call has less
depth.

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
