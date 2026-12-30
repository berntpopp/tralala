# Catalogs and locus packs

`call` needs a list of loci. Give it locus packs (`-p`), an external catalog (`-c`), or both. With neither, it
uses the [default packs](#using-packs).

## Locus packs

A locus pack is one JSON file (schema `tralala-locus-pack/1`) per clinical locus. The repository ships 78 of
them in [`packs/`](../../packs/), one folder per locus (`packs/<locus_id>/pack.json`, for example
`packs/HD_HTT/pack.json`). A pack holds:

- **Coordinates per build** (`builds`): `hg38` and `t2t` for all packs, `hg19` for all but one.
- **The repeat structure** (`segments`): repeat, fixed, choice, array, and reference segments, so compound loci
  such as *HTT* `(CAG)n CAACAG CCGCCA (CCG)n` are counted the clinical way.
- **Allele classes** (`allele_classes`): alternative structures such as a lost interruption, a pathogenic motif
  switch, or a deleted spacer. Each allele is matched to its best class; `INFO/CLASS` names it.
- **Clinical bands** (`ranges.bands`) and the inheritance rule (`ranges.zygosity_rule`: `monoallelic` or
  `biallelic`). Band labels used by the shipped packs: `normal`, `intermediate`, `premutation`,
  `reduced_penetrance`, `risk`, `uncertain`, `pathogenic`, and `contraction_pathogenic`.
- **Intra-unit variants** (`variants`, `variant_rules`) for coding VNTRs. `ADTKD_MUC1` and `MODY8_CEL` have them.
- **Paralogs** (`paralogs`), when another place in the genome has a near copy of the locus.
- **License and attribution.** Pack data is CC BY 4.0 and partly derived from STRchive; see
  [`LICENSE-DATA`](../../LICENSE-DATA). The JSON provenance names each pack used with its SHA-256.

The packs and their [JSON Schema](../../schemas/locus-pack.schema.json) are exact copies from the upstream pack
repository. [`packs/SOURCE`](../../packs/SOURCE) names the commit.

### Using packs

```bash
tralala call -r sample.bam -f ref.fa -p packs/ -b hg38 -o out.vcf
```

- `-p` takes one pack file or a directory. In a directory, a pack without coordinates on the chosen build is
  skipped with a note.
- `-b` picks the build key: `hg38` (default), `hg19`, or `t2t`. It must be the build of the reference and the
  reads.
- **Default packs.** If you pass no locus source, `call`, `validate-catalog`, `sinks`, and `report` use
  `$TRALALA_PACKS`. If that is unset or empty, they use `../share/tralala/packs` relative to the directory of
  the `tralala` binary, if it exists. Any explicit source (`-p`, `-c`, or `--all-motifs-up-to` in `sinks`)
  turns this off, so packs are never mixed in silently. The JSON records the pack paths (`provenance.inputs`)
  and digests (`provenance.packs_sha256`). The [container image](installation.md#container-image-ghcr) sets
  `TRALALA_PACKS` for you.

### The genome build

With the wrong build, pack coordinates point at unrelated sequence: an expansion is missed and the locus looks
normal. `call` and `validate-catalog -f` therefore stop and name the build to pass when:

- the length of chromosome 1 matches another known build (hg38, hg19, or T2T-CHM13);
- chromosome 1 matches no known build, and more than half of the pack loci lack their repeat in the reference;
- chromosome 1 matches the chosen build, but none of the pack loci that can be checked (at least three) has its
  repeat.

If only some loci lack their repeat, the run continues with a warning. **Do not rely on calls at those loci.**
They get `FILTER=ReferenceMismatch`, `STR_FLAGS=REFERENCE_MISMATCH`, and the status `inconclusive`. They are
also listed in the VCF header (`##tralala_reference_mismatch`), the JSON (`provenance.reference_mismatch`), and
the review page.

Not checked:

- loci whose pack patches the reference or takes sequence from it;
- runs with only a catalog (`-c`), because its coordinates carry no build.

The check treats `GRCh38` as `hg38`, and `GRCh37`, `b37`, and `hs37d5` as `hg19`. For `-b`, still use the key
in the packs.

Loci on contigs that the alignment header does not have get no reads. A note on stderr counts them.

A pack is refused, with its ID and the field, when it has:

- an unknown key (descriptive keys of the schema, such as `diseases`, `provenance`, or a band's `phenotype`,
  are accepted and not read);
- a band label or `zygosity_rule` other than those above, or a class label other than `benign`, `pathogenic`,
  `uncertain`, and `risk`;
- overlapping, inverted, or unordered bands (a gap between bands is allowed; a count in it is `uncertain`);
- a counted segment or rule segment that does not exist, or a segment or class ID used twice;
- a `chrom_class` that contradicts its contig.

### What pack loci add to the output

Pack loci carry the clinical annotation in every output:

| Output | Fields |
| --- | --- |
| VCF | `INFO/STR_BAND` (band per allele, in `CLASS` order), `INFO/STR_ZYG` (status), `INFO/STR_FLAGS`, and `FILTER=LowSupport`. With `--vcf-format 4.5`, the three `STR_*` fields are in `FORMAT` |
| JSON | per locus `filter`, `pack_gene`, `str_band` (one band or `null` per allele), `str_zyg`, `str_flags`, and `low_support` |
| TSV | the last three columns `str_band`, `str_zyg`, and `str_flags` |

`STR_ZYG` is one of `affected`, `at_risk` (the rule is met only with reduced-penetrance or risk alleles),
`carrier`, `unaffected`, or `inconclusive`. For catalog loci `str_band` and `str_zyg` are `.` in the TSV.

Loci with `variants` or `variant_rules` also get a `<VNTRMUT>` record; see
[output fields](../reference/output-fields.md#the-vntrmut-record).

## External catalogs

`-c` reads a catalog in one of these formats. `--catalog-format` picks it; the default `auto` detects it:

| `--catalog-format` | File | Auto detection |
| --- | --- | --- |
| `pack` | A single `tralala-locus-pack/1` JSON | JSON object containing `tralala-locus-pack` |
| `eh` (or `expansionhunter`) | ExpansionHunter-style variant catalog JSON: IUPAC motifs such as `(GCN)*`, multi-region compound loci, `OfftargetRegions` | Other JSON (starts with `[` or `{`, or ends in `.json`) |
| `trgt` | TRGT-style BED with `ID=...;MOTIFS=...;STRUC=...` in column 4 | First data line has `ID=` and `MOTIFS=` |
| `bed` | Plain BED with 3 to 6 columns | Anything else |

Plain BED columns are `chrom`, `start0`, `end`, then optionally a name, motif(s) or a structure such as
`(CAG)n`, and a strand (`+`, `-`, or `.`) in column 6. Without a name, the locus ID is
`<chrom>_<start0>_<end>`. Locus IDs must be unique.

Many gene symbols are also IUPAC motifs (*HTT*, *AR*, *DMD*, *CAT*), so columns 4 and 5 are read by this rule:

| Column 4 | Column 5 | Read as |
| --- | --- | --- |
| Any name | A structure such as `(GCN)n` | Name, structure |
| Any name, also one like `CAT` | A motif list of `A`, `C`, `G`, `T` only | Name, motif: `HTT CAG`, `CAT CAG` |
| A name with other letters | An IUPAC motif list | Name, motif: `PHOX2B GCN` |
| A motif list of `A`, `C`, `G`, `T` only | A name with any letter other than `A`, `C`, `G`, `T`, `N` | Motif, name: `CAG HTT`, `GAA FXN` |
| A motif list of `A`, `C`, `G`, `T` only | `A`, `C`, `G`, `T` and at least one `N`, such as `TTN` or `GCN` | Error: either column could be the motif. Write the motif as a structure in column 5 |

A comma makes column 5 a motif list, never a name.

**Watch out:** if both columns hold only `A`, `C`, `G`, and `T`, column 5 is read as the motif, without a
warning. `CAG CAT` becomes a `CAT` repeat named `CAG`. To be safe, put the name first and write the motif as a
structure: `CAT (CAG)n`.

**Strand.** Always write motifs as they read on the reference `+` strand. The strand column does not change
them. If the reference holds the reverse complement of your motif, `call` and `validate-catalog -f` warn and
name the motif to use.

Catalog loci get repeat calls but no clinical bands. A multi-motif catalog line without a matching pack is
counted over all its motifs and flagged `INFO/SUMMED_MOTIFS`.

### Packs and a catalog together

```bash
tralala call -r sample.bam -f ref.fa -p packs/ -c genome_catalog.bed -o out.vcf
```

A pack replaces every catalog line for the same locus: the same ID, or a line that overlaps the pack's repeat
on the same contig. Two packs that overlap each other are an error.

### Contig names

Human contig aliases (`chr1..22,X,Y,M/MT`, `1..22,X,Y,MT`, `NC_000001..24`) are matched automatically across
the catalog, the FASTA, and the BAM header.

## Checking a catalog

```bash
tralala validate-catalog -p packs/ -b hg38
tralala validate-catalog -c catalog.bed -o loci.tsv
```

This loads the loci the same way `call` does and writes one row per locus: `locus_id`, `chrom`, `start0`,
`end`, `branches`, `variants`, `motifs`, and `struc`. Add `-f ref.fa` to check the loci against the reference.

## Large catalogs

Run the whole catalog in one `call`; there is no need to split it. Memory use differs between long and short reads:

| Reads | How `call` reads the catalog | Peak memory (RSS) |
| --- | --- | --- |
| Long | One pass | Under 0.5 GB for about 1 million TRGT loci |
| Short | Two passes: the first estimates the run-wide parameters, the second genotypes the loci in batches | 1.31 GB for 50,000 loci (HG002 Illumina WGS, 16 threads) |

**Splitting a short-read catalog, for example by chromosome, can change the results.** In-repeat pairs are
pooled across all loci in a run, so a pair that belongs to a locus in another part is not assigned to it.
