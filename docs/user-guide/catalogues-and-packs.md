# Catalogues and locus packs

`call` needs a list of loci. Give it locus packs (`-p`), an external catalogue (`-c`), or both. When both
`-p` and `-c` are omitted, `call` falls back to `$TRALALA_PACKS` if that environment variable is set.

## Locus packs

A locus pack is one JSON file (schema `tralala-locus-pack/1`) per clinical locus. The repository ships 78 of
them in [`packs/`](../../packs/), one folder per locus (`packs/<locus_id>/pack.json`, for example
`packs/HD_HTT/pack.json`). A pack holds:

- **Coordinates per build** (`builds`): `hg38` and `t2t` for all packs, `hg19` for all but one.
- **The repeat structure** (`segments`): repeat, fixed, choice, array and reference segments, so compound loci
  such as *HTT* `(CAG)n CAACAG CCGCCA (CCG)n` are counted the clinical way.
- **Allele classes** (`allele_classes`): alternative structures such as a lost interruption, a pathogenic
  motif switch or a deleted spacer. Each allele is matched to its best class; `INFO/CLASS` names it.
- **Clinical bands** (`ranges.bands`) and the inheritance rule (`ranges.zygosity_rule`: `monoallelic` or
  `biallelic`). Band labels used by the shipped packs: `normal`, `intermediate`, `premutation`,
  `reduced_penetrance`, `risk`, `uncertain`, `pathogenic` and `contraction_pathogenic`.
- **Intra-unit variants** (`variants`, `variant_rules`) for coding VNTRs. `ADTKD_MUC1` and `MODY8_CEL` have them.
- **Paralogs** (`paralogs`), when another place in the genome has a near copy of the locus.
- **Licence and attribution.** Pack data is CC BY 4.0 and partly derived from STRchive; see
  [`LICENSE-DATA`](../../LICENSE-DATA). The JSON provenance names each pack used with its SHA-256.

The packs and their JSON Schema ([`schemas/locus-pack.schema.json`](../../schemas/locus-pack.schema.json))
are a byte-identical copy of the upstream pack repository, pinned to the commit in
[`packs/SOURCE`](../../packs/SOURCE) and checked against [`packs/SHA256SUMS`](../../packs/SHA256SUMS) by
`scripts/sync-packs.sh --check`.

### Using packs

```bash
tralala call -r sample.bam -f ref.fa -p packs/ -b hg38 -o out.vcf
```

- `-p` takes one pack file or a directory. In a directory, a pack without coordinates on the chosen build is
  skipped with a note.
- `-b` picks the build key: `hg38` (default), `hg19` or `t2t`. It must be the build of the reference and the
  reads.
- **Guarded `$TRALALA_PACKS` fallback.** If `TRALALA_PACKS` is set to a non-empty path, `call`,
  `validate-catalog`, `sinks`, and `report` use it when `-p` is omitted and no alternative locus source
  (`-c`, or `--all-motifs-up-to` in `sinks`) is passed. Passing `-p` or `-c` explicitly disables the
  environment fallback so an explicit catalogue run is never silently mixed with packs. The resolved pack
  paths and SHA-256 digests are logged in the JSON provenance (`provenance.inputs` and
  `provenance.packs_sha256`). The [GHCR container image](installation.md#container-image-ghcr) sets
  `TRALALA_PACKS=/usr/local/share/tralala/packs` by default.

### The genome build

A pack has coordinates per build. Read on another build they point at unrelated sequence, where an expansion is
missed and the locus looks normal. `call` and `validate-catalog -f` therefore stop, naming the build to pass:

- when the length of chromosome 1 in the reference index or the alignment header is that of another known build
  (hg38, hg19, T2T-CHM13);
- when there is no such chromosome 1 and more than half of the pack loci do not hold their repeat in the
  reference;
- when chromosome 1 confirms the build, at least three pack loci can be checked, and none of them holds its
  repeat.

If only some loci lack their repeat, the run goes on with a warning. Their records get
`FILTER=ReferenceMismatch` and `STR_FLAGS=REFERENCE_MISMATCH`, and their clinical status is `inconclusive`: do not
rely on calls there. The loci are also named in the VCF header (`##tralala_reference_mismatch`), in the JSON
(`provenance.reference_mismatch`) and on the review page. Loci whose pack patches the
reference, or takes sequence from it, are not checked this way. `hg38` also matches `GRCh38`, and `hg19`
`GRCh37`, `b37` and `hs37d5`, in this check; the key must still be the one the packs use. A run with only a
catalogue (`-c`) is not checked: its coordinates carry no build.

Loci on contigs that the alignment header does not have get no reads. A note on stderr counts them.

A pack is refused, with its ID and the field, when it has:

- an unknown key (descriptive keys of the schema, such as `diseases`, `provenance` or a band's `phenotype`, are
  accepted and not read);
- a band label or `zygosity_rule` other than those above, or a class label other than `benign`, `pathogenic`,
  `uncertain` and `risk`;
- overlapping, inverted or unordered bands (a gap between bands is allowed; a count in it is `uncertain`);
- a counted segment or rule segment that does not exist, or a segment or class ID used twice;
- a `chrom_class` that contradicts its contig.

### What pack loci add to the output

Pack loci carry the clinical annotation in every output:

| Output | Fields |
| --- | --- |
| VCF | `INFO/STR_BAND` (band per allele, in `CLASS` order), `INFO/STR_ZYG` (status), `INFO/STR_FLAGS`, and `FILTER=LowSupport` |
| JSON | per locus `filter`, `pack_gene`, `str_band` (one band or `null` per allele), `str_zyg`, `str_flags` and `low_support` |
| TSV | the last three columns `str_band`, `str_zyg` and `str_flags` |

`STR_ZYG` is one of `affected`, `at_risk` (the rule is met only with reduced-penetrance or risk alleles),
`carrier`, `unaffected` or `inconclusive`. For catalogue loci `str_band` and `str_zyg` are `.` in the TSV.

Loci with `variants` or `variant_rules` also get a `<VNTRMUT>` record; see
[output fields](../reference/output-fields.md#the-vntrmut-record).

## External catalogues

`-c` reads a catalogue in one of these formats. `--catalog-format` picks it; the default `auto` detects it:

| `--catalog-format` | File | Auto detection |
| --- | --- | --- |
| `pack` | A single `tralala-locus-pack/1` JSON | JSON object containing `tralala-locus-pack` |
| `eh` (or `expansionhunter`) | ExpansionHunter-style variant catalogue JSON: IUPAC motifs such as `(GCN)*`, multi-region compound loci, `OfftargetRegions` | Other JSON (starts with `[` or `{`, or ends in `.json`) |
| `trgt` | TRGT-style BED with `ID=...;MOTIFS=...;STRUC=...` in column 4 | First data line has `ID=` and `MOTIFS=` |
| `bed` | Plain BED with 3 to 6 columns | Anything else |

Plain BED columns are `chrom`, `start0`, `end`, then optionally a name, motif(s) or a structure such as
`(CAG)n`, and a strand (`+`, `-` or `.`) in column 6. Without a name, the locus ID is
`<chrom>_<start0>_<end>`. Locus IDs must be unique.

Many gene symbols are also IUPAC motifs (*HTT*, *AR*, *DMD*, *CAT*), so columns 4 and 5 are read by this rule:

| Column 4 | Column 5 | Read as |
| --- | --- | --- |
| Any name | A structure such as `(GCN)n` | Name, structure |
| Any name, also one like `CAT` | A motif list of `A`, `C`, `G`, `T` only | Name, motif: `HTT CAG`, `CAT CAG` |
| A name with other letters | An IUPAC motif list | Name, motif: `PHOX2B GCN` |
| A motif list of `A`, `C`, `G`, `T` only | A name, whether or not its letters are IUPAC codes | Motif, name: `CAG HTT`, `GAA FXN` |
| A motif list of `A`, `C`, `G`, `T` only | Only `A`, `C`, `G`, `T` and `N`, such as `TTN` or `GCN` | An error: either column could be the motif. Write the motif as a structure in column 5 |

A comma makes column 5 a motif list, never a name.

When both columns hold only `A`, `C`, `G` and `T`, column 5 is the motif and there is no message. In a file with the
motif first, a gene such as *CAT* or *GAA* is then taken for the motif: `CAG CAT` is a `CAT` repeat named `CAG`. The
line does not tell which was meant. Write the name first, or the motif as a structure in column 5: `CAT (CAG)n`.

**Strand.** Motifs are the bases of the reference's `+` strand, in every catalogue format. The strand column does
not change them: some catalogues write the motif of the gene's strand on a `-` line, others that of the
reference. When the reference repeat reads the reverse complement of a catalogue motif, `call` and
`validate-catalog -f` warn and name the motif to write.

Catalogue loci get repeat calls but no clinical bands. A multi-motif catalogue line without a matching pack is
counted over all its motifs and flagged `INFO/SUMMED_MOTIFS`.

### Packs and a catalogue together

```bash
tralala call -r sample.bam -f ref.fa -p packs/ -c genome_catalog.bed -o out.vcf
```

A pack replaces every catalogue line for the same locus: the same ID, or a line that overlaps the pack's repeat
on the same contig. Two packs that overlap each other are an error.

### Contig names

Human contig aliases (`chr1..22,X,Y,M/MT`, `1..22,X,Y,MT`, `NC_000001..24`) are matched automatically across
the catalogue, the FASTA and the BAM header.

## Checking a catalogue

```bash
tralala validate-catalog -p packs/ -b hg38
tralala validate-catalog -c catalog.bed -o loci.tsv
```

This loads the loci the same way `call` does and writes one row per locus: `locus_id`, `chrom`, `start0`,
`end`, `branches`, `variants`, `motifs` and `struc`. Add `-f ref.fa` to check the loci against the reference.

## Large catalogues

Memory scaling differs between short reads and long reads:

- **Long reads (1-pass streaming).** Long-read `call` streams large catalogues in a single pass with
  bounded memory (`<0.5 GB` RSS on ~1 million TRGT loci), so genome-wide long-read catalogues do not need
  to be sharded.
- **Short reads (in-memory harvest).** Short-read `call` holds every locus's reads in memory at once and
  warns above 50,000 loci. Shard large short-read catalogues (for example by chromosome) and run one `call`
  per shard. Sharding is not output-neutral on short reads: the sample-wide pool of pure in-repeat pairs
  and its capture efficiency `eta` are computed per shard, so pure in-repeat pairs parked on a locus in
  another shard are not attributed across shards. Genome-wide short-read batching is tracked in issue
  [#11](https://github.com/berntpopp/tralala/issues/11).
