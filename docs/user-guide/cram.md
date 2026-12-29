# CRAM input

## Native CRAM

Indexed CRAM (`.cram` with `.crai`) is read natively when tralala is built with the optional `cram` feature
(enabled in every prebuilt release archive and in the GHCR container image):

```bash
cargo build --release --features tralala-cli/cram
```

Records are decoded against the `-f` reference, so `-f` must be the reference the CRAM was written with:

```bash
tralala call -r sample.cram -f ref.fa -c catalog.bed --sex XY -o out.vcf
```

CRAM 3.0 and 3.1 are supported; rewrite older files with `samtools view -C`. The FASTA must be uncompressed. A
FASTA with different bases, or a damaged CRAM, stops the run with an error.

A few CRAM files with unusual containers (alignment span 0 and a rare codec) also stop the run. Rewrite and
index them:

```bash
samtools view -C -T ref.fa -o new.cram old.cram
samtools index new.cram
```

See [installation](installation.md) for build details.

## Without the feature

A binary built without `cram` rejects `.cram` files. Stream the CRAM as BAM instead:

```bash
samtools view -u -T ref.fa sample.cram | tralala call -r - -f ref.fa -p packs/ -o out.vcf
```

Streamed input is unindexed, so the bundled sink tracts are not fetched (see
[short reads](short-reads.md#in-repeat-pairs-parked-elsewhere-sink-tracts)).

## Sex inference on CRAM

A `.crai` index has no per-contig read counts, so `--sex auto` on CRAM uses only the locus-depth method. That
method needs enough chrX and autosomal loci; for small panels pass `--sex`. See
[sex and karyotype](sex-inference.md).
