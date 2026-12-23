# CRAM input

## Native CRAM

Indexed CRAM (`.cram` with `.crai`) is read natively when tralala is built with the optional `cram` feature:

```bash
cargo build --release --features tralala-cli/cram
```

Records are decoded against the `-f` reference, so `-f` must be the reference the CRAM was written with:

```bash
tralala call -r sample.cram -f ref.fa -c catalog.bed --sex XY -o out.vcf
```

CRAM 3.0 and 3.1 are supported; `samtools view -C` rewrites an older file. A FASTA with other bases, and a damaged
CRAM, stop the run with an error. The FASTA must be uncompressed.

A run also stops when the containers of a CRAM give no reference extent, as samtools 1.22.1 can write them with
`embed_ref=2` and `-T`. Rewrite such a file with `samtools view -C -T ref.fa -o new.cram old.cram` and index it.

See [installation](installation.md) for build details.

## Without the feature

A binary built without `cram` rejects a `.cram` input with a hint. The stop-gap is to stream the CRAM as BAM
over stdin:

```bash
samtools view -u -T ref.fa sample.cram | tralala call -r - -f ref.fa -p packs/ -o out.vcf
```

Streamed input is unindexed, so the bundled sink tracts are not fetched (see
[short reads](short-reads.md#in-repeat-pairs-parked-elsewhere-sink-tracts)).

## Sex inference on CRAM

A `.crai` index has no per-contig read counts, so `--sex auto` on CRAM uses only the locus-depth method. That
method needs enough chrX and autosomal loci; for small panels pass `--sex`. See
[sex and karyotype](sex-inference.md).
