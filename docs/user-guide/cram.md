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

CRAM 3.0 and 3.1 are supported (including sparse/reference-free containers whose `.crai` alignment span is 0);
`samtools view -C` rewrites an older file. During locus harvesting, CRAM decoding filters slices and records
by target window before full record decode and resolves each slice's reference sequence by contig ID, keeping
multi-contig runs deterministic across BAM and CRAM inputs. A FASTA with other bases, or a damaged CRAM, stops
the run with an error. The FASTA must be uncompressed.

A container with alignment span 0 that also uses a codec only the fallback decoder handles stops the run; rewrite
such a file with `samtools view -C -T ref.fa -o new.cram old.cram` and index it.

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
