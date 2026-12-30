# Adding a locus pack

How to add a locus pack: get it from upstream, vendor it, and validate it.

## What a pack is

A locus pack is one directory under `packs/` with a `pack.json` in the `tralala-locus-pack/1` schema, for
example `packs/HD_HTT/pack.json`. It describes one clinical repeat locus:

- `id`, `version`, `schema`, and the coordinates per genome build under `builds` (hg38, hg19, T2T).
- `segments` and `units`: the repeat structure, including fixed interruptions.
- `allele_classes`: alternative structures (for example a lost interruption), each with a clinical `label` and
  a prior `weight`.
- `ranges`: the clinical length bands (such as normal, intermediate, and pathogenic), the counted segments, and
  how units are counted (`count_convention`). Loci defined by a motif change or frameshift have no length
  bands.
- Optional intra-unit `variants` or `variant_rules` for VNTR frameshifts, and `paralogs`.
- `licence`, `attribution`, and `provenance`: stored only in the pack file. The JSON `provenance` records the
  pack's path and SHA-256, not these fields.

Packs are data, not code. They are licensed under CC BY 4.0 (see `LICENSE-DATA`).

## Where packs come from

`packs/` and [`schemas/locus-pack.schema.json`](../../schemas/locus-pack.schema.json) are exact copies from an
upstream repository; `packs/SOURCE` names it and the commit. Do not edit them by hand: the gate fails if they
no longer match `packs/SHA256SUMS`.

## Steps

1. Add or change the pack in the upstream pack repository, and merge it there.
2. Vendor that commit:

   ```bash
   scripts/sync-packs.sh <upstream-commit>
   ```

   This replaces `packs/`, `LICENSE-DATA`, and `schemas/locus-pack.schema.json`, writes `packs/SOURCE`, and
   regenerates `packs/SHA256SUMS`. To check the copies, run `scripts/sync-packs.sh --check`. It also compares
   them with a local upstream checkout, if there is one.
3. Check that the pack loads and compiles for every build it declares (the loader also checks its keys, labels,
   bands, and segment names):

   ```bash
   tralala validate-catalog -p packs/<PACK_ID>/pack.json -b hg38
   ```

4. If the set of pack motifs changed, regenerate the bundled reference sinks for each build. The sinks test
   fails until you do:

   ```bash
   scripts/gen-sinks.sh hg38 /path/to/hg38.fa
   scripts/gen-sinks.sh hg19 /path/to/hg19.fa
   scripts/gen-sinks.sh t2t  /path/to/t2t.fa
   ```

5. Add tests for any new structure the pack uses (a new class, motif switch, or frameshift rule), in
   `crates/tralala-core/tests/`, listed in its `main.rs`.
6. Run `./scripts/check.sh full`.

## Validation

A new pack changes output for its locus, and new sinks can change calls at other loci.

1. Mark the commit `(OUTPUT-CHANGING)` and follow [Output changes](README.md#output-changes).
2. Simulate carriers of each class and band.
3. Run the simulation benchmark to check other loci for regressions.
4. State in the release notes what each read type can and cannot call at the new locus.
