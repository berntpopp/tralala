# Adding a locus pack

How a locus pack is added to tralala: where packs come from, how they are vendored, and what to check before the change merges.

## What a pack is

A locus pack is one directory under `packs/` with a `pack.json` in the `tralala-locus-pack/1` schema, for example `packs/HD_HTT/pack.json`. It describes one clinical repeat locus:

- `id`, `version`, `schema`, and the coordinates per genome build under `builds` (hg38, hg19, T2T).
- `segments` and `units`: the repeat structure, including fixed interruptions.
- `allele_classes`: alternative structures (for example a lost interruption), each with a clinical `label` and a prior `weight`.
- `ranges`: the clinical length bands (normal, intermediate, pathogenic, ...) and the counted segments; `count_convention` says how units are counted. A motif-gated or frameshift locus has no length bands.
- Optional intra-unit `variants` or `variant_rules` for VNTR frameshifts, and `paralogs`.
- `licence`, `attribution` and `provenance`: kept in the pack file. A run records the pack's path and SHA-256 in the JSON `provenance`, not these texts.

Packs are data, not code. They are licensed under CC BY 4.0 (see `LICENSE-DATA`).

## Where packs come from

`packs/` and [`schemas/locus-pack.schema.json`](../../schemas/locus-pack.schema.json) are a byte-identical copy of an upstream pack repository. Do not edit files under `packs/` or `schemas/locus-pack.schema.json` by hand: the gate fails when they no longer match `packs/SHA256SUMS`.

`packs/SOURCE` names the upstream repository and the commit the copy was taken from.

## Steps

1. Add or change the pack in the upstream pack repository, and merge it there.
2. Vendor that commit:

   ```bash
   scripts/sync-packs.sh <upstream-commit>
   ```

   This replaces `packs/`, `LICENSE-DATA`, and `schemas/locus-pack.schema.json`, writes `packs/SOURCE`, and regenerates `packs/SHA256SUMS`. `scripts/sync-packs.sh --check` verifies all three against `packs/SHA256SUMS` (and against the local upstream checkout when present).
3. Check that the pack loads and compiles for every build it declares (the loader also checks its keys, labels, bands and segment names):

   ```bash
   tralala validate-catalog -p packs/<PACK_ID>/pack.json -b hg38
   ```

4. If the set of pack motifs changed, regenerate the bundled reference sinks for each build. The sinks test fails until you do:

   ```bash
   scripts/gen-sinks.sh hg38 /path/to/hg38.fa
   scripts/gen-sinks.sh hg19 /path/to/hg19.fa
   scripts/gen-sinks.sh t2t  /path/to/t2t.fa
   ```

5. Add tests for any new structure the pack uses (a new class, motif switch or frameshift rule), in `crates/tralala-core/tests/`.
6. Run `./scripts/check.sh full`.

## Validation

A new pack changes output for its locus, and new sinks can change calls at other loci. Flag the commit `(OUTPUT-CHANGING)` and validate it as described in [Output changes](README.md#output-changes): simulated carriers of each class and band, and the standing benchmark for regressions elsewhere. Note in the release notes what each read type can and cannot call at the new locus.
