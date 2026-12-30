# Developer guide

How to build, test, and change tralala.

Related pages:

- [Adding a locus pack](locus-packs.md)
- [Releasing](releasing.md)
- [Contributing](../../CONTRIBUTING.md)
- [Agent guidelines](../../AGENTS.md)
- [Architecture](../design/architecture.md), the design specification

## Workspace layout

tralala is a Cargo workspace of three crates (Rust 1.99.1, Edition 2024, `MIT`).

| Crate | Role |
|---|---|
| `crates/tralala-core` | The calling logic, with no I/O: statistics, alignment (`src/simd/`, scalar code), catalog and pack compilation, repeat decomposition, genotyping, VCF/JSON output, and `RngStream` for test fixtures. |
| `crates/tralala-io` | Indexed BGZF/BAM/BAI/CSI reading (`zlib-rs`), optional CRAM, cached FASTA, streaming FASTQ baiting. |
| `crates/tralala-cli` | The `tralala` binary: a thin `lexopt` CLI and Rayon worker orchestration. |

Other top-level directories and files:

- `packs/`: the vendored locus packs (data, CC BY 4.0, see [`LICENSE-DATA`](../../LICENSE-DATA)).
- `schemas/`: vendored [`schemas/locus-pack.schema.json`](../../schemas/locus-pack.schema.json), verified against `packs/SHA256SUMS` alongside `packs/`.
- `Dockerfile`: the container image (Debian `bookworm-slim`, CRAM enabled, runs as non-root, packs included).
- `conda/`: Bioconda recipe draft (`conda/recipe/meta.yaml`, `conda/recipe/build.sh`).
- `scripts/`: the quality gate (`check.sh`), pack vendoring (`sync-packs.sh`), reference sink generation (`gen-sinks.sh`), release packaging (`release/`), and remote cluster check/gate runners (`cluster/`).
- `docs/`: the [docs index](../README.md): user guide, reference, design records (`docs/design/`), and this guide.

`tralala-core` does no I/O of its own. File formats live in `tralala-io`; threads, flags, and file paths live in `tralala-cli`.

## Building

```bash
cargo build --release                               # target/release/tralala
cargo build --release --features tralala-cli/cram   # with native CRAM reading
```

The default build targets the baseline CPU of the platform. See [CPU compatibility](../user-guide/installation.md#cpu-compatibility) for the opt-in `x86-64-v3` build and glibc floor.

## Quality budgets

These rules from [AGENTS.md](../../AGENTS.md) are mandatory. The gate enforces most of them.

- **Pure Rust, zero C.** Only approved, permissively licensed pure-Rust dependencies, declared once in the workspace `Cargo.toml` ([ADR 0001](../design/adr/0001-workspace-dependencies.md)). `cargo deny` checks licenses, advisories, and bans; `cargo shear` rejects unused dependencies.
- **No `unsafe`.** `unsafe_code = "forbid"` workspace-wide, and `#![forbid(unsafe_code)]` in `tralala-core`, `tralala-io`, and `tralala-cli`. SIMD intrinsics would first need a design decision to relax this.
- **Banned outside tests.** No `unwrap`, `expect`, `panic!`, `todo!`, `println!`/`eprintln!`, or float `==` outside tests. Return errors with `thiserror` types.
- **Size and complexity.** At most 60 lines per function, 700 lines per `.rs` file, and cognitive complexity 15. Split a module before it reaches the limit.
- **Determinism.** Output does not depend on the thread count. The caller uses no RNG. See [Determinism](#determinism).

## The quality gate

`scripts/check.sh` runs the gate. `make check` and `make check-full` are shortcuts.

| Step | `fast` | `full` |
|---|---|---|
| Vendored packs match `packs/SHA256SUMS` (`sync-packs.sh --check`) | yes | yes |
| One version number everywhere (`release/version.sh check`) | yes | yes |
| `cargo fmt --check` | yes | yes |
| `cargo clippy --all-targets --all-features -D warnings` | yes | yes |
| No `.rs` file over 700 lines | yes | yes |
| Every file in `crates/*/tests/` is listed in its `main.rs` | yes | yes |
| `cargo nextest run` | yes | yes |
| Doc tests | yes | yes |
| `cargo doc` with `-D warnings` | | yes |
| `cargo shear` | | yes |
| `typos` | | yes |
| `cargo deny --all-features check` | | yes |
| Every linked crate has a license text (`release/third-party-licenses.py`) | | yes |

Run `fast` while you work. `full` must pass with zero warnings before every commit. `make cov` writes a coverage report with `cargo llvm-cov`.

Two Make targets run checks on a remote cluster:

- `make cluster-check` (`MODE=fast|full`): streams the checkout to a remote build host and runs `scripts/check.sh`.
- `make cluster-gate` (`BASE=<latest-tag> CAND=HEAD SPLIT=train`): runs paired real-WGS comparisons on a remote gate host (defaults `BASE` to the latest `v*` git tag, falling back to `v0.8.0`).

Both need a private settings file. Copy [`scripts/cluster/env.example`](../../scripts/cluster/env.example) to a path outside the repository and pass it as `CLUSTER_ENV=/path/to/cluster.env`. Never commit hostnames or cluster paths.

## Test-driven development

Work test first:

1. Write a test that fails for the reason you expect.
2. Write the smallest clean change that makes it pass.
3. Refactor, then run `./scripts/check.sh full`.

A bug fix starts with a test that reproduces the bug. A changed call starts with a test that pins the new call.

## Tests and fixtures

- Unit tests sit next to the code, often in a sibling `*_tests.rs` module, to keep files under 700 lines.
- Integration tests live in `crates/*/tests/`. `crates/tralala-cli/tests/` runs the binary end to end.
  Each crate links them into one binary, so add a new file as `mod <name>;` in that directory's `main.rs`.
  Run one file with `cargo nextest run -p tralala-core --all-features <name>::`.
- Pack tests read `packs/` directly, and every pack must load for each build it declares.
- Synthetic reads and fixtures come from `RngStream` (`crates/tralala-core/src/rng.rs`), a seeded `SplitMix64` stream with the domain prefix `"tralala-caller/1\0"`. Create one with `RngStream::new(seed, "label")` and derive independent streams with `fork("sublabel")`. The same seed and label always give the same bytes.
- Never commit real patient data. Fixtures are synthetic or derived from public reference data.

### Golden calls

`crates/tralala-cli/tests/cli_golden.rs` runs the real binary on small simulated BAMs (short-read WGS and
amplicon, HiFi, ONT, shipped packs, MUC1) and compares the VCF and TSV with the files in
`crates/tralala-cli/tests/golden/`. This checks that a refactor or speed-up does not change the output.

- The simulated reads come from `tests/golden_sim/` (fixed seeds, random flanks, ideal alignments). These tests
  show that output is unchanged, not that calls are accurate; the [simulation benchmark](#output-changes) does
  that.
- Each locus is named after its true genotype, for example `HET_TRUE_17_25`. The files record what the caller
  reports today, which can differ: `AMPLICON_ALLELE_LONGER_THAN_READ_TRUE_20_60` is `20/36`, a lower bound,
  because no read encloses 60 units.
- The files leave out the version line. The `##INFO`, `##FORMAT`, and `##FILTER` lines are in
  `vcf_definitions.txt`.
- After a deliberate output change, regenerate the files and review the diff like code. Mark the commit
  `(OUTPUT-CHANGING)` and list the changed rows in its body:

```bash
TRALALA_BLESS=1 cargo test -p tralala-cli --test cli_golden
git diff crates/tralala-cli/tests/golden
```

- `TRALALA_GOLDEN_BIN=/abs/path/to/tralala` runs another binary against the same files. The release workflow
  does this with the binary it ships.
- Add new cases at the end of a run's list. A case's position sets its contig, so inserting one earlier changes
  the others.

### Tests that need samtools

The CRAM tests read files that `samtools` writes, and skip without it. CI sets `TRALALA_REQUIRE_SAMTOOLS=1`,
which makes a missing `samtools` a failure.

## Model parameters

Model parameters are configuration, not constants. Every tunable value lives in a serde config struct with its
default and the reason for it, for example `ShortModelParams` in `crates/tralala-core/src/genotype/params.rs`.

- Give each new parameter a serde default and a doc comment that states the default and the reason for it.
- Add `ShortModelParams` parameters to a nested `*Params` struct with `#[serde(default, deny_unknown_fields)]`,
  not at the top level. A test in `crates/tralala-core/src/genotype/params_tests.rs` enforces this.
- Do not write model values as `const` literals in the code. Numeric safety clamps (log floors, exp clamps) and
  fixed geometry may stay in code.
- Structs use `deny_unknown_fields`, so a misspelled key in `--model-params` is an error.
- A run with `--model-params <file.json>` records the override in the VCF header (`##tralala_model_params=`).

Changing a default changes output. Flag and validate it as described below.

## Output changes

tralala's outputs are the VCF, the `--json` report, and the `--tsv` table. Any change that can alter a byte of
them is an output change:

- End the commit subject with `(OUTPUT-CHANGING)`, for example
  `fix(long): consensus keeps the tract's edge partial unit (#96) (OUTPUT-CHANGING)`.
- In the commit body, state what changed, which loci or cases moved, and the validation result.
- A change that should not alter output (a refactor, a speed-up) must show byte-identical output before and
  after.

Output changes are validated before they merge:

- **Simulation with known truth.** A simulation benchmark covers short- and long-read assays, single and
  multiple loci, low depth, GC bias, long expansions, and the pack loci. Every changed call is judged against
  the simulated truth.
- **Real truth sets.** Runs on public GIAB HG002 data are scored against the GIAB tandem repeat truth sets, on
  short reads and on HiFi and ONT long reads, at full depth and downsampled.
- **No regressions.** A change is accepted when its target cases improve and the benchmark shows no new errors.
  List remaining problems as known limits in the release notes.

## Determinism

The same inputs and parameters give byte-identical VCF and TSV output on any thread count. The JSON
`provenance` block also records run times and input file dates; set `SOURCE_DATE_EPOCH` to fix the times.

- The caller uses no random numbers. `RngStream` is for test fixtures only.
- Parallel results are collected in input order (Rayon's indexed `collect`), never in completion order.
- `FxHashMap` and other hash maps are for internal lookups only. Never iterate a hash map into output; sort
  first or use a `BTreeMap`.
- Keep floating-point sums in a fixed order, so a result does not depend on how work was split.

`crates/tralala-cli/tests/cli_call_integration.rs` checks that `-t 1` and `-t 4` give the same output. Keep
that test passing, and add a check like it when you add a new output.
