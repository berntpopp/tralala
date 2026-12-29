# Developer guide

How tralala is built, tested and changed: the workspace, the quality budgets, tests and fixtures, model parameters, output validation and determinism.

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
| `crates/tralala-core` | Pure, deterministic, OS-free domain core: statistics, `RngStream` fixtures, 2-bit DNA and bit-parallel Myers alignment (`src/simd/`, scalar), catalogue and pack compilation, grammar decomposition, genotyping, VCF/JSON output. |
| `crates/tralala-io` | Indexed BGZF/BAM/BAI/CSI reading (`zlib-rs`), optional CRAM, cached FASTA, streaming FASTQ baiting. |
| `crates/tralala-cli` | The `tralala` binary: a thin `lexopt` CLI and Rayon worker orchestration. |

Other top-level directories and files:

- `packs/`: the vendored locus packs (data, CC BY 4.0, see [`LICENSE-DATA`](../../LICENSE-DATA)).
- `schemas/`: vendored [`schemas/locus-pack.schema.json`](../../schemas/locus-pack.schema.json), verified against `packs/SHA256SUMS` alongside `packs/`.
- `Dockerfile`: multi-stage Debian `bookworm-slim` glibc container image (CRAM enabled, non-root `65532:65532`, `TRALALA_PACKS=/usr/local/share/tralala/packs`).
- `conda/`: Bioconda recipe draft (`conda/recipe/meta.yaml`, `conda/recipe/build.sh`).
- `scripts/`: the quality gate (`check.sh`), pack vendoring (`sync-packs.sh`), reference sink generation (`gen-sinks.sh`), release packaging (`release/`), and remote cluster check/gate runners (`cluster/`).
- `docs/`: the [docs index](../README.md): user guide, reference, design records (`docs/design/adr/`, `docs/design/specs/`), and this guide.

`tralala-core` does no I/O of its own. File formats live in `tralala-io`; threads, flags and file paths live in `tralala-cli`.

## Building

```bash
cargo build --release                               # target/release/tralala
cargo build --release --features tralala-cli/cram   # with native CRAM reading
```

The default build targets the baseline CPU of the platform. See [CPU compatibility](../user-guide/installation.md#cpu-compatibility) for the opt-in `x86-64-v3` build and glibc floor.

## Quality budgets

These rules come from [AGENTS.md](../../AGENTS.md). They are not negotiable, and the gate enforces most of them.

- **Clean-room, zero C.** Only approved permissive pure-Rust dependencies, declared once in the workspace `Cargo.toml` ([ADR 0001](../design/adr/0001-workspace-dependencies.md)). `cargo deny` checks licences, advisories and bans; `cargo shear` rejects unused dependencies.
- **No `unsafe`.** `unsafe_code = "forbid"` workspace-wide, and `#![forbid(unsafe_code)]` in `tralala-core`, `tralala-io` and `tralala-cli`. SIMD intrinsics would first need a design decision to relax this.
- **No panics in library or CLI code.** No `unwrap`, `expect`, `panic!`, `todo!`, `println!`/`eprintln!` or float `==` outside tests. Return errors with `thiserror` types.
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
| `cargo nextest run` | yes | yes |
| Doc tests | yes | yes |
| `cargo doc` with `-D warnings` | | yes |
| `cargo shear` | | yes |
| `typos` | | yes |
| `cargo deny --all-features check` | | yes |
| Every linked crate has a licence text (`release/third-party-licenses.py`) | | yes |

Run `fast` while you work. `full` must pass with zero warnings before every commit. `make cov` writes a coverage report with `cargo llvm-cov`.

For remote HPC runs, `scripts/cluster/` provides two fail-closed Make shortcuts:

- `make cluster-check` (`MODE=fast|full`): streams the checkout to a remote build host and runs `scripts/check.sh`.
- `make cluster-gate` (`BASE=v0.7.0 CAND=HEAD SPLIT=train`): runs paired real-WGS comparisons on a remote gate host.

Both read connection and path settings from a private `CLUSTER_ENV` file stored outside git (copy [`scripts/cluster/env.example`](../../scripts/cluster/env.example) to a local path outside the repository and pass `CLUSTER_ENV=/path/to/cluster.env`; never commit hostnames or cluster paths).

## Test-driven development

Work test first:

1. Write a test that fails for the reason you expect.
2. Write the smallest clean change that makes it pass.
3. Refactor, then run `./scripts/check.sh full`.

A bug fix starts with a test that reproduces the bug. A changed call starts with a test that pins the new call.

## Tests and fixtures

- Unit tests sit next to the code, often in a sibling `*_tests.rs` module, to keep files under 700 lines.
- Integration tests live in `crates/*/tests/`. `crates/tralala-cli/tests/` runs the binary end to end.
- Pack tests read `packs/` directly, and every pack must load for each build it declares.
- Synthetic reads and fixtures come from `RngStream` (`crates/tralala-core/src/rng.rs`), a seeded `SplitMix64` stream with the domain prefix `"tralala-caller/1\0"`. Create one with `RngStream::new(seed, "label")` and derive independent streams with `fork("sublabel")`. The same seed and label always give the same bytes.
- Never commit real patient data. Fixtures are synthetic or derived from public reference data.

### Golden calls

`crates/tralala-cli/tests/cli_golden.rs` runs the real binary on small simulated BAMs (short-read WGS and
amplicon, HiFi, ONT, shipped packs, MUC1) and compares the VCF and TSV with the files in
`crates/tralala-cli/tests/golden/`. It is the in-repository check that a refactor or a speed-up changes no byte.

- The simulator is `tests/golden_sim/`: fixed seeds, random flanks, ideal alignments. It shows that output is
  unchanged, not that calls are accurate; the [simulation benchmark](#output-changes) does that.
- Every locus is named after its truth, for example `HET_TRUE_17_25`. The files record what the caller does
  today, so a row can differ from its name:
  `AMPLICON_ALLELE_LONGER_THAN_READ_TRUE_20_60` is `20/36`, a lower bound, as no read encloses 60 units.
- The version line is left out, and the `##INFO`/`##FORMAT`/`##FILTER` definitions have one file of their own
  (`vcf_definitions.txt`).
- After a deliberate output change, rewrite the files and review their diff like code. The commit is
  `(OUTPUT-CHANGING)`, and its body names the rows that moved:

```bash
TRALALA_BLESS=1 cargo test -p tralala-cli --test cli_golden
git diff crates/tralala-cli/tests/golden
```

- `TRALALA_GOLDEN_BIN=/abs/path/to/tralala` runs another binary against the same files. The release workflow
  does this with the binary it ships.
- Add a case at the end of a run's list: a case's contig is its rank in the run.

### Tests that need samtools

The CRAM tests read files that `samtools` writes, and skip without it. CI sets `TRALALA_REQUIRE_SAMTOOLS=1`, which
makes a missing `samtools` a failure.

## Model parameters

Model parameters are configuration, not constants. Every tunable value lives in a serde config struct with its default and the reason for it, for example `ShortModelParams` in `crates/tralala-core/src/genotype/params.rs`.

- Add a new parameter as a field with `#[serde(default)]` behaviour and a doc comment that states the default and why it was chosen.
- New parameters for `ShortModelParams` must live in nested `*Params` sub-structs with `#[serde(default, deny_unknown_fields)]` rather than adding flat top-level fields (enforced by a ratchet test in `crates/tralala-core/src/genotype/params_tests.rs`).
- Do not write model values as `const` literals in the code. Numeric-safety clamps (log floors, exp clamps) and fixed geometry may stay in code.
- Structs use `deny_unknown_fields`, so a misspelt key in `--model-params` is an error.
- A run with `--model-params <file.json>` records the override in the VCF header (`##tralala_model_params=`).

A new default is an output change: flag it and validate it as below.

## Output changes

tralala's outputs are the VCF, the `--json` report and the `--tsv` table. Any change that can alter a byte of them is an output change:

- End the commit subject with `(OUTPUT-CHANGING)`, for example `fix(long): consensus keeps the tract's edge partial unit (#96) (OUTPUT-CHANGING)`.
- In the commit body, state what changed, which loci or cases moved, and the validation result.
- A change that should not alter output (a refactor, a speed-up) must show byte-identical output before and after.

Output changes are validated before they merge:

- **Simulation with known truth.** A simulation benchmark covers short- and long-read assays, single and multiple loci, low depth, GC bias, long expansions and the pack loci. Every changed call is judged against the simulated truth.
- **Real truth sets.** Runs on public GIAB HG002 data are scored against the GIAB tandem repeat truth sets, on short reads and on HiFi and ONT long reads, at full depth and downsampled.
- **No regressions.** A change is accepted when its target cases improve and the standing benchmark shows no new errors. Remaining problems are listed as known limits in the release notes.

## Determinism

The same inputs and parameters give byte-identical VCF and TSV output on any thread count. The JSON `provenance` block also records run times and input file dates; set `SOURCE_DATE_EPOCH` to fix the times.

- The caller uses no random numbers. `RngStream` is for test fixtures only.
- Parallel results are collected in input order (Rayon's indexed `collect`), never in completion order.
- `FxHashMap` and other hash maps are for internal lookups only. Never iterate a hash map into output; sort first or use a `BTreeMap`.
- Keep floating-point sums in a fixed order, so a result does not depend on how work was split.

`crates/tralala-cli/tests/cli_call_integration.rs` checks that `-t 1` and `-t 4` give the same output. Keep that test passing, and add a check like it when you add a new output.
