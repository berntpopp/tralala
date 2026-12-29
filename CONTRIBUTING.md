# Contributing to tralala

For workspace layout and fixtures, see the [developer guide](docs/development/README.md). For release steps, see
[releasing](docs/development/releasing.md).

## Building and testing

The Rust toolchain is pinned in `rust-toolchain.toml` (Rust 1.99.1). The full quality gate also requires
`cargo-nextest`, `cargo-shear`, `cargo-deny`, `typos`, and Python 3.

```bash
# Build a release binary (target/release/tralala)
cargo build --release

# Fast gate: packs, version check, fmt, clippy, file length, nextest, doctests
./scripts/check.sh fast        # or: make check

# Full gate: adds rustdoc, cargo-shear, typos, cargo-deny, license checks
./scripts/check.sh full        # or: make check-full
```

For faster iteration on one crate:

```bash
cargo nextest run -p tralala-core
cargo nextest run -p tralala-cli
```

`./scripts/check.sh full` must pass with zero warnings before every commit.

## Quality budgets

Your changes must meet these limits from [AGENTS.md](AGENTS.md):

- **Pure Rust, no C:** use only approved, permissively licensed pure-Rust dependencies. `cargo deny check` and
  `cargo shear` enforce this.
- **No `unsafe`:** `unsafe_code = "forbid"` workspace-wide (`#![forbid(unsafe_code)]` in all three crates).
- **Size and complexity:** at most 60 lines per function, 700 lines per `.rs` file, and cognitive complexity 15.
- **Banned outside tests:** `unwrap`, `expect`, `panic!`, `todo!`, `println!`, `eprintln!`, and float `==`.
- **Strict TDD:** write a failing test before implementing a fix or feature.
- **Determinism:** VCF and TSV output must be identical at any thread count. Do not use random numbers in the
  caller; test fixtures use seeded `RngStream`.

## Adding a locus pack

Locus packs live in `packs/` and use the CC BY 4.0 license (see [`LICENSE-DATA`](LICENSE-DATA)). To add one,
follow [adding a locus pack](docs/development/locus-packs.md). To request one, use the issue form.

## Test data

Use only synthetic or public data. Never put patient data or other identifiable sequencing data in code, tests,
issues, or pull requests. Generate fixtures with a seeded `RngStream`; see
[tests and fixtures](docs/development/README.md#tests-and-fixtures).

## Branch, commit, and changelog conventions

- Create feature branches off `main`.
- Format commit subjects as `type(scope): what changes (#N)` in the present tense, for example
  `fix(long): consensus keeps the tract's edge partial unit (#96)`.
- If VCF, JSON, or TSV output can change, end the subject with `(OUTPUT-CHANGING)`. Summarize validation in the
  commit body; see [output changes](docs/development/README.md#output-changes).
- For user-visible changes, add one line under `## [Unreleased]` in `CHANGELOG.md`. Start with the flag, field,
  or behavior in backticks and end with `(#N)`.

## Issues and pull requests

Use the GitHub issue forms for bug reports, wrong calls, feature requests, and locus pack requests.

Before opening a pull request:

1. Run `./scripts/check.sh full` and fix all warnings.
2. Check that tests cover the change.
3. For output changes, tag the commits and add validation results to the pull request description.
4. Update the affected docs:
   - `docs/reference/` for CLI flags and output fields
   - `docs/user-guide/` for workflows
   - `docs/development/` for contributor changes
   - `README.md` for major user-facing changes

Follow the [pull request template](.github/PULL_REQUEST_TEMPLATE.md).

## Code of conduct and security

Follow the [code of conduct](CODE_OF_CONDUCT.md). Report vulnerabilities privately as described in
[SECURITY.md](SECURITY.md), never in a public issue or pull request.
