# Contributing to tralala

This guide covers building and testing tralala, the quality budgets every change must meet, adding locus packs,
and submitting pull requests. For workspace architecture, fixtures, and release steps, see the
[developer guide](docs/development/README.md) and [releasing](docs/development/releasing.md).

## Building and testing

The Rust toolchain is pinned in `rust-toolchain.toml` (Rust 1.99.1). The full quality gate also requires
`cargo-nextest`, `cargo-shear`, `cargo-deny`, `typos`, and Python 3.

```bash
# Build a release binary (target/release/tralala)
cargo build --release

# Fast gate: packs, version check, fmt, clippy, file length, nextest, doctests
./scripts/check.sh fast        # or: make check

# Full gate: adds rustdoc, cargo-shear, typos, cargo-deny, licence checks
./scripts/check.sh full        # or: make check-full
```

For faster iteration on one crate:

```bash
cargo nextest run -p tralala-core
cargo nextest run -p tralala-cli
```

`./scripts/check.sh full` must pass with zero warnings before every commit.

## Quality budgets

All library and CLI changes follow the rules in [AGENTS.md](AGENTS.md):

- **Pure Rust, zero C:** only approved permissive pure-Rust dependencies in workspace `Cargo.toml`
  (`cargo deny check` and `cargo shear` enforced).
- **No `unsafe`:** `unsafe_code = "forbid"` workspace-wide (`#![forbid(unsafe_code)]` in all three crates).
- **Size and complexity:** at most 60 lines per function, 700 lines per `.rs` file, and cognitive complexity 15.
- **No panics in production code:** zero `unwrap`, `expect`, `panic!`, `todo!`, `println!`, `eprintln!`, or
  float `==` outside tests.
- **Strict TDD:** write a failing test before implementing a fix or feature.
- **Determinism:** thread-count-invariant VCF and TSV output; no RNG in the caller (test fixtures use seeded
  `RngStream`).

## Adding a locus pack

Clinical locus packs live under `packs/` (licensed under CC BY 4.0; see [`LICENSE-DATA`](LICENSE-DATA)). Follow
[adding a locus pack](docs/development/locus-packs.md) to author a pack, validate it against
`schemas/locus-pack.schema.json`, and regenerate checksums, or open a locus pack request using the issue form.

## Test data

Use synthetic or public data only. Never commit, attach, or paste patient data or other identifiable sequencing
data in code, tests, issues, or pull requests. Generate synthetic fixtures from a seed with `RngStream` (see
[tests and fixtures](docs/development/README.md#tests-and-fixtures)).

## Branch, commit, and changelog conventions

- Create feature branches off `main`.
- Format commit subjects as `type(scope): what changes (#N)` in the present tense, for example
  `fix(long): consensus keeps the tract's edge partial unit (#96)`.
- End the subject with `(OUTPUT-CHANGING)` whenever VCF, JSON, or TSV output can change, and summarise
  validation in the commit body (see [output changes](docs/development/README.md#output-changes)).
- For user-visible changes, add one line under `## [Unreleased]` in `CHANGELOG.md` (Keep a Changelog format),
  naming the flag, field, or behaviour in backticks first and ending with `(#N)`.

## Issues and pull requests

Use the GitHub issue forms for bug reports, wrong calls, feature requests, and locus pack requests.

Before opening a pull request:

1. `./scripts/check.sh full` passes with zero warnings.
2. Tests cover the change, written before the implementation.
3. Output-changing commits are tagged `(OUTPUT-CHANGING)` with validation results in the description.
4. Affected documentation is updated: `docs/reference/` for CLI flags and output fields, `docs/user-guide/`
   for workflows, `docs/development/` for contributor changes, and `README.md` if user-facing.

Follow the [pull request template](.github/PULL_REQUEST_TEMPLATE.md).

## Code of conduct and security

Participation is governed by the [Contributor Covenant](CODE_OF_CONDUCT.md). Report security vulnerabilities
privately per [SECURITY.md](SECURITY.md), never in a public issue or pull request.
