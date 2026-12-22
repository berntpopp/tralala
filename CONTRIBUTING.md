# Contributing to tralala

How to contribute to tralala, a pure-Rust tandem repeat caller: building and testing, the quality gate, commits and pull requests.

The [developer guide](docs/development/README.md) has the details: workspace layout, quality budgets, tests, model parameters, output validation, determinism and [adding a locus pack](docs/development/locus-packs.md). Releases are described in [Releasing](docs/development/releasing.md).

## Building and Testing

The toolchain is pinned in `rust-toolchain.toml` (Rust 1.99.1). The gate also needs `cargo-nextest`, `cargo-shear`, `cargo-deny`, `typos` and Python 3.

```bash
# Build a release binary (target/release/tralala)
cargo build --release

# Fast gate: packs, fmt, clippy, file length, nextest, doc tests
./scripts/check.sh fast        # or: make check

# Full gate: also rustdoc, cargo shear, typos, cargo deny
./scripts/check.sh full        # or: make check-full
```

For faster iteration on one crate:

```bash
cargo nextest run -p tralala-core
cargo nextest run -p tralala-cli
```

`./scripts/check.sh full` must pass with zero warnings before every commit.

## Test Data

Use synthetic or public data only. Never commit, attach or paste patient data or other identifiable sequencing data, in code, tests, issues or pull requests. Test fixtures are generated from a seed with `RngStream` (see [Tests and fixtures](docs/development/README.md#tests-and-fixtures)).

## Code of Conduct

This project follows the [Contributor Covenant](CODE_OF_CONDUCT.md). By
participating, you are expected to uphold it.

## Security

Please report security vulnerabilities privately per [SECURITY.md](SECURITY.md),
not via a public issue.

## Branch and Commit Conventions

- Create feature branches off `main`.
- Write the subject as `type(scope): what changes (#N)`, for example `fix(long): consensus keeps the tract's edge partial unit (#96)`.
- A commit that can change any VCF, JSON or TSV output ends its subject with `(OUTPUT-CHANGING)`. Its body says what changed and how it was validated. See [Output changes](docs/development/README.md#output-changes).
- Keep the subject line short and in the present tense.

## Changelog Entries

`CHANGELOG.md` follows Keep a Changelog. A pull request with a user-visible change adds one line under `Unreleased`: the subject first (the flag, field or behaviour, in backticks), then what it does, and a trailing `(#N)` with the issue number. Refactors, CI and dependency bumps appear only when behaviour changes.

## Issues

Use the issue forms: a bug report, a feature request, or a wrong call (a locus where tralala's genotype differs from the expected one). Attach only public or synthetic data.

## Pull Requests

Before submitting a PR:

1. `./scripts/check.sh full` passes with zero warnings.
2. Tests cover the change. Write the failing test first.
3. An output-changing change is flagged `(OUTPUT-CHANGING)`, and its validation is summarised in the description.
4. The affected docs are updated: `README.md` for flags and output fields, `docs/development/` for the developer workflow.

The description follows the [pull request template](.github/PULL_REQUEST_TEMPLATE.md).
