# Releasing

A release is a version bump on `main`, a `vX.Y.Z` tag, the release notes, and the prebuilt archives
that `.github/workflows/release.yml` attaches. Before you start, `./scripts/check.sh full` and the
[simulation benchmark](README.md#output-changes) must pass.

## 1. Bump the version

`scripts/release/version.sh` writes the version everywhere it is stated: the root `Cargo.toml`
(`[workspace.package] version`), the three tralala entries in `Cargo.lock`, `CITATION.cff` (with the
release date), [`conda/recipe/meta.yaml`](../../conda/recipe/meta.yaml), the README badge,
`docs/reference/cli.md`, and `docs/user-guide/known-limits.md`.

```bash
v=X.Y.Z
scripts/release/version.sh set "$v"    # date-released is today (UTC); or: set "$v" 2026-12-03
git diff --stat                        # the seven files above
```

Then, by hand:

- Review the text of `known-limits.md`.
- Rename the changelog's `Unreleased` section.

The gate fails if the versions disagree. If a new page states the current version, add it to `places` in
`version.sh`.

```bash
./scripts/check.sh full
git commit -am "chore(release): version $v"
git push origin main
```

## 2. Tag and write the notes

```bash
git tag -a "v$v" -m "tralala $v"
git push origin "v$v"                  # starts the release workflow
gh release create "v$v" --verify-tag --title "tralala $v" --notes-file notes.md
```

The tag must match the `Cargo.toml` version, or the workflow fails. Create the release right after pushing
the tag: the workflow runs the gate beside the builds, about 10 minutes, and uploads to that release without changing
its notes. If the workflow finishes first, it creates the release with a short downloads table. Replace that
text with `gh release edit "v$v" --notes-file notes.md`.

Notes can end with a pointer for users:

```markdown
### Downloads
Prebuilt archives for Linux x86_64 (`x86-64-v2` default, `-v3` for AVX2/FMA), Linux aarch64, and
Apple silicon, glibc 2.17+. See docs/user-guide/installation.md to pick, verify, and install one.
```

## 3. The workflow

For a `v*` tag, the workflow runs the full gate (the `Check` job of `ci.yml`) and, at the same time, builds
each archive on a runner of the same architecture. Nothing is published unless the gate passes:

| Archive | Runner | Build |
| --- | --- | --- |
| `x86_64-unknown-linux-gnu` | `ubuntu-latest` | `cargo zigbuild`, glibc 2.17, `x86-64-v2` |
| `x86_64-unknown-linux-gnu-v3` | `ubuntu-latest` | `cargo zigbuild`, glibc 2.17, `x86-64-v3` |
| `aarch64-unknown-linux-gnu` | `ubuntu-24.04-arm` | `cargo zigbuild`, glibc 2.17, generic |
| `aarch64-apple-darwin` | `macos-latest` | `cargo build` |

Each build runs `scripts/release/package.sh`, which packs the binary (release profile, `--locked`,
`--features tralala-cli/cram`), licenses, README, and `packs/`. Then `scripts/release/smoke.sh` checks that:

- `tralala version` prints the tag's version.
- The license files are present and the shipped packs validate.
- `call` on the committed CRAM fixtures writes its record.
- A Linux binary needs no glibc newer than 2.17.

Linux binaries are smoke-tested again in a manylinux2014 (glibc 2.17) container. The default x86_64 binary
also runs the [golden calls](README.md#golden-calls), the only test of the release profile (fat LTO).

The last job writes `SHA256SUMS`, attests each archive's build provenance, and uploads everything. The
attestation step may fail without failing the job (`continue-on-error`): GitHub does not support attestations
on user-owned private repositories.

`THIRD-PARTY-LICENSES.txt` holds the license of every crate linked into the binary.
`scripts/release/third-party-licenses.py` copies them from the crate sources pinned in `Cargo.lock`. The full
gate fails if one is missing. `COPYRIGHT-rust-std.html` is the Rust standard library notice from the pinned
toolchain.

The macOS build runs only in this workflow, not in CI, because macOS runners cost more on private
repositories.

Once `check` passes, the `image` job runs:

1. Lints `Dockerfile` with `hadolint`.
2. Builds `ghcr.io/berntpopp/tralala:<version>` (and `:latest`) from the tag checkout.
3. Runs a non-root, read-only smoke test (`docker run --rm --read-only --user 12345 ...`) verifying
   `tralala --version` matches the tag and `$TRALALA_PACKS` exists inside the image.
4. Scans the image with Trivy (`HIGH,CRITICAL`, failing the job on unignored fixable vulnerabilities).
5. Pushes `ghcr.io/berntpopp/tralala:<version>`, and pushes `:latest` for stable tags (not for prerelease
   tags, which contain `-`).

### Rebuilding an existing tag

Actions > Release > Run workflow, with `tag` set to e.g. `v0.7.0`, or:

```bash
gh workflow run release.yml -R berntpopp/tralala -f tag=v0.7.0
```

This runs the gate, packages the tag with the current `scripts/release/`, and replaces release assets of the
same name. Using the current scripts means older tags can be rebuilt too. If the tag passed the gate before
but a new security advisory now fails it, add `-f skip_check=true`.

## 4. Verify the assets

```bash
gh run list -R berntpopp/tralala --workflow release.yml --limit 1
mkdir "check-$v" && cd "check-$v"
gh release download "v$v" -R berntpopp/tralala
sha256sum -c SHA256SUMS
for a in tralala-*.tar.gz; do gh attestation verify "$a" --repo berntpopp/tralala; done  # once public
tar -xzf "tralala-$v-x86_64-unknown-linux-gnu.tar.gz"
"./tralala-$v-x86_64-unknown-linux-gnu/tralala" version
```

Expect four archives and `SHA256SUMS` listing all four.

## Building an archive locally

```bash
cargo install cargo-zigbuild --locked     # and zig on PATH
scripts/release/package.sh x86_64-unknown-linux-gnu x86_64-unknown-linux-gnu x86-64-v2
scripts/release/smoke.sh dist/tralala-$v-x86_64-unknown-linux-gnu "$v" 2.17
```

## Bioconda & MSRV audit

- **Compiler MSRV vs `conda-forge`:** `Cargo.toml` pins `edition = "2024"` and `rust-version = "1.99"`.
  Before submitting or updating [`conda/recipe/meta.yaml`](../../conda/recipe/meta.yaml) in Bioconda,
  confirm Bioconda's `conda-forge` `rust_compiler_version` pin is `>= 1.99` (do not put version bounds
  directly inside `{{ compiler('rust') }}`).
- **Pack discovery without `activate.d`:** `conda/recipe/build.sh` installs bundled packs under
  `${PREFIX}/share/tralala/packs`. When `-p`, `-c`, and `$TRALALA_PACKS` are all absent, `tralala`
  resolves `<current_exe>/../share/tralala/packs` automatically, so no `etc/conda/activate.d` hook is
  needed (and `conda run` / Nextflow invocations work without shell activation).
