# Releasing

A release is a version bump on `main`, a `vX.Y.Z` tag, the release notes, and the prebuilt archives
that `.github/workflows/release.yml` attaches. The gates (`./scripts/check.sh full`, the simulator
referee) pass before any of this.

## 1. Bump the version

`scripts/release/version.sh` writes the version everywhere it is stated: the root `Cargo.toml`
(`[workspace.package] version`), the three tralala entries in `Cargo.lock`, `CITATION.cff` (with the
release date), the README badge, `docs/reference/cli.md` and `docs/user-guide/known-limits.md`.

```bash
v=X.Y.Z
scripts/release/version.sh set "$v"    # date-released is today (UTC); or: set "$v" 2026-12-03
git diff --stat                        # the six files above
```

`scripts/check.sh` runs `version.sh check`, so a version changed in one place only fails the gate. A new
page that states the current version is added to `places` in the script. Also update `{% set version = "X.Y.Z" %}`
in [`conda/recipe/meta.yaml`](../../conda/recipe/meta.yaml) (not yet automated by `version.sh`), review the
text of `known-limits.md`, and rename the changelog's `Unreleased` section by hand.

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

The tag must equal the `Cargo.toml` version; the workflow fails otherwise. Create the release right
after pushing the tag. The workflow runs the full gate, then builds for 10-20 minutes, and uploads to the existing release without
touching its notes. If it finishes first, it creates the release with a short downloads table; then
replace that text with `gh release edit "v$v" --notes-file notes.md`.

Notes can end with a pointer for users:

```markdown
### Downloads
Prebuilt archives for Linux x86_64 (`x86-64-v2` default, `-v3` for AVX2/FMA), Linux aarch64 and
Apple silicon, glibc 2.17+. See docs/user-guide/installation.md to pick, verify and install one.
```

## 3. The workflow

For a `v*` tag it first runs the full gate: the `Check` job of `ci.yml`, called on the tag. Nothing is built or
uploaded unless it passes, and `ci.yml` does not run on the tag a second time. Then it runs one build per
archive, each on a runner of its own architecture:

| Archive | Runner | Build |
| --- | --- | --- |
| `x86_64-unknown-linux-gnu` | `ubuntu-latest` | `cargo zigbuild`, glibc 2.17, `x86-64-v2` |
| `x86_64-unknown-linux-gnu-v3` | `ubuntu-latest` | `cargo zigbuild`, glibc 2.17, `x86-64-v3` |
| `aarch64-unknown-linux-gnu` | `ubuntu-24.04-arm` | `cargo zigbuild`, glibc 2.17, generic |
| `aarch64-apple-darwin` | `macos-latest` | `cargo build` |

Each build runs `scripts/release/package.sh` (release profile, `--locked`, `--features
tralala-cli/cram`, binary + licenses + README + `packs/`) and `scripts/release/smoke.sh`: `tralala
version` must print the tag's version, the licence files must be there, the shipped packs must validate, a
`call` on the committed CRAM fixtures must write its record, and a Linux binary must need no glibc newer
than 2.17. Linux binaries are smoke-tested a second time inside a manylinux2014 (glibc 2.17) container. The
default x86_64 binary also runs the [golden calls](README.md#golden-calls), the one test of the
release profile (fat LTO). A last job writes
`SHA256SUMS`, attests every archive's build provenance, and uploads the archives and `SHA256SUMS`.
The attestation step is `continue-on-error`: GitHub refuses attestations on a user-owned private
repository, so it is expected to fail (yellow) until the repository is public.

`THIRD-PARTY-LICENSES.txt` holds the licence of every crate linked into the binary.
`scripts/release/third-party-licenses.py` copies them from the crates' own sources, for the versions in
`Cargo.lock`; a linked crate without a licence text fails the full gate. `COPYRIGHT-rust-std.html` is the
notice file of the Rust standard library that the pinned toolchain ships.

The macOS build is the only one billed at 10x on this private repository; it runs only in this
workflow, never in CI.

In parallel with the binary archive jobs, the `image` job (`Container image (GHCR)`) runs after `check`
passes:

1. Lints `Dockerfile` with `hadolint`.
2. Builds `ghcr.io/berntpopp/tralala:<version>` (and `:latest`) from the tag checkout.
3. Runs a non-root, read-only smoke test (`docker run --rm --read-only --user 12345 ...`) verifying
   `tralala --version` matches the tag and `$TRALALA_PACKS` exists inside the image.
4. Scans the image with Trivy (`HIGH,CRITICAL`, failing the job on unignored fixable vulnerabilities).
5. Pushes `ghcr.io/berntpopp/tralala:<version>`, and pushes `:latest` for stable tags (prerelease tags
   containing `-` do not update `:latest`).

### Rebuilding an existing tag

Actions > Release > Run workflow, with `tag` set to e.g. `v0.7.0`, or:

```bash
gh workflow run release.yml -R berntpopp/tralala -f tag=v0.7.0
```

It runs the gate on the tag; for a tag that already passed it, `-f skip_check=true` skips that (a new security
advisory can fail an old tag). It then checks out the tag, packages it with the current `scripts/release/` (so tags older than the
scripts can be rebuilt), and replaces assets of the same name on that release.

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
