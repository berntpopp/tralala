# Releasing

A release is a version bump on `main`, a `vX.Y.Z` tag, the release notes, and the prebuilt archives
that `.github/workflows/release.yml` attaches. The gates (`./scripts/check.sh full`, the simulator
referee) pass before any of this.

## 1. Bump the version

Change the version in the root `Cargo.toml` (`[workspace.package] version`) and the three tralala
entries in `Cargo.lock`, nothing else:

```bash
v=0.6.12
sed -i -E "0,/^version = \"[^\"]+\"/s//version = \"$v\"/" Cargo.toml
cargo update --workspace --offline     # rewrites tralala-cli, tralala-core, tralala-io only
git diff --stat                        # Cargo.toml and Cargo.lock, 4 changed version lines
```

`zlib-rs` in `Cargo.lock` has a version number of the same shape (`0.6.x`). It is a dependency, not a
tralala crate: do not edit it by hand or by a blanket search-and-replace.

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
after pushing the tag. The workflow needs 10-20 minutes and uploads to the existing release without
touching its notes. If it finishes first, it creates the release with a short downloads table; then
replace that text with `gh release edit "v$v" --notes-file notes.md`.

Notes can end with a pointer for users:

```markdown
### Downloads
Prebuilt archives for Linux x86_64 (`x86-64-v2` default, `-v3` for AVX2/FMA), Linux aarch64 and
Apple silicon, glibc 2.17+. See docs/user-guide/installation.md to pick, verify and install one.
```

## 3. The workflow

For a `v*` tag it runs one build per archive, each on a runner of its own architecture:

| Archive | Runner | Build |
| --- | --- | --- |
| `x86_64-unknown-linux-gnu` | `ubuntu-latest` | `cargo zigbuild`, glibc 2.17, `x86-64-v2` |
| `x86_64-unknown-linux-gnu-v3` | `ubuntu-latest` | `cargo zigbuild`, glibc 2.17, `x86-64-v3` |
| `aarch64-unknown-linux-gnu` | `ubuntu-24.04-arm` | `cargo zigbuild`, glibc 2.17, generic |
| `aarch64-apple-darwin` | `macos-latest` | `cargo build` |

Each build runs `scripts/release/package.sh` (release profile, `--locked`, `--features
tralala-cli/cram`, binary + licenses + README + `packs/`) and `scripts/release/smoke.sh`: `tralala
version` must print the tag's version, the shipped packs must validate, a `call` on the committed CRAM
fixture must write its record, and a Linux binary must need no glibc newer than 2.17. Linux binaries
are smoke-tested a second time inside a manylinux2014 (glibc 2.17) container. A last job writes
`SHA256SUMS`, attests every archive's build provenance, and uploads the archives and `SHA256SUMS`.
The attestation step is `continue-on-error`: GitHub refuses attestations on a user-owned private
repository, so it is expected to fail (yellow) until the repository is public.

The macOS build is the only one billed at 10x on this private repository; it runs only in this
workflow, never in CI.

### Rebuilding an existing tag

Actions > Release > Run workflow, with `tag` set to e.g. `v0.6.11`, or:

```bash
gh workflow run release.yml -R berntpopp/tralala -f tag=v0.6.11
```

It checks out the tag, packages it with the current `scripts/release/` (so tags older than the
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
