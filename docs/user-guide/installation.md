# Installation

Install tralala from a prebuilt archive on the [Releases](https://github.com/berntpopp/tralala/releases) page,
run the container image, or build from source. Some older releases have no prebuilt archive; see
[releasing](../development/releasing.md) to build one.

## Install from prebuilt archives

Each release has one archive per platform, `tralala-X.Y.Z-<platform>.tar.gz`, and a `SHA256SUMS` file. All
prebuilt binaries read indexed CRAM.

| Archive | CPU requirement (`-C target-cpu`) | Runs on |
| --- | --- | --- |
| `x86_64-unknown-linux-gnu` | `x86-64-v2` | SSE4.2 and POPCNT: x86-64 CPUs from about 2009 on (Intel Nehalem, AMD Bulldozer, and later). Default choice. |
| `x86_64-unknown-linux-gnu-v3` | `x86-64-v3` | AVX2, BMI2, and FMA: Intel Haswell (2013) and later, AMD Zen and later. |
| `aarch64-unknown-linux-gnu` | generic | Any 64-bit Arm Linux machine. |
| `aarch64-apple-darwin` | `apple-m1` (target default) | Apple silicon Macs. |

### Archive contents

```text
tralala-X.Y.Z-<platform>/
  tralala          the binary
  packs/           the curated locus packs (`call -p packs/<PACK>/pack.json` or `-p packs/`)
  README.md
  LICENSE  LICENSE-DATA
  THIRD-PARTY-LICENSES.txt   # licenses of the linked crates
  COPYRIGHT-rust-std.html    # notices of the Rust standard library
```

The binary does not contain the packs. Pass their location with `-p packs/` or set `TRALALA_PACKS`. Code is
licensed under MIT (`LICENSE`); locus pack data is licensed under CC BY 4.0 (`LICENSE-DATA`).

### Download, verify, and unpack

While the repository is private, download with an authenticated `gh`:

```bash
v=0.8.0
gh release download "v$v" -R berntpopp/tralala \
  -p "tralala-$v-x86_64-unknown-linux-gnu.tar.gz" -p SHA256SUMS
sha256sum -c SHA256SUMS --ignore-missing     # macOS: shasum -a 256 -c SHA256SUMS --ignore-missing
tar -xzf "tralala-$v-x86_64-unknown-linux-gnu.tar.gz"
"./tralala-$v-x86_64-unknown-linux-gnu/tralala" version
```

An attestation links an archive to the commit and workflow run that built it. While the repository is private,
attestations may be missing; use the checksums instead. To verify an attestation:

```bash
gh attestation verify "tralala-$v-x86_64-unknown-linux-gnu.tar.gz" --repo berntpopp/tralala
```

## Container image (GHCR)

Each release publishes a Debian `bookworm-slim` glibc container image to GitHub Container Registry (GHCR):

- `ghcr.io/berntpopp/tralala:<version>` (immutable tag for each release, for example `0.8.0`)
- `ghcr.io/berntpopp/tralala:latest` (updated for stable releases; prerelease tags do not update `:latest`)

Image properties:

- Built with `--features tralala-cli/cram` so native CRAM reading works out of the box.
- Runs as non-root user `65532:65532` and works with `--read-only` root filesystems.
- Has `/bin/sh` and no `ENTRYPOINT`, so Nextflow, Snakemake, and Apptainer can run shell commands in it.
- Includes the locus packs and sets `TRALALA_PACKS=/usr/local/share/tralala/packs`, so commands use them when
  you omit `-p` and `-c`.

```bash
docker run --rm -v "$PWD:/data" ghcr.io/berntpopp/tralala:latest \
  tralala call -r /data/sample.bam -f /data/ref.fa -o /data/out.vcf
```

With Apptainer or Singularity:

```bash
apptainer exec docker://ghcr.io/berntpopp/tralala:latest \
  tralala call -r sample.bam -f ref.fa -o out.vcf
```

## CPU compatibility

### x86-64 instruction set floor

- Use the default archive (`x86-64-v2`) or a plain `cargo build --release` on older CPUs and mixed clusters.
- The `-v3` archive gives identical output and used 4–24% less CPU time on HG002. It needs AVX2 and FMA, and
  stops with an illegal-instruction error without them. Check your host first:

```bash
grep -o -w 'avx2\|fma' /proc/cpuinfo | sort -u
```

If both appear, use `-v3`. Otherwise use the default archive.

### glibc floor

The Linux archives need glibc 2.17 or later (CentOS/RHEL 7 or newer). Check yours with `ldd --version`.

## Bioconda recipe

tralala is not on Bioconda yet. A draft recipe for Linux (`x86_64`, `aarch64`) and macOS (`arm64`) is in
[`conda/recipe/`](../../conda/recipe/).

## Build from source

Building requires the Rust toolchain pinned in `rust-toolchain.toml` (`rustup toolchain install` in the
checkout installs it). No C compiler or system library is required.

```bash
git clone https://github.com/berntpopp/tralala.git
cd tralala
cargo build --release                              # target/release/tralala
cargo build --release --features tralala-cli/cram  # with native CRAM input
```

- The default build runs on any 64-bit CPU of the same architecture (`x86-64` or `aarch64`).
- For AVX2/FMA hosts, opt in to `x86-64-v3` (or `native` for the build machine only):

  ```bash
  RUSTFLAGS="-C target-cpu=x86-64-v3" cargo build --release --features tralala-cli/cram
  ```

- `cargo build --profile profiling` builds the release profile with line tables and no stripping, for `perf`
  and flamegraphs.
- `scripts/release/package.sh <target> <name> [target-cpu]` builds and packs an archive the way the release
  workflow does (requires `cargo-zigbuild` and `zig` for Linux targets).
