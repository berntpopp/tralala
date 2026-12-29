# Installation

Install `tralala` from a prebuilt archive on the [Releases](https://github.com/berntpopp/tralala/releases)
page, run the GHCR container image, or build from source. Prebuilt archives exist from the first release
built by the release workflow on; older tags can be rebuilt on demand (see
[releasing](../development/releasing.md)).

## Install from prebuilt archives

Each release provides one archive per platform, named `tralala-X.Y.Z-<platform>.tar.gz`, and a
`SHA256SUMS` file. Every archive is built with the `cram` feature enabled so it reads indexed CRAM
natively.

| Archive | CPU floor (`-C target-cpu`) | Runs on |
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
  THIRD-PARTY-LICENSES.txt   # licences of the linked crates
  COPYRIGHT-rust-std.html    # notices of the Rust standard library
```

The binary does not embed the packs: `call -p` reads them from disk, so keep `packs/` next to the binary,
pass `-p`, or set `TRALALA_PACKS`. Code is licensed under MIT (`LICENSE`); locus pack data is licensed
under CC BY 4.0 (`LICENSE-DATA`).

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

The release workflow attests each archive's build provenance, tying it to the workflow run and commit
that built it. GitHub stores attestations for private repositories only on Enterprise Cloud plans, so
while this repository is private the step may be skipped and `verify` then finds no attestation; the
checksums still apply. Once an attestation exists:

```bash
gh attestation verify "tralala-$v-x86_64-unknown-linux-gnu.tar.gz" --repo berntpopp/tralala
```

## Container image (GHCR)

Each release publishes a Debian `bookworm-slim` glibc container image to GitHub Container Registry:

- `ghcr.io/berntpopp/tralala:<version>` (immutable tag for each release, for example `0.8.0`)
- `ghcr.io/berntpopp/tralala:latest` (updated for stable releases; prerelease tags do not update `:latest`)

Image properties:

- Built with `--features tralala-cli/cram` so native CRAM reading works out of the box.
- Runs as non-root user `65532:65532` and works with `--read-only` root filesystems.
- Keeps `/bin/sh` intact with no `ENTRYPOINT`, so Nextflow, Snakemake, and Apptainer can execute shell
  commands inside the container without entrypoint overrides.
- Bundles the curated locus packs at `/usr/local/share/tralala/packs` and sets
  `TRALALA_PACKS=/usr/local/share/tralala/packs`. When you omit both `-p` and `-c`, `call`,
  `validate-catalog`, `sinks`, and `report` use the bundled packs automatically.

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

- The default x86-64 archive (`x86-64-v2`) and a plain `cargo build --release` (baseline `x86-64`) run on
  older CPUs, including older cluster nodes.
- The `-v3` archive, or a source build with `RUSTFLAGS="-C target-cpu=x86-64-v3"` (or `native`), gives
  identical output and used 4–24% less CPU time on HG002 inputs, but exits with an illegal-instruction
  error on a CPU without AVX2 and FMA. Check your host first:

```bash
grep -o -w 'avx2\|fma' /proc/cpuinfo | sort -u
```

If both `avx2` and `fma` appear, the `-v3` archive runs on that host; otherwise use the default archive.

### glibc floor

The Linux prebuilt archives run on glibc 2.17 or later (CentOS/RHEL 7 and every newer distribution). The
release workflow links them against glibc 2.17 symbol versions and smoke-tests each archive inside a
glibc 2.17 container before upload. Check a host's glibc version with `ldd --version`.

## Bioconda recipe

A Bioconda recipe draft lives in [`conda/recipe/`](../../conda/recipe/) (`meta.yaml` and `build.sh`,
targeting Linux `x86_64`, Linux `aarch64`, and macOS `arm64`, installing the binary and packs under
`${PREFIX}/share/tralala/packs`). It is maintained in-tree ready for Bioconda submission once the
repository is public.

## Build from source

Building requires the Rust toolchain pinned in `rust-toolchain.toml` (`rustup toolchain install` in the
checkout installs it). No C compiler or system library is required.

```bash
git clone https://github.com/berntpopp/tralala.git
cd tralala
cargo build --release                              # target/release/tralala
cargo build --release --features tralala-cli/cram  # with native CRAM input
```

- The default build targets the baseline CPU of its architecture (`x86-64` or generic `aarch64`) and
  runs on any 64-bit machine. The repository sets no `target-cpu`.
- For AVX2/FMA hosts, opt in to `x86-64-v3` (or `native` for the build machine only):

  ```bash
  RUSTFLAGS="-C target-cpu=x86-64-v3" cargo build --release --features tralala-cli/cram
  ```

- `cargo build --profile profiling` builds the release profile with line tables and no stripping, for
  `perf` and flamegraphs.
- `scripts/release/package.sh <target> <name> [target-cpu]` builds and packs an archive the way the
  release workflow does (requires `cargo-zigbuild` and `zig` for Linux targets).
