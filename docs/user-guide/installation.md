# Installation

Install `tralala` from a prebuilt archive on the [Releases](https://github.com/berntpopp/tralala/releases)
page, or build it from source. Prebuilt archives exist from the first release built by the release
workflow on; older tags can be rebuilt on demand (see [releasing](../development/releasing.md)).

## Prebuilt archives

Each release has one archive per platform, named `tralala-X.Y.Z-<platform>.tar.gz`, and a `SHA256SUMS`
file. Every archive is built with the `cram` feature, so it reads indexed CRAM natively.

| Archive | CPU floor (`-C target-cpu`) | Runs on |
| --- | --- | --- |
| `x86_64-unknown-linux-gnu` | `x86-64-v2` | SSE4.2 and POPCNT: x86-64 CPUs from about 2009 on (Intel Nehalem, AMD Bulldozer and later). The default choice. |
| `x86_64-unknown-linux-gnu-v3` | `x86-64-v3` | AVX2, BMI2 and FMA: Intel Haswell (2013) and later, AMD Zen and later. |
| `aarch64-unknown-linux-gnu` | generic | any 64-bit Arm Linux machine |
| `aarch64-apple-darwin` | `apple-m1` (target default) | Apple silicon Macs |

The `-v3` archive gives the same output as the default one and used 4-24% less CPU time on HG002 inputs.
On a CPU without AVX2/FMA it stops with an illegal-instruction error, so check first:

```bash
grep -o -w 'avx2\|fma' /proc/cpuinfo | sort -u
```

Both `avx2` and `fma` printed: the `-v3` archive runs on this machine. Otherwise use the default archive.

### glibc floor

The Linux archives run on glibc 2.17 or later (CentOS/RHEL 7 and every newer distribution). The release
workflow links them against glibc 2.17 symbol versions and runs each one inside a glibc 2.17 container
before uploading it. Check a host's glibc with `ldd --version`.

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

The binary does not embed the packs: `call -p` reads them from disk, so keep `packs/` next to it or
point `-p` at it. The packs are licensed under `LICENSE-DATA`; the code under MIT (`LICENSE`).

### Download, verify, install

The repository is private, so download with an authenticated `gh`:

```bash
v=0.6.12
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

## CPU compatibility

- The default x86_64 archive (`x86-64-v2`) and a plain `cargo build --release` (baseline `x86-64`) run on
  older CPUs, including older cluster nodes.
- The `-v3` archive, or a source build with `RUSTFLAGS="-C target-cpu=x86-64-v3"` (or `native`), gives the
  same output and used 4-24% less CPU time on HG002 inputs, but stops with an illegal-instruction error
  on a CPU without AVX2/FMA.

## Build from source

Building needs the Rust toolchain that `rust-toolchain.toml` pins (`rustup toolchain install` in the
checkout installs it). No C compiler or system library is needed.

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
  release workflow does (needs `cargo-zigbuild` and `zig` for Linux targets).
