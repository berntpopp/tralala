#!/usr/bin/env bash
# Build and package one release archive, dist/tralala-<version>-<name>.tar.gz.
#   package.sh <rust-target> <name> [target-cpu]
# The `cram` feature is on. Linux targets link with cargo-zigbuild against the glibc of
# GLIBC_FLOOR (default 2.17), so the binary runs on that glibc or later. VERSION defaults to
# the workspace version. The archive holds the binary, the licenses, README.md and packs/
# (`call -p` reads packs from disk; none are built into the binary). Licenses: LICENSE (MIT),
# LICENSE-DATA, and the notices of what is linked in: THIRD-PARTY-LICENSES.txt (the crates) and
# COPYRIGHT-rust-std.html (the Rust standard library, as the toolchain ships it).
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${ROOT_DIR}"
[[ $# -ge 2 ]] || { echo "usage: $0 <rust-target> <name> [target-cpu]" >&2; exit 2; }
TARGET="$1"
NAME="$2"
CPU="${3:-}"
VERSION="${VERSION:-$(sed -nE 's/^version = "([^"]+)"$/\1/p' Cargo.toml | head -1)}"
GLIBC_FLOOR="${GLIBC_FLOOR:-2.17}"
TARGET_DIR="${CARGO_TARGET_DIR:-target}"

# RUSTFLAGS replaces any target rustflags; the repository sets none.
if [[ -n "${CPU}" ]]; then export RUSTFLAGS="-C target-cpu=${CPU}"; else unset RUSTFLAGS; fi
BUILD=(--release --locked --features tralala-cli/cram --bin tralala)
case "${TARGET}" in
    *-linux-gnu) cargo zigbuild "${BUILD[@]}" --target "${TARGET}.${GLIBC_FLOOR}" ;;
    *) cargo build "${BUILD[@]}" --target "${TARGET}" ;;
esac

# The archive unpacks to its own directory, so two versions side by side do not collide.
stem="tralala-${VERSION}-${NAME}"
rm -rf "dist/${stem}" "dist/${stem}.tar.gz"
mkdir -p "dist/${stem}"
cp "${TARGET_DIR}/${TARGET}/release/tralala" LICENSE LICENSE-DATA README.md "dist/${stem}/"
cp -R packs "dist/${stem}/packs"
scripts/release/third-party-licenses.py "${TARGET}" "dist/${stem}/THIRD-PARTY-LICENSES.txt"
cp "$(rustc --print sysroot)/share/doc/rust/COPYRIGHT-library.html" "dist/${stem}/COPYRIGHT-rust-std.html"
tar -C dist -czf "dist/${stem}.tar.gz" "${stem}"
echo "dist/${stem}.tar.gz"
