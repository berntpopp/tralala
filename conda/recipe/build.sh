#!/usr/bin/env bash
set -euo pipefail
# Native (glibc) build with CRAM support; conda supplies the sysroot via stdlib('c'). --locked uses the committed lockfile.
export CARGO_HOME="$(pwd)/.cargo"
cargo-bundle-licenses --format yaml --output THIRDPARTY.yml
cargo install --locked --no-track --features cram --path crates/tralala-cli --root "${PREFIX}"
mkdir -p "${PREFIX}/share/tralala"
cp -R packs "${PREFIX}/share/tralala/packs"
