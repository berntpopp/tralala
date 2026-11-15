#!/usr/bin/env bash
set -euo pipefail

MODE="${1:-fast}"
ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT_DIR}"

echo "==> [1/5] Checking formatting (cargo fmt)..."
cargo fmt --all -- --check

echo "==> [2/5] Checking lints (cargo clippy)..."
cargo clippy --workspace --all-targets --all-features -- -D warnings

echo "==> [3/5] Checking file length budget (<= 700 lines per .rs file)..."
MAX_LOC=700
LOC_FAIL=0
while IFS= read -r -d '' file; do
    lines=$(wc -l < "${file}")
    if (( lines > MAX_LOC )); then
        echo "ERROR: ${file} has ${lines} lines (limit: ${MAX_LOC})" >&2
        LOC_FAIL=1
    fi
done < <(find crates -name '*.rs' -print0)
if (( LOC_FAIL != 0 )); then
    exit 1
fi

echo "==> [4/5] Running unit and integration tests (cargo nextest)..."
cargo nextest run --workspace --all-targets

echo "==> [5/5] Running doc tests..."
cargo test --workspace --doc

if [[ "${MODE}" == "full" ]]; then
    echo "==> [6/10] Building documentation (RUSTDOCFLAGS=-D warnings)..."
    RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps --document-private-items

    echo "==> [7/10] Checking unused dependencies (cargo shear)..."
    cargo shear

    echo "==> [8/10] Checking spelling (typos)..."
    typos

    echo "==> [9/10] Auditing licenses, advisories, and bans (cargo deny)..."
    cargo deny check

    echo "==> [10/10] Running pack-dependent #[ignore] tests (TRALALA_PACKS_DIR)..."
    if [[ -z "${TRALALA_PACKS_DIR:-}" && -d "${ROOT_DIR}/../tralala-sim/packs" ]]; then
        export TRALALA_PACKS_DIR="${ROOT_DIR}/../tralala-sim/packs"
    fi
    if [[ -z "${TRALALA_PACKS_DIR:-}" ]]; then
        echo "ERROR: TRALALA_PACKS_DIR is not set and ${ROOT_DIR}/../tralala-sim/packs does not exist" >&2
        exit 1
    fi
    cargo nextest run --workspace --all-targets --run-ignored only
fi

echo "==> All checks (${MODE}) passed!"
