#!/usr/bin/env bash
set -euo pipefail

MODE="${1:-fast}"
ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT_DIR}"

echo "==> [0/5] Verifying vendored packs and the version number..."
"${ROOT_DIR}/scripts/sync-packs.sh" --check
"${ROOT_DIR}/scripts/release/version.sh" check

echo "==> [1/5] Checking file length budget (<= 700 lines per .rs file) and test registration..."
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

# `autotests = false`: cargo silently ignores a test file that nothing names.
for file in crates/*/tests/*.rs; do
    dir="${file%/tests/*}"
    name="$(basename "${file}" .rs)"
    if [[ "${name}" != main ]] && ! grep -qx "mod ${name};" "${dir}/tests/main.rs" \
        && ! grep -qx "name = \"${name}\"" "${dir}/Cargo.toml"; then
        echo "ERROR: ${file} never runs: add 'mod ${name};' to ${dir}/tests/main.rs" >&2
        exit 1
    fi
done

echo "==> [2/5] Checking formatting (cargo fmt)..."
cargo fmt --all -- --check

echo "==> [3/5] Checking default features and lints (cargo check + cargo clippy)..."
cargo check --workspace --all-targets
cargo clippy --workspace --all-targets --all-features -- -D warnings

echo "==> [4/5] Running unit and integration tests (cargo nextest)..."
cargo nextest run --workspace --all-targets --all-features

echo "==> [5/5] Running doc tests..."
# The features nextest built with: any other set recompiles the whole workspace.
cargo test --workspace --all-features --doc

if [[ "${MODE}" == "full" ]]; then
    echo "==> [6/9] Building documentation (RUSTDOCFLAGS=-D warnings)..."
    RUSTDOCFLAGS="-D warnings" cargo doc --workspace --all-features --no-deps --document-private-items

    echo "==> [7/9] Checking unused dependencies (cargo shear)..."
    cargo shear

    echo "==> [8/9] Checking spelling (typos)..."
    typos

    echo "==> [9/9] Auditing licenses, advisories, and bans (cargo deny)..."
    cargo deny --all-features check
    # The notices the release archives carry: fails for a linked crate without a licence text.
    "${ROOT_DIR}/scripts/release/third-party-licenses.py" x86_64-unknown-linux-gnu >/dev/null
fi

echo "==> All checks (${MODE}) passed!"
