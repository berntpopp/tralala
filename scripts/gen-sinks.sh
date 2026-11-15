#!/usr/bin/env bash
# Regenerate a bundled reference sink BED (embedded in the binary; `call` uses it by default).
#   gen-sinks.sh <hg38|hg19|t2t> <fasta>
# TRALALA_BIN overrides the binary (default: cargo run --release). sync-packs.sh --check fails
# when a bundled BED's packs_sha256 no longer matches packs/SHA256SUMS; rerun this then.
# A build whose BED holds no tracts (header only) has no default sinks: `call` runs without.
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT_DIR}"
case "${1:-}" in hg38 | hg19 | t2t) ;; *) echo "usage: $0 <hg38|hg19|t2t> <fasta>" >&2; exit 2 ;; esac
BUILD="$1"
FASTA="$2"
MIN_BP=30
MAX_PER_MOTIF=32
OUT="crates/tralala-cli/resources/sinks/${BUILD}.bed"
if [[ -n "${TRALALA_BIN:-}" ]]; then
    BIN=("${TRALALA_BIN}")
else
    BIN=(cargo run --release -q -p tralala-cli --)
fi

tmp="$(mktemp)"
trap 'rm -f "${tmp}"' EXIT
"${BIN[@]}" sinks -f "${FASTA}" -p packs -b "${BUILD}" \
    --min-bp "${MIN_BP}" --max-per-motif "${MAX_PER_MOTIF}" -o "${tmp}"
{
    printf '# tralala sinks -f %s -p packs -b %s --min-bp %s --max-per-motif %s' \
        "$(basename "${FASTA}")" "${BUILD}" "${MIN_BP}" "${MAX_PER_MOTIF}"
    printf ' | %s | packs_sha256=%s | sim=%s\n' "$("${BIN[@]}" --version)" \
        "$(sha256sum packs/SHA256SUMS | cut -c1-64)" "$(sed -n 2p packs/SOURCE)"
    cat "${tmp}"
} > "${OUT}"
echo "wrote ${OUT} ($(grep -vc '^#' "${OUT}") tracts)"
