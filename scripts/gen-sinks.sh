#!/usr/bin/env bash
# Regenerate a bundled reference sink BED (embedded in the binary; `call` uses it by default).
#   gen-sinks.sh <hg38|hg19|t2t> <fasta>
# TRALALA_BIN overrides the binary (default: cargo run --release). Motifs: the packs' plus every
# canonical motif up to ALL_MOTIFS_UP_TO bp, so catalogues beyond the packs get sinks too. The
# header's motifs_sha256 hashes that sorted set, one per line; the sinks.rs unit test fails when
# packs/ no longer yields it: rerun this then.
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT_DIR}"
case "${1:-}" in hg38 | hg19 | t2t) ;; *) echo "usage: $0 <hg38|hg19|t2t> <fasta>" >&2; exit 2 ;; esac
BUILD="$1"
FASTA="$2"
MIN_BP=30
MAX_PER_MOTIF=32
LONG_MIN_BP=150
LONG_MAX_PER_MOTIF=8
ALL_MOTIFS_UP_TO=6
OUT="crates/tralala-cli/resources/sinks/${BUILD}.bed"
if [[ -n "${TRALALA_BIN:-}" ]]; then
    BIN=("${TRALALA_BIN}")
else
    BIN=(cargo run --release -q -p tralala-cli --)
fi

tmp="$(mktemp)"
trap 'rm -f "${tmp}"' EXIT
"${BIN[@]}" sinks -f "${FASTA}" -p packs -b "${BUILD}" --all-motifs-up-to "${ALL_MOTIFS_UP_TO}" \
    --min-bp "${MIN_BP}" --max-per-motif "${MAX_PER_MOTIF}" \
    --long-min-bp "${LONG_MIN_BP}" --long-max-per-motif "${LONG_MAX_PER_MOTIF}" -o "${tmp}"
motifs_sha="$(sed -n 's/^#motifs\t//p' "${tmp}" | tr , '\n' | sha256sum | cut -c1-64)"
{
    printf '# tralala sinks -f %s -p packs -b %s --all-motifs-up-to %s --min-bp %s --max-per-motif %s --long-min-bp %s --long-max-per-motif %s' \
        "$(basename "${FASTA}")" "${BUILD}" "${ALL_MOTIFS_UP_TO}" "${MIN_BP}" "${MAX_PER_MOTIF}" "${LONG_MIN_BP}" "${LONG_MAX_PER_MOTIF}"
    printf ' | %s | motifs_sha256=%s | sim=%s\n' "$("${BIN[@]}" --version)" \
        "${motifs_sha}" "$(sed -n 2p packs/SOURCE)"
    # hg19 FASTAs mix b37 MT (rCRS) and UCSC chrM (NC_001807) coordinates: no mitochondrial tracts.
    awk -F'\t' -v b="${BUILD}" '!/^#/ && !(b == "hg19" && ($1 == "chrM" || $1 == "MT"))' "${tmp}"
} > "${OUT}"
echo "wrote ${OUT} ($(grep -vc '^#' "${OUT}") tracts)"
