#!/usr/bin/env bash
# Regenerate a bundled reference sink BED (embedded in the binary; `call` uses it by default).
#   gen-sinks.sh <hg38|hg19|t2t> <fasta>
# TRALALA_BIN overrides the binary (default: cargo run --release). Motifs: the packs'; with
# ALL_MOTIFS_UP_TO=K also every canonical motif up to K bp. Off by default: with the legacy
# irr_from_rescue pool, extra satellite sinks feed non-local IRR pairs (WS-5M, 20 kb false calls),
# so enabling it is an output change that must be benchmarked. The
# header's motifs_sha256 hashes that sorted set, one per line; the sinks.rs unit test fails when
# packs/ no longer yields it: rerun this then.
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT_DIR}"
[[ $# -eq 2 ]] || { echo "usage: $0 <hg38|hg19|t2t> <fasta>" >&2; exit 2; }
case "${1:-}" in hg38 | hg19 | t2t) ;; *) echo "usage: $0 <hg38|hg19|t2t> <fasta>" >&2; exit 2 ;; esac
BUILD="$1"
FASTA="$2"
MIN_BP=30
MAX_PER_MOTIF=32
# Per-motif caps (MOTIF=N): CAG-family in-repeat mates land on short (30-43 bp) pure AGC tracts
# inside long interrupted ones (hg38 chr16:67842920, 54/59 missed DRPLA mates): keep every
# >= 30 bp AGC tract (hg38 154).
MOTIF_CAPS=(AGC=160)
# Mixed-unit tracts of the packs' degenerate classes (FOXL2 NGC, TBX1 GCN: one class), capped per
# label. bwa scatters a (GCN)n allele's in-repeat pairs by sequence, not tract length: FOXL2's hg38
# landing sites are 35-44 bp mixed GC tracts ranked ~100-500 by length, so keep every one of them.
MIXED_MAX_PER_MOTIF=32
MIXED_CAPS=(AGC=2000 CCG=2000)
LONG_MIN_BP=150
LONG_MAX_PER_MOTIF=8
ALL_MOTIFS_UP_TO="${ALL_MOTIFS_UP_TO:-}"
ALL_ARGS=()
CAP_ARGS=()
for c in "${MOTIF_CAPS[@]}"; do CAP_ARGS+=(--max-per-motif "${c}"); done
MIXED_ARGS=(--mixed-max-per-motif "${MIXED_MAX_PER_MOTIF}")
for c in "${MIXED_CAPS[@]}"; do MIXED_ARGS+=(--mixed-max-per-motif "${c}"); done
[[ -n "${ALL_MOTIFS_UP_TO}" ]] && ALL_ARGS=(--all-motifs-up-to "${ALL_MOTIFS_UP_TO}")
OUT="crates/tralala-cli/resources/sinks/${BUILD}.bed"
if [[ -n "${TRALALA_BIN:-}" ]]; then
    BIN=("${TRALALA_BIN}")
else
    BIN=(cargo run --release -q -p tralala-cli --)
fi

tmp="$(mktemp)"
trap 'rm -f "${tmp}"' EXIT
"${BIN[@]}" sinks -f "${FASTA}" -p packs -b "${BUILD}" "${ALL_ARGS[@]}" \
    --min-bp "${MIN_BP}" --max-per-motif "${MAX_PER_MOTIF}" "${CAP_ARGS[@]}" \
    --long-min-bp "${LONG_MIN_BP}" --long-max-per-motif "${LONG_MAX_PER_MOTIF}" "${MIXED_ARGS[@]}" -o "${tmp}"
motifs_sha="$(sed -n 's/^#motifs\t//p' "${tmp}" | tr , '\n' | sha256sum | cut -c1-64)"
{
    printf '# tralala sinks -f %s -p packs -b %s%s --min-bp %s --max-per-motif %s%s --long-min-bp %s --long-max-per-motif %s %s' \
        "$(basename "${FASTA}")" "${BUILD}" "${ALL_ARGS[*]:+ ${ALL_ARGS[*]}}" "${MIN_BP}" "${MAX_PER_MOTIF}" \
        "${CAP_ARGS[*]:+ ${CAP_ARGS[*]}}" "${LONG_MIN_BP}" "${LONG_MAX_PER_MOTIF}" "${MIXED_ARGS[*]}"
    printf ' | %s | motifs_sha256=%s | sim=%s\n' "$("${BIN[@]}" --version)" \
        "${motifs_sha}" "$(sed -n 2p packs/SOURCE)"
    # hg19 FASTAs mix b37 MT (rCRS) and UCSC chrM (NC_001807) coordinates: no mitochondrial tracts.
    awk -F'\t' -v b="${BUILD}" '!/^#/ && !(b == "hg19" && ($1 == "chrM" || $1 == "MT"))' "${tmp}"
} > "${OUT}"
echo "wrote ${OUT} ($(grep -vc '^#' "${OUT}") tracts)"
