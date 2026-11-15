#!/usr/bin/env bash
# Vendor the simulator's packs (the source of truth) as a byte-identical copy.
#   sync-packs.sh <sim-sha>   re-copy packs/ + LICENSE-DATA from ../tralala-sim at <sim-sha>
#   sync-packs.sh --check     verify packs/ against SHA256SUMS, and against the sim when present
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SIM_DIR="${TRALALA_SIM_DIR:-${ROOT_DIR}/../tralala-sim}"
cd "${ROOT_DIR}"

# Extract packs/ + LICENSE-DATA from the sim at commit $1 into directory $2.
extract() {
    mkdir -p "$2"
    git -C "${SIM_DIR}" archive "$1" packs LICENSE-DATA | tar -x -C "$2"
}

checksum() {
    find packs LICENSE-DATA -type f ! -path packs/SHA256SUMS -print0 | LC_ALL=C sort -z | xargs -0 sha256sum
}

check() {
    sha256sum --quiet -c packs/SHA256SUMS
    # sha256sum -c ignores unlisted files, so also require the file lists to match.
    diff <(checksum | awk '{print $2}') <(awk '{print $2}' packs/SHA256SUMS) >/dev/null ||
        { echo "ERROR: packs/ has files not listed in packs/SHA256SUMS" >&2; exit 1; }
    check_bundled_sinks
    local sha
    sha="$(sed -n 2p packs/SOURCE)"
    if ! git -C "${SIM_DIR}" cat-file -e "${sha}^{commit}" 2>/dev/null; then
        echo "WARN: ${SIM_DIR} missing or lacks ${sha}; skipped the sim diff" >&2
        return 0
    fi
    local tmp
    tmp="$(mktemp -d)"
    trap 'rm -rf "${tmp}"' RETURN
    extract "${sha}" "${tmp}"
    diff -r -x SOURCE -x SHA256SUMS "${tmp}/packs" packs
    cmp "${tmp}/LICENSE-DATA" LICENSE-DATA
}

# Bundled sink BEDs list the longest tracts of the packs' motifs, so they go stale with packs/.
# Header-only BEDs (no tracts for that build yet) carry no hash and are skipped.
check_bundled_sinks() {
    local want bed have
    want="$(sha256sum packs/SHA256SUMS | cut -c1-64)"
    for bed in crates/tralala-cli/resources/sinks/*.bed; do
        have="$(head -1 "${bed}" | sed -n 's/.*packs_sha256=\([0-9a-f]*\).*/\1/p')"
        if [[ -n "${have}" && "${have}" != "${want}" ]]; then
            echo "ERROR: ${bed} was built from other packs; run scripts/gen-sinks.sh $(basename "${bed}" .bed) <fasta>" >&2
            exit 1
        fi
    done
}

sync() {
    local sha
    sha="$(git -C "${SIM_DIR}" rev-parse --verify "$1^{commit}")"
    rm -rf packs LICENSE-DATA
    extract "${sha}" .
    printf '%s\n%s\n' "$(git -C "${SIM_DIR}" remote get-url origin)" "${sha}" > packs/SOURCE
    checksum > packs/SHA256SUMS
    echo "packs/ synced to tralala-sim ${sha}; regenerate the bundled sinks: scripts/gen-sinks.sh <build> <fasta>"
}

case "${1:-}" in
    --check) check ;;
    "" | -*) echo "usage: $0 <sim-sha> | --check" >&2; exit 2 ;;
    *) sync "$1" ;;
esac
