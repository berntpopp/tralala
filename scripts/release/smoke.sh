#!/usr/bin/env bash
# Smoke-test one unpacked release archive on the machine it runs on.
#   smoke.sh <archive-dir> <version> [glibc-floor]
# Checks that `tralala version` prints <version>, that the licence notices are in the archive,
# that the shipped packs/ validate for hg38, and that `call` decodes committed CRAM fixtures (the
# `cram` feature) and writes the locus's VCF record. The fixtures are sparse, so the record is a
# no-call: this checks the binary runs, not calling accuracy. With [glibc-floor], it also fails a
# binary that needs a newer glibc.
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
[[ $# -ge 2 ]] || { echo "usage: $0 <archive-dir> <version> [glibc-floor]" >&2; exit 2; }
DIR="$1"
VERSION="$2"
FLOOR="${3:-}"
BIN="${DIR}/tralala"
DATA="${ROOT_DIR}/crates/tralala-io/tests/data/lazy"
fail() { echo "ERROR: [smoke] $*" >&2; exit 1; }

got="$("${BIN}" version)"
[[ "${got}" == "tralala ${VERSION}" ]] || fail "version prints '${got}', want 'tralala ${VERSION}'"

if [[ -n "${FLOOR}" ]]; then
    need="$(objdump -T "${BIN}" | grep -oE 'GLIBC_[0-9]+(\.[0-9]+)*' | sed 's/GLIBC_//' | sort -uV | tail -1)"
    [[ "$(printf '%s\n%s\n' "${need}" "${FLOOR}" | sort -V | tail -1)" == "${FLOOR}" ]] ||
        fail "the binary needs glibc ${need}, above the floor ${FLOOR}"
    echo "glibc needed: ${need} (floor ${FLOOR})"
fi

for f in LICENSE LICENSE-DATA THIRD-PARTY-LICENSES.txt COPYRIGHT-rust-std.html; do
    [[ -s "${DIR}/${f}" ]] || fail "the archive has no ${f}"
done

# One line per locus after the TSV's header line.
loci="$("${BIN}" validate-catalog -p "${DIR}/packs" -b hg38 2>/dev/null | tail -n +2 | wc -l)"
[[ "${loci}" -gt 0 ]] || fail "the shipped packs/ yield no hg38 loci"

tmp="$(mktemp -d)"
trap 'rm -rf "${tmp}"' EXIT
printf 'c1\t5000\t5030\tID=SMOKE;MOTIFS=CAG;STRUC=(CAG)n\n' > "${tmp}/smoke.bed"
# v0 is CRAM 3.0; v1 and v3 are 3.1 (v3 with tokenised read names), decoded on the worker stack
# that only the release profile's inlining strains.
for cram in v0 v1 v3; do
    "${BIN}" call -r "${DATA}/${cram}.cram" -f "${DATA}/r.fa" -c "${tmp}/smoke.bed" -o "${tmp}/smoke.vcf"
    grep -q $'^c1\t5000\tSMOKE\t' "${tmp}/smoke.vcf" || fail "call on ${cram}.cram wrote no SMOKE record"
done
echo "smoke ok: ${got}, ${loci} hg38 pack loci, CRAM 3.0 and 3.1 calls wrote their record"
