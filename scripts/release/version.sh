#!/usr/bin/env bash
# The version number, everywhere it is written.
#   version.sh check                 every place states the Cargo.toml version (run by check.sh)
#   version.sh set <X.Y.Z> [date]    write X.Y.Z everywhere; date (default: today, UTC) is the
#                                    release date in CITATION.cff
# Places: Cargo.toml, the tralala crates in Cargo.lock, CITATION.cff, conda/recipe/meta.yaml,
# the README badge, docs/reference/cli.md and docs/user-guide/known-limits.md.
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${ROOT_DIR}"
SEMVER='[0-9]+\.[0-9]+\.[0-9]+'
usage() { echo "usage: $0 check | set <X.Y.Z> [YYYY-MM-DD]" >&2; exit 2; }

# Every place as `<extended regex> <file>`; the version is what SEMVER matches in it.
places() {
    cat <<EOF
^version = "${SEMVER}"$ Cargo.toml
^version: ${SEMVER}$ CITATION.cff
set version = "${SEMVER}" conda/recipe/meta.yaml
(releases/tag/|version-|Version )v${SEMVER} README.md
(^tralala |[(]\`tralala |--help\` [(]v)${SEMVER} docs/reference/cli.md
(current release [(]v|^[[]release notes[]][(].*/tag/v)${SEMVER} docs/user-guide/known-limits.md
EOF
}

# `line:version` of every tralala crate in Cargo.lock.
lock_versions() {
    awk '/^name = "tralala-/ { getline; gsub(/version = |"/, ""); print NR ":" $0 }' Cargo.lock
}

current() { sed -nE "s/^version = \"(${SEMVER})\"\$/\\1/p" Cargo.toml | head -1; }

check() {
    local want bad=0 file regex found
    want="$(current)"
    while IFS= read -r place; do
        file="${place##* }"
        regex="${place% *}"
        found="$(grep -noE "${regex}" "${file}" || true)"
        if [[ -z "${found}" ]]; then
            echo "ERROR: [version] ${file} states no version (${regex})" >&2
            bad=1
        fi
        while IFS=: read -r line text; do
            [[ -z "${line}" || "$(grep -oE "${SEMVER}" <<<"${text}")" == "${want}" ]] && continue
            echo "ERROR: [version] ${file}:${line} says '${text}', Cargo.toml says ${want}" >&2
            bad=1
        done <<<"${found}"
    done < <(places)
    while IFS=: read -r line got; do
        [[ "${got}" == "${want}" ]] && continue
        echo "ERROR: [version] Cargo.lock:${line} says '${got}', Cargo.toml says ${want}" >&2
        bad=1
    done < <(lock_versions)
    ((bad == 0)) || { echo "fix with: scripts/release/version.sh set ${want}" >&2; exit 1; }
    echo "version ${want}: Cargo.toml, Cargo.lock, CITATION.cff, conda/recipe/meta.yaml, README.md and docs agree"
}

set_version() {
    local new="$1" date="${2:-$(date -u +%F)}" file regex
    [[ "${new}" =~ ^${SEMVER}$ && "${date}" =~ ^[0-9]{4}-[0-9]{2}-[0-9]{2}$ ]] || usage
    tmp="$(mktemp)" # not local: the EXIT trap reads it
    trap 'rm -f "${tmp}"' EXIT
    while IFS= read -r place; do
        file="${place##* }"
        regex="${place% *}"
        # Within a match of the place's regex, replace the version and nothing else.
        NEW="${new}" REGEX="${regex}" perl -pe \
            's{$ENV{REGEX}}{ my $m = $&; $m =~ s/\d+\.\d+\.\d+/$ENV{NEW}/; $m }ge' "${file}" >"${tmp}"
        cat "${tmp}" >"${file}"
    done < <(places)
    sed -E "s/^date-released: .*/date-released: ${date}/" CITATION.cff >"${tmp}"
    cat "${tmp}" >CITATION.cff
    cargo update --workspace --offline --quiet
    check
}

case "${1:-}" in
    check) [[ $# -eq 1 ]] || usage; check ;;
    set) [[ $# -eq 2 || $# -eq 3 ]] || usage; set_version "${@:2}" ;;
    *) usage ;;
esac
