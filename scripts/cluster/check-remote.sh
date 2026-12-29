#!/usr/bin/env bash
# Stream tracked git state (HEAD + uncommitted tracked diff) to TRALALA_BUILD_HOST and run
# ./scripts/check.sh on a compute node via srun (NEVER on the login node), using a per-agent
# isolated CARGO_TARGET_DIR.
#   CLUSTER_ENV=/path/to/cluster.env scripts/cluster/check-remote.sh [fast|full]
set -euo pipefail

die() { echo "check-remote.sh: $*" >&2; exit 2; }

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ENV_FILE="${CLUSTER_ENV:-${XDG_CONFIG_HOME:-${HOME}/.config}/tralala/cluster.env}"
if [[ -f "${ENV_FILE}" ]]; then
    # shellcheck disable=SC1090
    source "${ENV_FILE}"
fi

MODE="${1:-fast}"
case "${MODE}" in
    fast|full) ;;
    *) die "usage: $0 [fast|full]" ;;
esac

untracked="$(git -C "${ROOT_DIR}" ls-files --others --exclude-standard)"
if [[ -n "${untracked}" ]]; then
    die $'untracked non-ignored files would be omitted from remote archive (git add or remove first):\n'"${untracked}"
fi

: "${TRALALA_BUILD_HOST:?set TRALALA_BUILD_HOST (see scripts/cluster/env.example)}"
: "${TRALALA_REMOTE_SCRATCH:?set TRALALA_REMOTE_SCRATCH (see scripts/cluster/env.example)}"

CPUS="${CPUS:-64}"
default_agent_id="$(printf '%s-%s' "${USER:-agent}" "$(basename "${ROOT_DIR}")" | tr -c 'A-Za-z0-9._-' '-')"
AGENT_ID="${AGENT_ID:-${default_agent_id}}"
[[ "${AGENT_ID}" =~ ^[A-Za-z0-9._-]+$ ]] || die "invalid AGENT_ID=${AGENT_ID}"
[[ "${CPUS}" =~ ^[0-9]+$ ]] || die "invalid CPUS=${CPUS}"

read -r -a SSH_OPTS <<< "${TRALALA_BUILD_SSH_OPTS:-}"

tmp_dir="$(mktemp -d)"
trap 'rm -rf "${tmp_dir}"' EXIT

mkdir -p "${tmp_dir}/payload/src"
git -C "${ROOT_DIR}" archive --format=tar HEAD | tar -xf - -C "${tmp_dir}/payload/src"
git -C "${ROOT_DIR}" diff --binary HEAD > "${tmp_dir}/payload/work.patch"

run_id="$(date -u +%Y%m%dT%H%M%SZ)-$$"
remote_base="${TRALALA_REMOTE_SCRATCH}/agents/${AGENT_ID}"
remote_run="${remote_base}/run-${run_id}"
remote_src="${remote_run}/src"
remote_target="${remote_base}/target"

{
    printf 'REMOTE_RUN=%q\n' "${remote_run}"
    printf 'REMOTE_SRC=%q\n' "${remote_src}"
    printf 'REMOTE_TARGET=%q\n' "${remote_target}"
    printf 'MODE=%q\n' "${MODE}"
    printf 'CPUS=%q\n' "${CPUS}"
    printf 'ENV_PATH=%q\n' "${TRALALA_BUILD_ENV_PATH:-}"
    printf 'SRUN_FLAGS_STR=%q\n' "${TRALALA_BUILD_SRUN_FLAGS:-}"
} > "${tmp_dir}/payload/run.env"

cat > "${tmp_dir}/payload/run.sh" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck disable=SC1091
source "${script_dir}/run.env"
trap 'cd / && rm -rf "${REMOTE_RUN}" 2>/dev/null || true' EXIT

cd "${REMOTE_SRC}"
if [[ -s "${REMOTE_RUN}/work.patch" ]]; then
    git apply --binary --allow-empty "${REMOTE_RUN}/work.patch"
fi

read -r -a srun_flags <<< "${SRUN_FLAGS_STR}"
export CARGO_TARGET_DIR="${REMOTE_TARGET}"
export CARGO_PROFILE_DEV_DEBUG="line-tables-only"
export TRALALA_REQUIRE_SAMTOOLS="1"
if [[ -n "${ENV_PATH}" ]]; then
    export PATH="${ENV_PATH}:${PATH}"
fi
export PATH="${HOME}/.cargo/bin:${PATH}"

srun --cpus-per-task="${CPUS}" ${srun_flags[@]+"${srun_flags[@]}"} bash -euo pipefail -c '
    [[ -n "${SLURM_JOB_ID:-}" ]] || { echo "check-remote.sh: refusing to run outside Slurm allocation" >&2; exit 2; }
    cd "$1"
    ./scripts/check.sh "$2"
' _ "${REMOTE_SRC}" "${MODE}"
EOF
chmod +x "${tmp_dir}/payload/run.sh"

tar -cf - -C "${tmp_dir}/payload" . | \
    ssh -o BatchMode=yes ${SSH_OPTS[@]+"${SSH_OPTS[@]}"} "${TRALALA_BUILD_HOST}" \
        "mkdir -p '${remote_run}' '${remote_target}' && tar --no-same-permissions -xf - -C '${remote_run}' && bash '${remote_run}/run.sh'"
