#!/usr/bin/env bash
# Fail-closed remote cluster gate runner: builds BASE and CAND with portable x86-64-v2 + cram
# on a compute node (isolated per-run CARGO_TARGET_DIR), then runs tools/gate/gate.sbatch.
# Defaults to SPLIT=train (chr1-18). SPLIT=holdout is hard-blocked unless
# UNLOCK_TIER_C_RELEASE_SCORE=1 is explicitly set in the environment.
#   CLUSTER_ENV=/path/to/cluster.env scripts/cluster/gate-remote.sh [BASE_REF] [CAND_REF]
set -euo pipefail

die() { echo "gate-remote.sh: $*" >&2; exit 2; }

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ENV_FILE="${CLUSTER_ENV:-${XDG_CONFIG_HOME:-${HOME}/.config}/tralala/cluster.env}"
if [[ -f "${ENV_FILE}" ]]; then
    # shellcheck disable=SC1090
    source "${ENV_FILE}"
fi

default_base_ref() {
    git -C "${ROOT_DIR}" describe --tags --abbrev=0 --match 'v[0-9]*' 2>/dev/null || printf '%s\n' 'v0.8.0'
}

BASE_REF="${1:-${BASE:-$(default_base_ref)}}"
CAND_REF="${2:-${CAND:-HEAD}}"
SPLIT="${SPLIT:-train}"

case "${SPLIT}" in
    train) ;;
    holdout)
        if [[ "${UNLOCK_TIER_C_RELEASE_SCORE:-0}" != "1" ]]; then
            die "SPLIT=holdout is hard-blocked; set UNLOCK_TIER_C_RELEASE_SCORE=1 for pre-release aggregate scoring only"
        fi
        ;;
    *) die "invalid SPLIT=${SPLIT} (expected train or holdout)" ;;
esac

if [[ "${CAND_REF}" == "HEAD" ]]; then
    untracked="$(git -C "${ROOT_DIR}" ls-files --others --exclude-standard)"
    if [[ -n "${untracked}" ]]; then
        die $'untracked non-ignored files would be omitted from remote candidate archive (git add or remove first):\n'"${untracked}"
    fi
fi

: "${TRALALA_GATE_HOST:?set TRALALA_GATE_HOST (see scripts/cluster/env.example)}"
: "${TRALALA_BENCH_ROOT:?set TRALALA_BENCH_ROOT (see scripts/cluster/env.example)}"
: "${TRALALA_GATE_REF:?set TRALALA_GATE_REF (see scripts/cluster/env.example)}"
: "${TRALALA_GATE_CATALOG:?set TRALALA_GATE_CATALOG (see scripts/cluster/env.example)}"

FASTQ1="${FASTQ1:-${TRALALA_GATE_FASTQ1:-}}"
FASTQ2="${FASTQ2:-${TRALALA_GATE_FASTQ2:-}}"
if [[ -n "${FASTQ2}" && -z "${FASTQ1}" ]]; then
    die "FASTQ2 requires FASTQ1"
fi
if [[ -z "${FASTQ1}" ]]; then
    : "${TRALALA_GATE_BAM:?set TRALALA_GATE_BAM or FASTQ1 (see scripts/cluster/env.example)}"
fi

SIM_DIR="${TRALALA_SIM_DIR:-${ROOT_DIR}/../tralala-sim}"
for f in _common.py wgsdiff.py gate.sbatch; do
    [[ -r "${SIM_DIR}/tools/gate/${f}" ]] || die "missing ${SIM_DIR}/tools/gate/${f} (set TRALALA_SIM_DIR)"
done

BASE_SHA="$(git -C "${ROOT_DIR}" rev-parse --short=12 "${BASE_REF}^{commit}")" || die "unknown BASE_REF=${BASE_REF}"
CAND_SHA="$(git -C "${ROOT_DIR}" rev-parse --short=12 "${CAND_REF}^{commit}")" || die "unknown CAND_REF=${CAND_REF}"

tmp_dir="$(mktemp -d)"
trap 'rm -rf "${tmp_dir}"' EXIT

cand_patch="${tmp_dir}/cand.patch"
: > "${cand_patch}"
if [[ "${CAND_REF}" == "HEAD" ]]; then
    git -C "${ROOT_DIR}" diff --binary HEAD > "${cand_patch}"
    if [[ -s "${cand_patch}" ]]; then
        patch_hash="$(sha256sum "${cand_patch}" | cut -c1-8)"
        CAND_SHA="${CAND_SHA}-dirty-${patch_hash}"
    fi
fi

mkdir -p "${tmp_dir}/bundle/gate"
cp "${SIM_DIR}/tools/gate/_common.py" "${SIM_DIR}/tools/gate/wgsdiff.py" "${SIM_DIR}/tools/gate/gate.sbatch" "${tmp_dir}/bundle/gate/"
chmod +x "${tmp_dir}/bundle/gate/gate.sbatch"
git -C "${ROOT_DIR}" archive --format=tar.gz "${BASE_REF}" > "${tmp_dir}/bundle/base.tgz"
if [[ "${BASE_SHA}" != "${CAND_SHA}" ]]; then
    git -C "${ROOT_DIR}" archive --format=tar.gz "${CAND_REF}" > "${tmp_dir}/bundle/cand.tgz"
    cp "${cand_patch}" "${tmp_dir}/bundle/cand.patch"
fi

read -r -a SSH_OPTS <<< "${TRALALA_GATE_SSH_OPTS:-}"
GATE_SCRATCH="${TRALALA_GATE_SCRATCH:-${TRALALA_BENCH_ROOT}/gate-runs}"
AUDIT_LOG="${TRALALA_HOLDOUT_AUDIT_LOG:-${GATE_SCRATCH}/holdout_audit.log}"
RUN_ID="$(date -u +%Y%m%dT%H%M%SZ)-${BASE_SHA}-vs-${CAND_SHA}-$$"
REMOTE_RUN="${GATE_SCRATCH}/${RUN_ID}"

{
    printf 'run_dir=%q\n' "${REMOTE_RUN}"
    printf 'base_sha=%q\n' "${BASE_SHA}"
    printf 'cand_sha=%q\n' "${CAND_SHA}"
    printf 'split=%q\n' "${SPLIT}"
    printf 'ref=%q\n' "${TRALALA_GATE_REF}"
    printf 'bam=%q\n' "${TRALALA_GATE_BAM:-}"
    printf 'fastq1=%q\n' "${FASTQ1}"
    printf 'fastq2=%q\n' "${FASTQ2}"
    printf 'catalog=%q\n' "${TRALALA_GATE_CATALOG}"
    printf 'cat_fmt=%q\n' "${TRALALA_GATE_CATALOG_FORMAT:-trgt}"
    printf 'sex=%q\n' "${TRALALA_GATE_SEX:-XY}"
    printf 'audit_log=%q\n' "${AUDIT_LOG}"
    printf 'unlock=%q\n' "${UNLOCK_TIER_C_RELEASE_SCORE:-0}"
    printf 'sbatch_flags_str=%q\n' "${TRALALA_SBATCH_FLAGS:-}"
    printf 'rustup_home=%q\n' "${TRALALA_GATE_RUSTUP_HOME:-}"
    printf 'cargo_home=%q\n' "${TRALALA_GATE_CARGO_HOME:-}"
    printf 'env_path=%q\n' "${TRALALA_GATE_ENV_PATH:-}"
    printf 'cpus=%q\n' "${CPUS:-16}"
} > "${tmp_dir}/bundle/gate.env"

ssh -o BatchMode=yes ${SSH_OPTS[@]+"${SSH_OPTS[@]}"} "${TRALALA_GATE_HOST}" "mkdir -p '${REMOTE_RUN}'"
tar -cf - -C "${tmp_dir}/bundle" . | \
    ssh -o BatchMode=yes ${SSH_OPTS[@]+"${SSH_OPTS[@]}"} "${TRALALA_GATE_HOST}" "tar -xf - -C '${REMOTE_RUN}'"

remote_rc=0
ssh -o BatchMode=yes ${SSH_OPTS[@]+"${SSH_OPTS[@]}"} "${TRALALA_GATE_HOST}" \
    "bash -s -- '${REMOTE_RUN}/gate.env'" <<'REMOTE_EOF' || remote_rc=$?
set -euo pipefail
# shellcheck disable=SC1090
source "$1"

read -r -a sbatch_flags <<< "${sbatch_flags_str}"
mkdir -p "${run_dir}/bin" "${run_dir}/logs"

build_one() {
    local label="$1" sha="$2" tgz="$3" patch="${4:-}"
    local src="${run_dir}/src-${label}"
    local tgt="${run_dir}/target-${label}"
    local bin="${run_dir}/bin/tralala-${label}-${sha}"
    local bscript="${run_dir}/build-${label}.sbatch"
    cat > "${bscript}" <<EOF
#!/usr/bin/env bash
set -euo pipefail
[[ -n "\${SLURM_JOB_ID:-}" ]] || { echo "gate-remote: build must run inside Slurm" >&2; exit 2; }
${rustup_home:+export RUSTUP_HOME="${rustup_home}"}
${cargo_home:+export CARGO_HOME="${cargo_home}"}
export PATH="${env_path:+${env_path}:}${cargo_home:+${cargo_home}/bin:}\${HOME}/.cargo/bin:\${PATH}"
export CARGO_TARGET_DIR="${tgt}"
export RUSTFLAGS="-C target-cpu=x86-64-v2"
rm -rf "${src}" "${tgt}"
mkdir -p "${src}" "${tgt}"
tar -xzf "${tgz}" -C "${src}"
if [[ -n "${patch}" && -s "${patch}" ]]; then
    (cd "${src}" && git apply --binary --allow-empty "${patch}")
fi
cd "${src}"
cargo build --release --locked -p tralala-cli --features tralala-cli/cram -j "\${SLURM_CPUS_PER_TASK:-${cpus}}"
cp "${tgt}/release/tralala" "${bin}"
rm -rf "${src}" "${tgt}"
EOF
    chmod +x "${bscript}"
    if ! sbatch --wait ${sbatch_flags[@]+"${sbatch_flags[@]}"} -J "trl-bld-${label}" -c "${cpus}" --mem=32G -t 1:00:00 \
        -o "${run_dir}/logs/build-${label}-%j.log" "${bscript}"; then
        tail -n 30 "${run_dir}/logs/build-${label}-"*.log >&2 2>/dev/null || true
        echo "gate-remote: build ${label} failed" >&2
        exit 2
    fi
    [[ -x "${bin}" ]] || { echo "gate-remote: missing built binary ${bin}" >&2; exit 2; }
}

build_one base "${base_sha}" "${run_dir}/base.tgz"
base_bin="${run_dir}/bin/tralala-base-${base_sha}"
if [[ "${base_sha}" == "${cand_sha}" ]]; then
    cand_bin="${run_dir}/bin/tralala-cand-${cand_sha}"
    cp "${base_bin}" "${cand_bin}"
else
    build_one cand "${cand_sha}" "${run_dir}/cand.tgz" "${run_dir}/cand.patch"
    cand_bin="${run_dir}/bin/tralala-cand-${cand_sha}"
fi

gate_out="${run_dir}/out"
gate_log="${run_dir}/logs/gate.log"
set +e
if [[ -n "${fastq1}" ]]; then
    fq_script="${run_dir}/gate/fastq-gate.sbatch"
    cat > "${fq_script}" <<'FQ_EOF'
#!/usr/bin/env bash
#SBATCH -J trl-fq-gate
#SBATCH -c 16
#SBATCH --mem=48G
#SBATCH -t 2:00:00
set -euo pipefail
die() { echo "fastq-gate.sbatch: $*" >&2; exit 2; }
for var in BASE_BIN CAND_BIN BASE_SHA CAND_SHA OUT REF FASTQ1 CATALOG WGSDIFF; do
    [[ -n "${!var:-}" ]] || die "missing required env var: ${var}"
done
[[ ! -e "${OUT}" ]] || die "refusing existing OUT=${OUT}"
[[ -r "${FASTQ1}" ]] || die "FASTQ1 not readable: ${FASTQ1}"
[[ -z "${FASTQ2:-}" || -r "${FASTQ2}" ]] || die "FASTQ2 not readable: ${FASTQ2}"
case "${SPLIT:-train}" in
    train) CHRM_RE='^(chr)?([1-9]|1[0-8])\t' ;;
    holdout)
        [[ "${UNLOCK_TIER_C_RELEASE_SCORE:-0}" == "1" ]] || die "SPLIT=holdout is locked"
        CHRM_RE='^(chr)?(19|20|21|22|X)\t' ;;
    *) die "unknown SPLIT=${SPLIT:-}" ;;
esac
base_hash="$(sha256sum "${BASE_BIN}" | awk '{print $1}')"
cand_hash="$(sha256sum "${CAND_BIN}" | awk '{print $1}')"
if [[ "${BASE_SHA}" != "${CAND_SHA}" && "${base_hash}" == "${cand_hash}" ]]; then
    die "distinct SHAs yielded identical binary hash ${base_hash}"
fi
mkdir -p "${OUT}/base" "${OUT}/cand"
split_cat="${OUT}/catalog.${SPLIT}.bed"
awk -v re="${CHRM_RE}" '/^#/ || $0 ~ re' "${CATALOG}" > "${split_cat}"
(( $(grep -cv '^#' "${split_cat}" || true) > 0 )) || die "split=${SPLIT} produced 0 loci"
run_fq() {
    local label="$1" bin="$2" dir="${OUT}/$1" t0="${SECONDS}" rc=0
    local -a fq_args=(--fastq "${FASTQ1}")
    [[ -z "${FASTQ2:-}" ]] || fq_args+=(--fastq2 "${FASTQ2}")
    "${bin}" call "${fq_args[@]}" -f "${REF}" -c "${split_cat}" --catalog-format "${CATALOG_FORMAT:-trgt}" \
        --sex "${SEX:-XY}" -t "${CPUS:-16}" -o "${dir}/calls.vcf" --tsv "${dir}/calls.tsv" \
        2> "${dir}/stderr.log" || rc=$?
    echo "${label} rc=${rc} wall=$((SECONDS - t0))s"
    if (( rc != 0 )) || ! grep -q '^#CHROM' "${dir}/calls.vcf" 2>/dev/null; then
        tail -n 5 "${dir}/stderr.log" >&2 || true
        die "${label} caller failed or produced empty VCF (rc=${rc})"
    fi
}
run_fq base "${BASE_BIN}"
run_fq cand "${CAND_BIN}"
set +e
diff_out="$(python3 -I "${WGSDIFF}" "${OUT}/base/calls.vcf" "${OUT}/cand/calls.vcf")"
diff_rc=$?
set -e
printf '%s\n' "${diff_out}" | tee "${OUT}/wgsdiff.txt"
printf '%d\n' "${diff_rc}" > "${OUT}/exit_code"
if [[ "${SPLIT}" == "holdout" ]]; then
    audit_log="${AUDIT_LOG:-$(dirname "${OUT}")/holdout_audit.log}"
    mkdir -p "$(dirname "${audit_log}")"
    verdict="$(printf '%s\n' "${diff_out}" | tail -n 1)"
    printf '%s\tsplit=%s\tbase=%s\tcand=%s\tout=%s\trc=%d\t%s\n' \
        "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "${SPLIT}" "${BASE_SHA}" "${CAND_SHA}" "${OUT}" "${diff_rc}" "${verdict}" \
        >> "${audit_log}"
fi
exit "${diff_rc}"
FQ_EOF
    chmod +x "${fq_script}"
    sbatch --wait ${sbatch_flags[@]+"${sbatch_flags[@]}"} -c "${cpus}" -o "${gate_log}" \
        --export="ALL,BASE_BIN=${base_bin},CAND_BIN=${cand_bin},BASE_SHA=${base_sha},CAND_SHA=${cand_sha},OUT=${gate_out},REF=${ref},FASTQ1=${fastq1},FASTQ2=${fastq2},CATALOG=${catalog},CATALOG_FORMAT=${cat_fmt},SEX=${sex},SPLIT=${split},WGSDIFF=${run_dir}/gate/wgsdiff.py,AUDIT_LOG=${audit_log},UNLOCK_TIER_C_RELEASE_SCORE=${unlock},CPUS=${cpus}" \
        "${fq_script}"
    rc=$?
else
    sbatch --wait ${sbatch_flags[@]+"${sbatch_flags[@]}"} -c "${cpus}" -o "${gate_log}" \
        --export="ALL,BASE_BIN=${base_bin},CAND_BIN=${cand_bin},BASE_SHA=${base_sha},CAND_SHA=${cand_sha},OUT=${gate_out},REF=${ref},BAM=${bam},CATALOG=${catalog},CATALOG_FORMAT=${cat_fmt},SEX=${sex},SPLIT=${split},WGSDIFF=${run_dir}/gate/wgsdiff.py,AUDIT_LOG=${audit_log},UNLOCK_TIER_C_RELEASE_SCORE=${unlock},CPUS=${cpus}" \
        "${run_dir}/gate/gate.sbatch"
    rc=$?
fi
set -e
if [[ -r "${gate_out}/exit_code" ]]; then
    rc="$(cat "${gate_out}/exit_code")"
fi

if [[ "${split}" == "holdout" ]]; then
    # Aggregate-only output on holdout
    if [[ -r "${gate_out}/wgsdiff.txt" ]]; then
        cat "${gate_out}/wgsdiff.txt"
    else
        tail -n 20 "${gate_log}" >&2 || true
    fi
else
    cat "${gate_log}" 2>/dev/null || true
fi
exit "${rc}"
REMOTE_EOF

exit "${remote_rc}"
