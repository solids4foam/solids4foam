#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
CASE_DIR="${REGRESSION_ROOT}/main"
NOT_FINITE_DIR="${REGRESSION_ROOT}/notFinite"

source "${SCRIPT_DIR}/../../../../applications/scripts/solids4FoamScripts.sh"

# ============================================================
# patchTest regression test
# Checks that the patch-test error remains small, and that a solution that is
# not finite stops the run
# ============================================================

# ------------------------------------------------------------
# Regression tolerances
# ------------------------------------------------------------

EPS_MIN=5e-6
EPS_MAX=1e-5
SIGMA_MIN=1e6
SIGMA_MAX=2e6

# Log files
SOLVER_LOGFILE="log.solids4Foam"
ALLRUN_LOGFILE="log.Allrun"

echo "============================================================"
echo "patchTest regression test"
echo "Max epsilonEq in [${EPS_MIN}, ${EPS_MAX}]"
echo "Max sigmaEq   in [${SIGMA_MIN}, ${SIGMA_MAX}]"
echo "============================================================"
echo

prepare_case() {
    local CASE_DIR="$1"
    rm -rf "${CASE_DIR}"
    mkdir -p "${CASE_DIR}"

    for item in "${SCRIPT_DIR}"/*; do
        base_item=$(basename "${item}")
        if [[ "${base_item}" == "regressionTests" ]]; then
            continue
        fi
        cp -a "${item}" "${CASE_DIR}/"
    done
}

# Overflow, with stopOnError off and without floating point exception trapping,
# which would stop the run before the check
run_not_finite_case() {
    prepare_case "${NOT_FINITE_DIR}"
    sed -i.bak 's/(1e-6 4e-6 0)/(1e200 4e-6 0)/' "${NOT_FINITE_DIR}/0/D"
    solids4Foam::setDictEntry "${NOT_FINITE_DIR}/constant/solidProperties" \
        nCorrectors 3
    solids4Foam::setDictEntry "${NOT_FINITE_DIR}/constant/solidProperties" \
        stopOnError no nCorrectors
    (
        unset FOAM_SIGFPE
        if [[ "$(solids4Foam::foamFlavour)" == "com" ]]; then
            export FOAM_SIGFPE=false
        fi
        cd "${NOT_FINITE_DIR}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1
    ) || true
}

# ------------------------------------------------------------
# Clean & run case
# ------------------------------------------------------------

CHECK_ONLY=false

for arg in "$@"; do
    case "$arg" in
        --check-only|--no-run)
            CHECK_ONLY=true
            ;;
        *)
            ;;
    esac
done

if [ "$CHECK_ONLY" = false ]; then
    prepare_case "${CASE_DIR}"
    ( cd "${CASE_DIR}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 )
    run_not_finite_case
else
    echo "Running in check-only mode: skipping Allclean and Allrun"
fi

# ------------------------------------------------------------
# Extract helpers
# ------------------------------------------------------------

extract_max_epsilon() {
    grep "Max epsilonEq" "${CASE_DIR}/${SOLVER_LOGFILE}" \
        | tail -n 1 \
        | awk '{print $NF}'
}

extract_max_sigma() {
    grep "Max sigmaEq (von Mises stress)" "${CASE_DIR}/${SOLVER_LOGFILE}" \
        | tail -n 1 \
        | awk '{print $NF}'
}

# ------------------------------------------------------------
# Extract values
# ------------------------------------------------------------

epsilon=$(extract_max_epsilon)
sigma=$(extract_max_sigma)

if [[ -z "${epsilon}" || -z "${sigma}" ]]; then
    echo "FAIL: Could not extract one or more regression quantities"
    exit 1
fi

# ------------------------------------------------------------
# Checks
# ------------------------------------------------------------

failures=0

if awk "BEGIN {exit !(${epsilon} >= ${EPS_MIN} && ${epsilon} <= ${EPS_MAX})}"; then
    printf "PASS: Max epsilonEq = %.6g\n" "${epsilon}"
else
    printf "FAIL: Max epsilonEq = %.6g\n" "${epsilon}"
    failures=$((failures + 1))
fi

if awk "BEGIN {exit !(${sigma} >= ${SIGMA_MIN} && ${sigma} <= ${SIGMA_MAX})}"; then
    printf "PASS: Max sigmaEq = %.6g\n" "${sigma}"
else
    printf "FAIL: Max sigmaEq = %.6g\n" "${sigma}"
    failures=$((failures + 1))
fi

if grep -q "is not finite" "${NOT_FINITE_DIR}/${SOLVER_LOGFILE}" 2> /dev/null \
    && ! grep -q "^End" "${NOT_FINITE_DIR}/${SOLVER_LOGFILE}"
then
    echo "PASS: a solution that is not finite stops the run"
else
    echo "FAIL: a solution that is not finite does not stop the run"
    failures=$((failures + 1))
fi

# Clean case again
if [ "$CHECK_ONLY" = false ]; then
    ( cd "${CASE_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
fi

echo
if (( failures == 0 )); then
    echo "============================================================"
    echo "Regression test PASSED"
    echo "============================================================"
    exit 0
else
    echo "============================================================"
    echo "Regression test FAILED (${failures} checks)"
    echo "============================================================"
    exit 1
fi
