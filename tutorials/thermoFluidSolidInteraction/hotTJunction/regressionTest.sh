#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
CASE_DIR="${REGRESSION_ROOT}/main"
SOLIDS4FOAM_SCRIPTS="${SCRIPT_DIR}/../../../applications/scripts/solids4FoamScripts.sh"

if [[ -f "${SOLIDS4FOAM_SCRIPTS}" ]]; then
    source "${SOLIDS4FOAM_SCRIPTS}"
fi

# GNU sed, for the in-place edits below
solids4Foam::requireGnuSed

# ============================================================
# hotTJunction regression test
# Uses the fsiConvergenceData output as a cheap coupling check.
# ============================================================

# ------------------------------------------------------------
# Regression tolerances
# ------------------------------------------------------------

# 7 before thermalLinGeomSolid moved to rTol (#606). The old check stopped the
# solid early: at solutionTolerance 1e-10 the old code also takes 8, as the new
# code does at every rTol from 1e-6 to 1e-10
N_FSI_CORRECTORS=8

# Log files
SOLVER_LOGFILE="log.solids4Foam"
ALLRUN_LOGFILE="log.Allrun"
FSI_DATA="postProcessing/0/fsiConvergenceData.dat"

echo "============================================================"
echo "hotTJunction regression test"
echo "nFsiCorrectors = ${N_FSI_CORRECTORS}"
echo "============================================================"
echo

prepare_case() {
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

shorten_case() {
    local controlDict="${CASE_DIR}/system/controlDict"
    "${SOLIDS4FOAM_SED}" -i.bak 's/^endTime[[:space:]]\+0.2;/endTime         0.01;/' "${controlDict}"
    rm -f "${controlDict}.bak"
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
    prepare_case
    shorten_case
    ( cd "${CASE_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
    shorten_case
    ( cd "${CASE_DIR}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 )
else
    echo "Running in check-only mode: skipping Allclean and Allrun"
fi

if solids4Foam::regressionCaseSkipped "${CASE_DIR}/${ALLRUN_LOGFILE}"; then
    echo "Skipping regression checks because the tutorial skipped in this environment"
    exit 0
fi

# ------------------------------------------------------------
# Extract values
# ------------------------------------------------------------

if [[ ! -f "${CASE_DIR}/${FSI_DATA}" ]]; then
    echo "FAIL: Could not find ${FSI_DATA}"
    exit 1
fi

n_fsi_correctors=$(grep -v '^[[:space:]]*#' "${CASE_DIR}/${FSI_DATA}" | tail -n 1 | awk '{print $2}')

if [[ -z "${n_fsi_correctors}" ]]; then
    echo "FAIL: Could not extract nFsiCorrectors"
    exit 1
fi

# ------------------------------------------------------------
# Checks
# ------------------------------------------------------------

failures=0

if [[ "${n_fsi_correctors}" == "${N_FSI_CORRECTORS}" ]]; then
    printf "PASS: nFsiCorrectors = %.6g\n" "${n_fsi_correctors}"
else
    printf "FAIL: nFsiCorrectors = %.6g\n" "${n_fsi_correctors}"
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
