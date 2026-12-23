#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
CASE_DIR="${REGRESSION_ROOT}/main"
SOLIDS4FOAM_SCRIPTS="${SCRIPT_DIR}/../../../../applications/scripts/solids4FoamScripts.sh"

if [[ -f "${SOLIDS4FOAM_SCRIPTS}" ]]; then
    source "${SOLIDS4FOAM_SCRIPTS}"
fi

# GNU sed, for the in-place edits below
solids4Foam::requireGnuSed

# ============================================================
# suctionCaission regression test
#
# Uplift of a suction caisson, poroMechanicalLaw over
# linearElasticMohrCoulombPlastic, in three dimensions. The
# test runs the first two of the ten time steps, both with
# plastic flow. The case sets stopOnError yes, so a step that
# does not converge stops the run and fails the test.
# ============================================================

END_TIME=1

# The fraction of the cells that yield in the last step, so that the test is
# known to exercise the return mapping
YIELD_MIN=0.15

# D and porePressure at the end, as the max and mean component magnitude of
# each field, written to fourteen figures. The values are OpenFOAM.com v2512's.
# In these four numbers, OpenFOAM.org 9 agrees to 1e-6 and foam-extend 4.1 to
# 4e-5; cell by cell, the pore pressure of foam-extend differs by up to 29 Pa,
# 4.7e-4 of the largest value. The cause is the leastSquares gradient of the
# pore pressure, in the non-orthogonal correction of its Laplacian, which the
# forks define differently: with a Gauss linear gradient instead, foam-extend
# agrees to 5e-6 of the largest value in every cell
REF_D_MAX=0.039982088912252
REF_D_MEAN=0.00356543583633143
REF_P_MAX=61814.056394278
REF_P_MEAN=17187.0311188127
REF_REL_TOL=1e-4

SOLVER_LOGFILE="log.solids4Foam"
ALLRUN_LOGFILE="log.Allrun"

echo "============================================================"
echo "suctionCaission regression test"
echo "To t = ${END_TIME}"
echo "============================================================"
echo

prepare_case() {
    local dir="${1:?}"

    rm -rf "${dir:?}"
    mkdir -p "${dir}"

    local item base_item
    for item in "${SCRIPT_DIR}"/*; do
        base_item=$(basename "${item}")
        if [[ "${base_item}" == "regressionTests" ]]; then
            continue
        fi
        cp -a "${item}" "${dir}/"
    done

    # Results of an earlier run of the tutorial are copied with it
    ( cd "${dir}" && ./Allclean > /dev/null 2>&1 ) || true

    # Enough digits that a comparison is about the solution rather than about
    # the last figure written
    solids4Foam::setDictEntry "${dir}/system/controlDict" \
            writePrecision 14 \
        && solids4Foam::setDictEntry "${dir}/system/controlDict" \
            endTime "${END_TIME}"
}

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
    ( cd "${CASE_DIR}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 ) || true
else
    echo "Running in check-only mode: skipping Allrun"
fi

if solids4Foam::regressionCaseSkipped "${CASE_DIR}/${ALLRUN_LOGFILE}"; then
    echo "Skipping regression checks because the tutorial skipped here"
    exit 0
fi

failures=0

# The run reached its end with every step converged
steps=$(solids4Foam::solverTimes "${CASE_DIR}/${SOLVER_LOGFILE}" | wc -l)
converged=$(grep -c ": Converged - p and D tolerances met" \
    "${CASE_DIR}/${SOLVER_LOGFILE}" || true)
latest=$(solids4Foam::latestTime "${CASE_DIR}")

if grep -q "^End" "${CASE_DIR}/${SOLVER_LOGFILE}" \
    && [[ "${latest}" == "${END_TIME}" ]] \
    && (( steps > 0 && steps == converged ))
then
    echo "PASS: all $(( steps )) steps converged"
else
    echo "FAIL: ${converged} of $(( steps )) steps converged, and the case" \
        "stopped at '${latest}'"
    echo "Regression test FAILED"
    exit 1
fi

# Plastic flow
yielded=$(solids4Foam::internalFieldValues "${CASE_DIR}/${latest}/activeYield" \
    | awk '{n++; if ($1 > 0.5) y++} END {if (n > 0) printf "%.4g", y/n}')

if awk "BEGIN {exit !(${yielded:-0} >= ${YIELD_MIN})}"; then
    echo "PASS: ${yielded} of the cells yield in the last step"
else
    echo "FAIL: ${yielded:-no} of the cells yield in the last step, expected" \
        "at least ${YIELD_MIN}"
    failures=$((failures + 1))
fi

solids4Foam::checkFieldNorms "D at t = ${latest}" \
    "${CASE_DIR}/${latest}/D" "${REF_D_MAX}" "${REF_D_MEAN}" "${REF_REL_TOL}" \
    || failures=$((failures + 1))
solids4Foam::checkFieldNorms "porePressure at t = ${latest}" \
    "${CASE_DIR}/${latest}/porePressure" "${REF_P_MAX}" "${REF_P_MEAN}" \
    "${REF_REL_TOL}" || failures=$((failures + 1))

# The norms above are of magnitudes. The uplift is positive and the pore
# pressure is a suction
solids4Foam::checkFieldExtreme "D at t = ${latest}" \
    "${CASE_DIR}/${latest}/D" max "${REF_D_MAX}" "${REF_REL_TOL}" \
    || failures=$((failures + 1))
solids4Foam::checkFieldExtreme "porePressure at t = ${latest}" \
    "${CASE_DIR}/${latest}/porePressure" min "-${REF_P_MAX}" \
    "${REF_REL_TOL}" || failures=$((failures + 1))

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
