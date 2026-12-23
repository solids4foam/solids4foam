#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
CASE_DIR="${REGRESSION_ROOT}/main"
RESTART_DIR="${REGRESSION_ROOT}/restart"
MISSING_DIR="${REGRESSION_ROOT}/restartMissingChild"
SOLIDS4FOAM_SCRIPTS="${SCRIPT_DIR}/../../../../applications/scripts/solids4FoamScripts.sh"

if [[ -f "${SOLIDS4FOAM_SCRIPTS}" ]]; then
    source "${SOLIDS4FOAM_SCRIPTS}"
fi

# GNU sed, for the in-place edits below
solids4Foam::requireGnuSed

# ============================================================
# stripFooting regression test
#
# Strip footing loaded towards failure, poroMechanicalLaw over
# linearElasticMohrCoulombPlastic. The last twelve steps have
# plastic flow. The case sets stopOnError yes, so a step that
# does not converge stops the run and fails the test.
# ============================================================

END_TIME=0.38
RESTART_TIME=0.36

# The fraction of the cells that yield in the last step, so that the test is
# known to exercise the return mapping
YIELD_MIN=0.25

# D and porePressure at the end, as the max and mean component magnitude of
# each field, written to fourteen figures. The values are OpenFOAM.com v2512's;
# OpenFOAM.org 9 and foam-extend 4.1 agree to 1e-7, as every step meets rTol.
# The restarted run agrees with the uninterrupted one to about the same
REF_D_MAX=0.1131038135376
REF_D_MEAN=0.0160197116726743
REF_P_MAX=89132.762063597
REF_P_MEAN=28271.5611192841
REF_REL_TOL=1e-6
RESTART_REL_TOL=1e-6

SOLVER_LOGFILE="log.solids4Foam"
ALLRUN_LOGFILE="log.Allrun"

echo "============================================================"
echo "stripFooting regression test"
echo "To t = ${END_TIME}; restart from t = ${RESTART_TIME}"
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
    # the last figure written, and the fields a restart needs
    solids4Foam::setDictEntry "${dir}/system/controlDict" \
            writePrecision 14 \
        && solids4Foam::setDictEntry "${dir}/constant/solidProperties" \
            restart yes nCorrectors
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

# The norms above are of magnitudes. The footing settles, and the largest pore
# pressure is positive
solids4Foam::checkFieldExtreme "D at t = ${latest}" \
    "${CASE_DIR}/${latest}/D" min "-${REF_D_MAX}" "${REF_REL_TOL}" \
    || failures=$((failures + 1))
solids4Foam::checkFieldExtreme "porePressure at t = ${latest}" \
    "${CASE_DIR}/${latest}/porePressure" max "${REF_P_MAX}" \
    "${REF_REL_TOL}" || failures=$((failures + 1))

# Restart, through a composite law
#
# This is the only case where restarting exercises a law that owns history AND
# hands a child state to a sub-law that owns its own. poroMechanicalLaw keeps
# the effective stress; the Mohr-Coulomb law beneath it keeps the stress
# variation its trial stress is built on. A restart that walked only the top
# level would restore the first and quietly lose the second, and the run would
# continue and be wrong rather than stop.
#
# The last check is what makes the others mean something: deleting the CHILD's
# file alone has to stop the run. Without it this would only show that two runs
# agree, not that they agree because the child's history came back
run_restart_test() {
    local state="${CASE_DIR}/${RESTART_TIME}"

    # The child's history must actually be on disk, under a name that says
    # which sub-law owns it
    if ! ls "${state}"/*IntegrationPointTopology_effectiveStressMechanicalLaw_deltaSigma \
        > /dev/null 2>&1
    then
        echo "FAIL: restart: the sub-law's history was not written"
        return 1
    fi
    echo "PASS: restart: the sub-law's history is written under its own name"

    if [ "$CHECK_ONLY" = false ]; then
        solids4Foam::restartCase "${CASE_DIR}" "${RESTART_DIR}" \
            "${RESTART_TIME}" || return 1
    fi

    # Both fields, and the child's history, after two resumed steps
    local name failed=0
    for name in D porePressure deltaSigma; do
        solids4Foam::compareFieldFiles \
            "restart: ${name} at t = ${END_TIME} against the uninterrupted run" \
            "${CASE_DIR}/${END_TIME}/${name}" \
            "${RESTART_DIR}/${END_TIME}/${name}" \
            "${RESTART_REL_TOL}" || failed=1
    done
    (( failed == 0 )) || return 1

    # Negative control, on the child specifically
    if [ "$CHECK_ONLY" = false ]; then
        rm -rf "${MISSING_DIR:?}"
        cp -a "${RESTART_DIR}" "${MISSING_DIR}"
        # The times after the restart time, which the resumed steps wrote
        for name in $(solids4Foam::solverTimes \
            "${RESTART_DIR}/${SOLVER_LOGFILE}")
        do
            rm -rf "${MISSING_DIR:?}/${name:?}"
        done
        rm -f "${MISSING_DIR:?}/${RESTART_TIME:?}"/*IntegrationPointTopology_effectiveStressMechanicalLaw_*

        if ( cd "${MISSING_DIR}" && solids4Foam > "${SOLVER_LOGFILE}" 2>&1 )
        then
            echo "FAIL: restart: continued without the sub-law's history"
            return 1
        fi
    fi

    if grep -q "effectiveStressMechanicalLaw.*is not there" \
        "${MISSING_DIR}/${SOLVER_LOGFILE}"
    then
        echo "PASS: restart: refuses when the sub-law's history is missing"
    else
        echo "FAIL: restart: stopped, but not for the missing child history"
        return 1
    fi
}

run_restart_test || failures=$((failures + 1))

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
