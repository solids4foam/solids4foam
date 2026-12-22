#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
SOLIDS4FOAM_SCRIPTS="${SCRIPT_DIR}/../../../../applications/scripts/solids4FoamScripts.sh"

if [[ -f "${SOLIDS4FOAM_SCRIPTS}" ]]; then
    source "${SOLIDS4FOAM_SCRIPTS}"
fi

# ============================================================
# narrowTmember regression test
# Runs the petscSnes (default) and segregated variants and checks the
# final solver extrema reported in the log.
# ============================================================

SIGMA_MIN=1.3e7
SIGMA_MAX=1.7e7

SOLVER_LOGFILE="log.solids4Foam"
ALLRUN_LOGFILE="log.Allrun"

echo "============================================================"
echo "narrowTmember regression test"
echo "Max sigmaEq in [${SIGMA_MIN}, ${SIGMA_MAX}]"
echo "============================================================"
echo

prepare_case() {
    local CASE_DIR="$1"
    local item base_item

    rm -rf "${CASE_DIR}"
    mkdir -p "${CASE_DIR}"

    for item in "${SCRIPT_DIR}"/*; do
        base_item=$(basename "${item}")
        if [[ "${base_item}" == "regressionTests" ]]; then
            continue
        fi
        cp -a "${item}" "${CASE_DIR}/"
    done

    solids4Foam::restoreCaseVariantInCopy "${SCRIPT_DIR}" "${CASE_DIR}"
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

if [ "$CHECK_ONLY" = true ]; then
    echo "Running in check-only mode: skipping Allclean and Allrun"
fi

extract_max_sigma() {
    # A missing solver log or a log without the expected line is reported as an
    # empty result, so that the check below can fail with a clear message
    { grep "Max sigmaEq (von Mises stress)" "$1" 2> /dev/null || true; } \
        | tail -n 1 \
        | awk '{print $NF}'
}

failures=0

run_and_check() {
    local variant="$1"
    local case_dir="${REGRESSION_ROOT}/${variant}"
    local sigma

    if [ "$CHECK_ONLY" = false ]; then
        prepare_case "${case_dir}"
        ( cd "${case_dir}" && ./Allclean > /dev/null 2>&1 ) || true
        if ! ( cd "${case_dir}" \
            && ./Allrun "${variant}" > "${ALLRUN_LOGFILE}" 2>&1 )
        then
            echo "FAIL [${variant}]: Allrun failed" \
                "(see ${case_dir}/${ALLRUN_LOGFILE})"
            failures=$((failures + 1))
            return 0
        fi
    fi

    # A skip is only valid if the tutorial declared one in the Allrun log.
    # Anything else that leaves the expected output missing is a failure.
    if solids4Foam::regressionCaseSkipped "${case_dir}/${ALLRUN_LOGFILE}"; then
        echo "SKIP [${variant}]: the tutorial skipped in this environment"
        return 0
    fi

    sigma=$(extract_max_sigma "${case_dir}/${SOLVER_LOGFILE}")

    if [[ -z "${sigma}" ]]; then
        echo "FAIL [${variant}]: no 'Max sigmaEq' line was found in"
        echo "      ${case_dir}/${SOLVER_LOGFILE}"
        echo "      and the tutorial did not declare a skip"
        echo "      (see ${case_dir}/${ALLRUN_LOGFILE})"
        failures=$((failures + 1))
        return 0
    fi

    if awk "BEGIN {exit !(${sigma} >= ${SIGMA_MIN} && ${sigma} <= ${SIGMA_MAX})}"
    then
        printf "PASS [%s]: Max sigmaEq = %.6g\n" "${variant}" "${sigma}"
    else
        printf "FAIL [%s]: Max sigmaEq = %.6g\n" "${variant}" "${sigma}"
        failures=$((failures + 1))
    fi

    if [ "$CHECK_ONLY" = false ]; then
        ( cd "${case_dir}" && ./Allclean > /dev/null 2>&1 ) || true
    fi
}

run_and_check petscSnes
run_and_check segregated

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
