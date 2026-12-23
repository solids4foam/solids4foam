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

# ============================================================
# taylorCouetteFlow regression test
# Checks that the tutorial converges, the unit tests of the curved boundary
# geometry on its mesh, that the k = 3 residual reproduces the rigid rotation
# to round-off, and the k = 3 Taylor-Couette L2 errors on 160 and 640 cells.
# These two meshes are not yet in the asymptotic range, so the errors are
# compared with references rather than orders
# ============================================================

# Relative tolerance of the Taylor-Couette L2 errors
HO_RELTOL=0.01

ALLRUN_LOGFILE="log.Allrun"
SOLVER_LOGFILE="log.solids4Foam"

echo "============================================================"
echo "taylorCouetteFlow regression test"
echo "The case converges, the rigid rotation is reproduced to round-off,"
echo "and the k = 3 Taylor-Couette L2 errors match the references to"
echo "${HO_RELTOL} (relative)"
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
    ( cd "${CASE_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
    ( cd "${CASE_DIR}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 )
else
    echo "Running in check-only mode: skipping Allclean and Allrun"
fi

if solids4Foam::regressionCaseSkipped "${CASE_DIR}/${ALLRUN_LOGFILE}"; then
    echo "Skipping regression checks because the tutorial skipped in this environment"
    exit 0
fi

failures=0

# ------------------------------------------------------------
# The tutorial converges to the steady solution
# ------------------------------------------------------------

if [[ ! -f "${CASE_DIR}/${SOLVER_LOGFILE}" ]]; then
    echo "FAIL: Could not find ${SOLVER_LOGFILE}"
    exit 1
fi

if grep -q "Nonlinear solve converged" "${CASE_DIR}/${SOLVER_LOGFILE}" \
    && [[ "$(solids4Foam::latestTime "${CASE_DIR}")" == "1" ]]
then
    echo "PASS: the Newton solve converged and wrote t = 1"
else
    echo "FAIL: the Newton solve did not converge; see ${SOLVER_LOGFILE}"
    failures=$((failures + 1))
fi

# ------------------------------------------------------------
# Unit tests of the curved boundary geometry, on the mesh of the tutorial
# ------------------------------------------------------------

run_unit_test() {
    local test_app="$1"
    local log_file="${CASE_DIR}/log.${test_app}"

    if ! command -v "${test_app}" > /dev/null 2>&1; then
        echo "SKIP: ${test_app} is not available"
        return 0
    fi

    if [ "$CHECK_ONLY" = false ]; then
        ( cd "${CASE_DIR}" && "${test_app}" > "${log_file}" 2>&1 ) || true
    fi

    if grep -q "^${test_app} PASSED" "${log_file}" 2>/dev/null; then
        echo "PASS: ${test_app}"
    else
        echo "FAIL: ${test_app}; see ${log_file}"
        failures=$((failures + 1))
    fi
}

run_unit_test Test-curvedPatchGeometry
run_unit_test Test-curvedBoundaryGeometry

# ------------------------------------------------------------
# Verification checks, which need python3
# ------------------------------------------------------------

csv="${CASE_DIR}/verification/postProcessing/taylor_couette_errors.csv"
exactness_log="${CASE_DIR}/log.exactness"
order_log="${CASE_DIR}/log.order"

skipped=""
if ! command -v python3 > /dev/null 2>&1; then
    echo "SKIP: verification checks, python3 is not available"
    skipped=" (verification checks skipped: python3 is not available)"
else
    # The rigid rotation: k = 3, levels 1 to 3, below 1e-9
    if [ "$CHECK_ONLY" = false ]; then
        (
            cd "${CASE_DIR}" \
         && ./verification/Allverify --studies exactness \
                > "${exactness_log}" 2>&1
        ) || true
    fi

    if grep -q '^Overall result: PASSED' "${exactness_log}" 2>/dev/null
    then
        echo "PASS: the rigid rotation is reproduced to round-off"
    else
        echo "FAIL: rigid rotation exactness check; see ${exactness_log}"
        failures=$((failures + 1))
    fi

    # The Taylor-Couette flow with exact wall data: k = 3 on levels 2 and
    # 3. The order check of the study needs finer meshes, so its overall
    # result is not used here
    if [ "$CHECK_ONLY" = false ]; then
        rm -f "${csv}"
        (
            cd "${CASE_DIR}" \
         && ./verification/Allverify --studies order --configs k3 \
                --levels 2 3 > "${order_log}" 2>&1
        ) || true
    fi

    check_relative() {
        local name="$1" value="$2" reference="$3"
        if [[ -n "${value}" ]] && awk "BEGIN {
            d = (${value} - ${reference})/${reference}
            exit !(d <= ${HO_RELTOL} && d >= -${HO_RELTOL})
        }"; then
            printf "PASS: %s = %.6g (reference %.6g)\n" \
                "${name}" "${value}" "${reference}"
        else
            printf "FAIL: %s = %s (reference %.6g)\n" \
                "${name}" "${value:-missing}" "${reference}"
            failures=$((failures + 1))
        fi
    }

    # One "level U_L2 p_L2" reference per mesh level
    for reference in \
        "2 3.80659e-03 1.88967e-04" \
        "3 2.09935e-04 1.97031e-05"
    do
        IFS=' ' read -r level u_ref p_ref <<< "${reference}"
        u=""
        p=""
        if [[ -f "${csv}" ]]; then
            IFS=' ' read -r u p <<< "$(awk -F, -v level="${level}" '
                {sub(/\r$/, "")}
                NR == 1 {for (i = 1; i <= NF; i++) col[$i] = i; next}
                $col["study"] == "order" && $col["config"] == "k3" \
                    && $col["level"] == level {
                    print $col["U_L2"], $col["p_L2"]
                }
            ' "${csv}")"
        fi
        check_relative "Taylor-Couette k3 level ${level} U L2" "${u:-}" \
            "${u_ref}"
        check_relative "Taylor-Couette k3 level ${level} p L2" "${p:-}" \
            "${p_ref}"
    done
fi

# Clean case again
if [ "$CHECK_ONLY" = false ]; then
    ( cd "${CASE_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
fi

echo
if (( failures == 0 )); then
    echo "============================================================"
    echo "Regression test PASSED${skipped}"
    echo "============================================================"
    exit 0
else
    echo "============================================================"
    echo "Regression test FAILED (${failures} checks)"
    echo "============================================================"
    exit 1
fi
