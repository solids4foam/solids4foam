#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
CASE_DIR="${REGRESSION_ROOT}/main"

source "${SCRIPT_DIR}/../../../../applications/scripts/solids4FoamScripts.sh"

# ============================================================
# patchTest regression test
# Checks that the patch-test error remains small, and that a solution or a
# residual that is not finite stops the run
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

# Prepare a case that overflows, with stopOnError off, for
# run_not_finite_case
prepare_not_finite_case() {
    local dir="$1"
    prepare_case "${dir}"
    solids4Foam::setDictEntry "${dir}/constant/solidProperties" nCorrectors 3
    solids4Foam::setDictEntry "${dir}/constant/solidProperties" \
        stopOnError no nCorrectors
}

# Run without floating point exception trapping, which would stop the run
# before the check
run_not_finite_case() {
    (
        unset FOAM_SIGFPE
        if [[ "$(solids4Foam::foamFlavour)" == "com" ]]; then
            export FOAM_SIGFPE=false
        fi
        cd "$1" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1
    ) || true
}

# The solution overflows, as a boundary value is too large
SOLUTION_DIR="${REGRESSION_ROOT}/notFiniteSolution"

# The source of the equation is not finite, as rho*g overflows, so the
# residual is not a number
RESIDUAL_DIR="${REGRESSION_ROOT}/notFiniteResidual"

run_not_finite_cases() {
    prepare_not_finite_case "${SOLUTION_DIR}"
    sed -i.bak 's/(1e-6 4e-6 0)/(1e200 4e-6 0)/' "${SOLUTION_DIR}/0/D"
    run_not_finite_case "${SOLUTION_DIR}"

    prepare_not_finite_case "${RESIDUAL_DIR}"
    sed -i.bak 's/( 0 0 0 )/( 1e200 0 0 )/' "${RESIDUAL_DIR}/constant/g"
    sed -i.bak 's/ 7854;/ 1e200;/' \
        "${RESIDUAL_DIR}/constant/mechanicalProperties"
    run_not_finite_case "${RESIDUAL_DIR}"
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
    run_not_finite_cases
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

# The run must stop with the expected message
check_stops() {
    local label="$1" log="$2/${SOLVER_LOGFILE}" message="$3"

    if grep -q "The ${message} is not finite" "${log}" 2> /dev/null \
        && ! grep -q "^End" "${log}"
    then
        echo "PASS: ${label} stops the run"
    else
        echo "FAIL: ${label} does not stop the run with 'The ${message} is" \
            "not finite'"
        failures=$((failures + 1))
    fi
}

# The large boundary value reaches the step norm first, except in foam-extend,
# where the residual is checked before the equation is solved
solution_norm="step norm"
if [[ "$(solids4Foam::foamFlavour)" == "foamextend" ]]; then
    solution_norm="residual norm"
fi
check_stops "a solution that is not finite" "${SOLUTION_DIR}" \
    "${solution_norm}"
check_stops "a residual that is not finite" "${RESIDUAL_DIR}" "residual norm"

# Each norm on its own, including a NaN residual with an unchanged solution,
# which meets the step tolerance
check_norm() {
    local norm="$1" message="$2"
    local log="${REGRESSION_ROOT}/log.checkConvergence.${norm}"

    # The mesh of the residual case is used, and trapping is off as above
    (
        unset FOAM_SIGFPE
        if [[ "$(solids4Foam::foamFlavour)" == "com" ]]; then
            export FOAM_SIGFPE=false
        fi
        cd "${RESIDUAL_DIR}" && Test-checkConvergence "${norm}" > "${log}" 2>&1
    ) || true

    if grep -q "${message}" "${log}"; then
        echo "PASS: checkConvergence, ${norm}: '${message}'"
    else
        echo "FAIL: checkConvergence, ${norm}: no '${message}'"
        failures=$((failures + 1))
    fi
}

status=0
solids4Foam::requireTestApp Test-checkConvergence || status=$?
if [[ "${status}" -eq 0 ]]; then
    check_norm residual "The residual norm is not finite"
    check_norm step "The step norm is not finite"
    check_norm solution "The solution norm is not finite"
    check_norm finite "Step norm relative tolerance met"
    # The residual of an equation: overflow in one component, and a large
    # source in balance, which must not stop the run
    check_norm overflow "The residual norm is not finite"
    check_norm large "Absolute residual tolerance met"
elif [[ "${status}" -ne 1 ]]; then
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
