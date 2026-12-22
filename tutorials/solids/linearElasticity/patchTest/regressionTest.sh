#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
CASE_DIR="${REGRESSION_ROOT}/main"
SOLIDS4FOAM_SCRIPTS="${SCRIPT_DIR}/../../../../applications/scripts/solids4FoamScripts.sh"

source "${SOLIDS4FOAM_SCRIPTS}"

# ============================================================
# patchTest regression test
# - Checks that the patch-test error remains small
# - Checks the displacementOrTraction boundary condition with time series,
#   after a restart and in parallel, against the exact solution of a patch in
#   uniaxial strain (caseOptions/displacementOrTraction)
# - Checks that displacementOrTraction is refused with PETSc SNES
# - Checks that a solution that is not finite stops the run
# ============================================================

# ------------------------------------------------------------
# Regression tolerances
# ------------------------------------------------------------

EPS_MIN=5e-6
EPS_MAX=1e-5
SIGMA_MIN=1e6
SIGMA_MAX=2e6

# displacementOrTraction: exact x displacement of the right patch at x = 1 m,
# u(t) + T(t)/M, with the end displacement u = 1e-6 and 3e-6 m and the traction
# T = 1e6 and 4e6 Pa at times 1 and 2, and M = E(1 - nu)/((1 + nu)(1 - 2nu))
DOT_EXACT_1=4.714285714286e-6
DOT_EXACT_2=1.785714285714e-5
DOT_REL_TOL=1e-6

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

DOT_DIR="${REGRESSION_ROOT}/displacementOrTraction"

# Copy the displacementOrTraction case to DOT_DIR.<suffix>, or DOT_DIR
prepare_dot_case() {
    local dir="${DOT_DIR}${1:+.$1}"
    prepare_case "${dir}"
    cp -a "${dir}/caseOptions/displacementOrTraction/." "${dir}/"
}

run_dot_cases() {
    # Full run
    prepare_dot_case
    ( cd "${DOT_DIR}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 ) || true

    # Continue from the fields written at time 1
    solids4Foam::restartCase "${DOT_DIR}" "${DOT_DIR}.restart" 1 || true

    # In parallel, with each patch split between the two processors
    prepare_dot_case parallel
    (
        cd "${DOT_DIR}.parallel"
        solids4Foam::convertCaseFormat . > /dev/null
        set +eu
        solids4Foam::runApplication blockMesh
        solids4Foam::runApplication decomposePar
        solids4Foam::runParallel -n 2 solids4Foam
    ) > "${DOT_DIR}.parallel/${ALLRUN_LOGFILE}" 2>&1 || true

    # PETSc SNES, which does not enforce the traction
    rm -rf "${DOT_DIR}.snes"
    if [[ -n "${PETSC_DIR:-}" ]]; then
        prepare_dot_case snes
        solids4Foam::setDictEntry \
            "${DOT_DIR}.snes/constant/solidProperties" \
            solutionAlgorithm PETScSNES
        ( cd "${DOT_DIR}.snes" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 ) || true
    fi

    # Overflow at time 2, with stopOnError off and without floating point
    # exception trapping, which would stop the run before the check
    prepare_dot_case notFinite
    sed -i.bak 's/3e-6 0 0/1e200 0 0/' \
        "${DOT_DIR}.notFinite/constant/timeVsDisplacement"
    solids4Foam::setDictEntry \
        "${DOT_DIR}.notFinite/constant/solidProperties" \
        stopOnError no solutionAlgorithm
    solids4Foam::setDictEntry \
        "${DOT_DIR}.notFinite/constant/solidProperties" nCorrectors 3
    (
        unset FOAM_SIGFPE
        if [[ "$(solids4Foam::foamFlavour)" == "com" ]]; then
            export FOAM_SIGFPE=false
        fi
        cd "${DOT_DIR}.notFinite" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1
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
    run_dot_cases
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

# Average x displacement of the right patch (column 8) at a time
dot_displacement() {
    local file
    file=$(find "${DOT_DIR}${1:+.$1}" -name solidDisplacementsright.dat \
        2> /dev/null | head -n 1)
    if [[ -n "${file}" ]]; then
        awk -v time="$2" '$1 == time {value = $8} END {print value}' "${file}"
    fi
}

check_dot_displacement() {
    local label="$1" suffix="$2" time="$3" exact="$4" value

    value=$(dot_displacement "${suffix}" "${time}")

    if [[ -n "${value}" ]] && awk "BEGIN {e = ${value}/${exact} - 1; \
        exit !(e*e <= ${DOT_REL_TOL}^2)}"
    then
        echo "PASS: ${label}: Dx = ${value} at time ${time}"
    else
        echo "FAIL: ${label}: Dx = '${value}' at time ${time}," \
            "expected ${exact}"
        failures=$((failures + 1))
    fi
}

check_dot_displacement "displacementOrTraction" "" 1 "${DOT_EXACT_1}"
check_dot_displacement "displacementOrTraction" "" 2 "${DOT_EXACT_2}"
check_dot_displacement "displacementOrTraction restart" restart 2 \
    "${DOT_EXACT_2}"
check_dot_displacement "displacementOrTraction parallel" parallel 2 \
    "${DOT_EXACT_2}"

# Options of the base class: they are read and written
if grep -Eq "limitCoeff +0.99;" "${DOT_DIR}/1/D" 2> /dev/null; then
    echo "PASS: displacementOrTraction limitCoeff is read"
else
    echo "FAIL: displacementOrTraction limitCoeff is not read"
    failures=$((failures + 1))
fi

# The run must stop with the expected error
check_stops() {
    local label="$1" suffix="$2" message="$3"
    local log="${DOT_DIR}.${suffix}/${SOLVER_LOGFILE}"

    if grep -q "${message}" "${log}" 2> /dev/null && ! grep -q "^End" "${log}"
    then
        echo "PASS: ${label} stops the run"
    else
        echo "FAIL: ${label} does not stop the run with '${message}'"
        failures=$((failures + 1))
    fi
}

# The case exists only if it was run with PETSc
if [[ -d "${DOT_DIR}.snes" ]]; then
    check_stops "displacementOrTraction with PETSc SNES" snes \
        "not enforced by the PETSc SNES"
fi

check_stops "a solution that is not finite" notFinite "is not finite"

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
