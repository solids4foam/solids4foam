#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"

# Source solids4Foam scripts
source "${SCRIPT_DIR}/../../../applications/scripts/solids4FoamScripts.sh"

# GNU sed, for the in-place edits below
solids4Foam::requireGnuSed

# ============================================================
# perpendicularFlap FSI regression test
#
# main: the default case (velocityLaplacian fluid mesh motion)
# rbf:  ./Allrun rbf, the RBF fluid mesh motion solver, on OpenFOAM.com.
#       Before the RBF solver imposed the solid interface point motion on
#       the fluid interface points, the coupling stalled in the first time
#       step (FSI residual 0.029 against the tolerance 0.001) and the run
#       stopped after 100 outer corrections; it now takes 1.3 coupling
#       iterations per time step on average
# ============================================================

# ------------------------------------------------------------
# Regression tolerances
# ------------------------------------------------------------

DISP_MAX_TOL=0.015      # max displacement absolute tolerance

# Regression end times for the copied cases only
REG_END_TIME=4
RBF_END_TIME=1

# Reference values: the maximum flap displacement is reached within the
# first second
REF_MAX_DISP=0.11

# Bounds on the FSI coupling iterations of the rbf arm: 1.28 per time step
# on average, and at most 13, on OpenFOAM v2512
RBF_MEAN_FSI_ITERS_MAX=3
RBF_MAX_FSI_ITERS_MAX=25

RUN_ARGS=()
variant="openfoamcom"
if [[ -n "${FOAMEXTEND:-}" || "${WM_PROJECT_VERSION:-}" == "4.1" ]]; then
    variant="foamextend"
fi

if [[ "${variant}" == "foamextend" ]]; then
    RUN_ARGS=(aitken)
fi

# Log files
ALLRUN_LOGFILE="log.Allrun"
SOLVER_LOGFILE="log.solids4Foam"
STATUS_FILE="log.AllrunStatus"

# Data files
DISP_FILE="postProcessing/0/solidPointDisplacement_displacement.dat"

echo "============================================================"
echo "perpendicularFlap FSI regression test"
echo "Max displacement difference < ${DISP_MAX_TOL}"
echo "rbf: mean FSI iterations per time step <= ${RBF_MEAN_FSI_ITERS_MAX}," \
     "max <= ${RBF_MAX_FSI_ITERS_MAX}"
echo "============================================================"
echo

# prepare_case <case directory> <end time>
prepare_case() {
    local caseDir=$1
    local endTime=$2

    rm -rf "${caseDir}"
    mkdir -p "${caseDir}"

    for item in "${SCRIPT_DIR}"/*; do
        base_item=$(basename "${item}")
        if [[ "${base_item}" == "regressionTests" ]]; then
            continue
        fi
        cp -a "${item}" "${caseDir}/"
    done

    "${SOLIDS4FOAM_SED}" -i "s/^\(endTime[[:space:]]*\).*/\1${endTime};/" "${caseDir}/system/controlDict"
}

# run_case <case directory> [Allrun arguments...]
# The exit status of Allrun is written to STATUS_FILE: a failed run is
# reported by the checks below
run_case() {
    local caseDir=$1
    local status=0
    shift

    ( cd "${caseDir}" && ./Allclean > /dev/null 2>&1 ) || true
    if (( $# > 0 )); then
        ( cd "${caseDir}" && ./Allrun "$@" > "${ALLRUN_LOGFILE}" 2>&1 ) \
            || status=$?
    else
        ( cd "${caseDir}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 ) \
            || status=$?
    fi
    echo "${status}" > "${caseDir}/${STATUS_FILE}"
}

# ------------------------------------------------------------
# Clean & run cases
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

MAIN_DIR="${REGRESSION_ROOT}/main"
RBF_DIR="${REGRESSION_ROOT}/rbf"

if [ "$CHECK_ONLY" = false ]; then
    prepare_case "${MAIN_DIR}" "${REG_END_TIME}"
    if (( ${#RUN_ARGS[@]} > 0 )); then
        run_case "${MAIN_DIR}" "${RUN_ARGS[@]}"
    else
        run_case "${MAIN_DIR}"
    fi

    prepare_case "${RBF_DIR}" "${RBF_END_TIME}"
    run_case "${RBF_DIR}" rbf
else
    echo "Running in check-only mode: skipping Allclean and Allrun"
fi

# ------------------------------------------------------------
# Extract helpers
# ------------------------------------------------------------

extract_max_displacement() {
    local file="$1/${DISP_FILE}"
    if [[ -f "${file}" ]]; then
        # The data rows only, not the header
        awk '$1 ~ /^[-+.0-9]/ {print $2}' "${file}" | sort -g | tail -1
    fi
}

# The last time step reached, from the solver log
extract_last_time() {
    awk '/^Time = [^,]*$/ {t = $3} END {print t}' "$1/${SOLVER_LOGFILE}"
}

# The mean and the maximum number of FSI coupling iterations per time step,
# from the "Time = <t>, iteration: <n>" line of each coupling iteration
extract_fsi_iterations() {
    awk '
        /^Time = [^,]*$/ {
            if (k > 0) { c++; s += k; if (k > m) m = k }
            k = 0
        }
        /^Time = .*, iteration: [0-9]+$/ { k = $NF }
        END {
            if (k > 0) { c++; s += k; if (k > m) m = k }
            if (c > 0) printf "%g %d\n", s/c, m
        }' "$1/${SOLVER_LOGFILE}"
}

# check_completed <arm> <case directory>
# The run completed if Allrun succeeded, where its status was recorded, and
# the solver reached its end
check_completed() {
    local arm=$1
    local caseDir=$2
    local status

    if [[ -f "${caseDir}/${STATUS_FILE}" ]]; then
        status=$(cat "${caseDir}/${STATUS_FILE}")
        if [[ "${status}" != 0 ]]; then
            echo "FAIL: ${arm}: Allrun failed with exit status ${status}"
            failures=$((failures + 1))
            return
        fi
    fi

    if [[ -f "${caseDir}/${SOLVER_LOGFILE}" ]] \
        && grep -q "^End$" "${caseDir}/${SOLVER_LOGFILE}"
    then
        echo "PASS: ${arm}: the run completed"
    else
        echo "FAIL: ${arm}: the solver did not complete; see" \
             "${caseDir}/${SOLVER_LOGFILE}"
        failures=$((failures + 1))
    fi
}

abs() {
    awk -v x="$1" 'BEGIN {print (x < 0 ? -x : x)}'
}

failures=0

# check_max_displacement <arm> <case directory>
check_max_displacement() {
    local arm=$1
    local max_disp disp_diff disp_diff_abs
    max_disp=$(extract_max_displacement "$2")

    if [[ -z "${max_disp}" ]]; then
        echo "FAIL: ${arm}: could not extract the max displacement"
        failures=$((failures + 1))
        return
    fi

    disp_diff=$(awk "BEGIN {print ${max_disp} - ${REF_MAX_DISP}}")
    disp_diff_abs=$(abs "${disp_diff}")

    if awk "BEGIN {exit !(${disp_diff_abs} < ${DISP_MAX_TOL})}"; then
        printf "PASS: %s: max displacement = %.6g (Δ = %.3g)\n" \
            "${arm}" "${max_disp}" "${disp_diff_abs}"
    else
        printf "FAIL: %s: max displacement = %.6g (Δ = %.3g)\n" \
            "${arm}" "${max_disp}" "${disp_diff_abs}"
        failures=$((failures + 1))
    fi
}

# ------------------------------------------------------------
# Checks: main
# ------------------------------------------------------------

if solids4Foam::regressionCaseSkipped "${MAIN_DIR}/${ALLRUN_LOGFILE}"; then
    echo "SKIP: main: the tutorial skipped in this environment"
else
    check_completed main "${MAIN_DIR}"
    check_max_displacement main "${MAIN_DIR}"
fi

# ------------------------------------------------------------
# Checks: rbf
# ------------------------------------------------------------

if solids4Foam::regressionCaseSkipped "${RBF_DIR}/${ALLRUN_LOGFILE}"; then
    echo "SKIP: rbf: the tutorial skipped in this environment"
elif [[ ! -f "${RBF_DIR}/${SOLVER_LOGFILE}" ]]; then
    echo "FAIL: rbf: ${SOLVER_LOGFILE} not found"
    failures=$((failures + 1))
else
    check_completed rbf "${RBF_DIR}"

    last_time=$(extract_last_time "${RBF_DIR}")
    if awk "BEGIN {exit !(${last_time:-0} + 0 >= ${RBF_END_TIME})}"; then
        echo "PASS: rbf: the run reached the end time ${RBF_END_TIME}"
    else
        echo "FAIL: rbf: the run stopped at time ${last_time:-unknown}," \
             "before the end time ${RBF_END_TIME}"
        grep -m1 "FSI coupling did not converge" \
            "${RBF_DIR}/${SOLVER_LOGFILE}" || true
        failures=$((failures + 1))
    fi

    fsi_iters=$(extract_fsi_iterations "${RBF_DIR}")
    mean_iters=$(echo "${fsi_iters}" | awk '{print $1}')
    max_iters=$(echo "${fsi_iters}" | awk '{print $2}')
    if [[ -z "${mean_iters}" ]]; then
        echo "FAIL: rbf: could not extract the FSI iterations"
        failures=$((failures + 1))
    elif awk "BEGIN {exit !(${mean_iters} <= ${RBF_MEAN_FSI_ITERS_MAX} \
        && ${max_iters} <= ${RBF_MAX_FSI_ITERS_MAX})}"
    then
        printf "PASS: rbf: FSI iterations per time step: mean = %.3g, max = %d\n" \
            "${mean_iters}" "${max_iters}"
    else
        printf "FAIL: rbf: FSI iterations per time step: mean = %.3g, max = %d\n" \
            "${mean_iters}" "${max_iters}"
        failures=$((failures + 1))
    fi

    check_max_displacement rbf "${RBF_DIR}"
fi

# Clean cases again
if [ "$CHECK_ONLY" = false ]; then
    ( cd "${MAIN_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
    ( cd "${RBF_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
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
