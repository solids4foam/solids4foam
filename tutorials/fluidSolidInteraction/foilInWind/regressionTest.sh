#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"

# Source solids4Foam scripts
source "${SCRIPT_DIR}/../../../applications/scripts/solids4FoamScripts.sh"
solids4Foam::requireGnuSed

# ============================================================
# foilInWind FSI regression test
# ============================================================
# Short runs of the partitioned IQN-ILS coupling (./Allrun, two time steps of
# 0.01 s) and of the quasi-monolithic coupling (./Allrun monolithic, two time
# steps of 0.0025 s). In these first steps, the foil is loaded by the drag of
# the start-up flow along it: the streamwise displacement of the trailing edge
# and the streamwise force on the foil are checked against references recorded
# with OpenFOAM v2512. The cross-stream values are at the level of the solver
# tolerances and are not checked

# Relative tolerance of the checked values
REL_TOL=1e-3

# Partitioned run
PART_END_TIME=0.02
PART_REF_DX=3.45867e-08     # trailing-edge Dx at t = 0.02 s (m)
PART_REF_FX=4.381507e-05    # foil force Fx at t = 0.02 s (N)

# Quasi-monolithic run
QM_END_TIME=0.005
QM_REF_DX=7.67757e-08       # trailing-edge Dx at t = 0.005 s (m)
QM_REF_FX=9.102665e-05      # foil force Fx at t = 0.005 s (N)

ALLRUN_LOGFILE="log.Allrun"
DISP_FILE="postProcessing/0/solidPointDisplacement_displacement.dat"
FORCE_FILE="postProcessing/fluid/forces/0/force.dat"

echo "============================================================"
echo "foilInWind FSI regression test"
echo "Relative difference from the references < ${REL_TOL}"
echo "============================================================"
echo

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

# Copy the case, with the record of a selected variant, so that Allclean can
# restore it, and set the end time
prepare_case() {
    local case_dir="$1"
    local end_time="$2"

    rm -rf "${case_dir}"
    mkdir -p "${case_dir}"

    for item in "${SCRIPT_DIR}"/*; do
        base_item=$(basename "${item}")
        if [[ "${base_item}" == "regressionTests" ]]; then
            continue
        fi
        cp -a "${item}" "${case_dir}/"
    done
    if [[ -f "${SCRIPT_DIR}/.solids4FoamCaseVariant" ]]; then
        cp -a "${SCRIPT_DIR}/.solids4FoamCaseVariant" "${case_dir}/"
    fi

    # Edit the stored controlDict files, not the links to them
    local file
    for file in "${case_dir}"/system/controlDict*; do
        if [[ -f "${file}" && ! -L "${file}" ]]; then
            "${SOLIDS4FOAM_SED}" -i \
                -e "s/^\(endTime[[:space:]]*\).*/\1${end_time};/" \
                -e "s/^\(writeInterval[[:space:]]*\).*/\1${end_time};/" \
                "${file}"
        fi
    done
}

# Check the value of a column at the end time against a reference. All values
# are passed to awk as data, never as program text
check_value() {
    local label="$1"
    local file="$2"
    local column="$3"
    local end_time="$4"
    local ref="$5"

    if [[ ! -f "${file}" ]]; then
        echo "FAIL: ${label}: could not find ${file}"
        return 1
    fi

    # The force file writes vectors in brackets
    sed 's/[()]//g' "${file}" | awk \
        -v label="${label}" \
        -v column="${column}" \
        -v endTime="${end_time}" \
        -v ref="${ref}" \
        -v relTol="${REL_TOL}" '
    function absval(x) { return x < 0 ? -x : x }
    function finite(x) {
        return x ~ /^[-+]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][-+]?[0-9]+)?$/
    }
    /^#/ { next }
    absval($1 - endTime) < 1e-9 {
        if (!finite($column) || absval($column) > 1e30) {
            printf "FAIL: %s is not a finite number: %s\n", label, $column
            bad = 1
            exit
        }
        value = $column + 0
        found = 1
    }
    END {
        if (bad) exit 1
        if (!found) {
            printf "FAIL: %s: no sample at t = %g s\n", label, endTime
            exit 1
        }
        diff = absval(value - ref)
        if (diff <= relTol*absval(ref)) {
            printf "PASS: %s = %.7g (reference %.7g, rel. diff %.3g)\n",
                label, value, ref, diff/absval(ref)
        } else {
            printf "FAIL: %s = %.7g (reference %.7g, rel. diff %.3g)\n",
                label, value, ref, diff/absval(ref)
            exit 1
        }
    }' || return 1
}

# Run one coupling and check its results
# Arguments: name, Allrun option, end time, reference Dx, reference Fx
run_and_check() {
    local name="$1"
    local option="$2"
    local end_time="$3"
    local ref_dx="$4"
    local ref_fx="$5"
    local case_dir="${REGRESSION_ROOT}/${name}"

    if [[ "${CHECK_ONLY}" == false ]]; then
        prepare_case "${case_dir}" "${end_time}"
        ( cd "${case_dir}" && ./Allclean > /dev/null 2>&1 ) || true
        ( cd "${case_dir}" \
            && ./Allrun ${option:+"${option}"} > "${ALLRUN_LOGFILE}" 2>&1 ) \
            || true
    fi

    # The case requires OpenFOAM.com and PETSc: without them Allrun writes a
    # declared skip message, which is the only valid reason to skip the checks
    if solids4Foam::regressionCaseSkipped "${case_dir}/${ALLRUN_LOGFILE}"
    then
        echo "SKIPPED: ${name}: the tutorial skipped in this environment"
        return 0
    fi

    if ! grep -q "^End[[:space:]]*$" "${case_dir}/log.solids4Foam" \
        2>/dev/null; then
        echo "FAIL: ${name}: solids4Foam did not finish" \
             "(see ${case_dir}/log.solids4Foam)"
        return 1
    fi

    local status=0
    check_value "${name} trailing-edge Dx at t = ${end_time} s" \
        "${case_dir}/${DISP_FILE}" 2 "${end_time}" "${ref_dx}" || status=1
    check_value "${name} foil force Fx at t = ${end_time} s" \
        "${case_dir}/${FORCE_FILE}" 2 "${end_time}" "${ref_fx}" || status=1

    return ${status}
}

failures=0

run_and_check partitioned "" \
    "${PART_END_TIME}" "${PART_REF_DX}" "${PART_REF_FX}" || failures=1

run_and_check monolithic monolithic \
    "${QM_END_TIME}" "${QM_REF_DX}" "${QM_REF_FX}" || failures=1

echo
if (( failures == 0 )); then
    echo "============================================================"
    echo "Regression test PASSED"
    echo "============================================================"
    exit 0
else
    echo "============================================================"
    echo "Regression test FAILED"
    echo "============================================================"
    exit 1
fi
