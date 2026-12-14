#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"

# Source solids4Foam scripts
source "${SCRIPT_DIR}/../../../applications/scripts/solids4FoamScripts.sh"
solids4Foam::requireGnuSed

# ============================================================
# blockWithFlexibleTail FSI regression test
# ============================================================
# Short runs (t = 0.05 s, 50 time steps) of the partitioned IQN-ILS coupling
# (./Allrun) and of the quasi-monolithic coupling (./Allrun monolithic). The
# impulsive start of the flow sets the tail into an axial vibration: the
# largest and smallest streamwise tail-tip displacements over the run are
# checked against references recorded with OpenFOAM v2512 and, for the
# partitioned run, OpenFOAM-9 and foam-extend-4.1. The cross-stream
# displacement is at the level of the solver tolerances and is not checked.
# The two couplings use different tail meshes (80 x 4 and 80 x 8 cells) and
# time integrations, so their references are kept apart, although on
# OpenFOAM-9 and foam-extend-4.1 they agree to about 0.1%

# Relative tolerance of the checked values
REL_TOL=1e-3

END_TIME=0.05
DELTA_T=0.001

# Partitioned run: largest and smallest tail-tip Dx (m)
# OpenFOAM.com gives an axial vibration about 38% larger than OpenFOAM-9 and
# foam-extend-4.1, because of a defect in the start-up of the backward d2dt2
# scheme on OpenFOAM.com (issue #867): in time steps 2 and 3 it applies BDF2 to
# old-time fields without history, which overestimates the solid velocity
# that the impulsive start excites. With the Euler fall-back of the other
# forks, v2512 reproduces the OpenFOAM-9 reference to seven digits. Until
# #867 is fixed, OpenFOAM.com has its own reference; then it should use the
# OpenFOAM-9 one. The OpenFOAM-9 and foam-extend-4.1 references are from CI
case "$(solids4Foam::foamFlavour)" in
    foamextend)
        PART_REF_MAX_DX=1.337190e-06
        PART_REF_MIN_DX=-1.097245e-06
        ;;
    com)
        PART_REF_MAX_DX=1.85326248331e-06
        PART_REF_MIN_DX=-1.53085733576e-06
        ;;
    *)
        PART_REF_MAX_DX=1.338288e-06
        PART_REF_MIN_DX=-1.096340e-06
        ;;
esac

# Quasi-monolithic run: largest and smallest tail-tip Dx (m)
QM_REF_MAX_DX=1.33955142852e-06
QM_REF_MIN_DX=-1.09757927344e-06

ALLRUN_LOGFILE="log.Allrun"
DISP_FILE="postProcessing/0/solidPointDisplacement_pointDisp.dat"

echo "============================================================"
echo "blockWithFlexibleTail FSI regression test"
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

# Copy the case, restore the stored case in the copy if a variant is selected
# in the source, and set the end time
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
    solids4Foam::restoreCaseVariantInCopy "${SCRIPT_DIR}" "${case_dir}"

    # Edit the stored controlDict files only, never a link
    local file
    for file in "${case_dir}"/system/controlDict*; do
        if [[ -f "${file}" && ! -L "${file}" ]]; then
            "${SOLIDS4FOAM_SED}" -i \
                -e "s/^\(endTime[[:space:]]*\).*/\1${end_time};/" \
                "${file}"
        fi
    done
}

# Check the largest and smallest tail-tip Dx against their references, and
# that the history is complete. All values are passed to awk as data, never as
# program text
check_history() {
    local name="$1"
    local file="$2"
    local ref_max="$3"
    local ref_min="$4"

    if [[ ! -f "${file}" ]]; then
        echo "FAIL: ${name}: could not find ${file}"
        return 1
    fi

    awk \
        -v name="${name}" \
        -v endTime="${END_TIME}" \
        -v deltaT="${DELTA_T}" \
        -v refMax="${ref_max}" \
        -v refMin="${ref_min}" \
        -v relTol="${REL_TOL}" '
    function absval(x) { return x < 0 ? -x : x }
    function finite(x) {
        return x ~ /^[-+]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][-+]?[0-9]+)?$/
    }
    function report(label, value, ref,    diff) {
        diff = absval(value - ref)
        if (diff <= relTol*absval(ref)) {
            printf "PASS: %s %s = %.7g (reference %.7g, rel. diff %.3g)\n",
                name, label, value, ref, diff/absval(ref)
        } else {
            printf "FAIL: %s %s = %.7g (reference %.7g, rel. diff %.3g)\n",
                name, label, value, ref, diff/absval(ref)
            failed = 1
        }
    }
    /^#/ { next }
    {
        if (!finite($1) || !finite($2) \
         || absval($1) > 1e30 || absval($2) > 1e30) {
            printf "FAIL: %s: non-finite sample at line %d: %s\n",
                name, NR, $0
            bad = 1
            exit
        }
        dx = $2 + 0
        if (n == 0 || dx > maxDx) maxDx = dx
        if (n == 0 || dx < minDx) minDx = dx
        n++
        last = $1 + 0
    }
    END {
        if (bad) exit 1
        expected = int(endTime/deltaT + 0.5)
        if (n < expected || absval(last - endTime) > 1e-9) {
            printf "FAIL: %s: incomplete history (%d of %d samples, ",
                name, n, expected
            printf "last at t = %g s)\n", last
            exit 1
        }
        report("largest tail-tip Dx", maxDx, refMax)
        report("smallest tail-tip Dx", minDx, refMin)
        exit failed
    }' "${file}" || return 1
}

# Run one coupling and check its results
# Arguments: name, Allrun option, reference largest and smallest Dx
run_and_check() {
    local name="$1"
    local option="$2"
    local ref_max="$3"
    local ref_min="$4"
    local case_dir="${REGRESSION_ROOT}/${name}"

    if [[ "${CHECK_ONLY}" == false ]]; then
        prepare_case "${case_dir}" "${END_TIME}"
        ( cd "${case_dir}" && ./Allclean > /dev/null 2>&1 ) || true
        ( cd "${case_dir}" \
            && ./Allrun ${option:+"${option}"} > "${ALLRUN_LOGFILE}" 2>&1 ) \
            || true
    fi

    # The quasi-monolithic variant requires OpenFOAM.com and PETSc: without
    # them Allrun writes a declared skip message, which is the only valid
    # reason to skip the checks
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

    check_history "${name}" "${case_dir}/${DISP_FILE}" \
        "${ref_max}" "${ref_min}"
}

failures=0

run_and_check partitioned "" \
    "${PART_REF_MAX_DX}" "${PART_REF_MIN_DX}" || failures=1

run_and_check monolithic monolithic \
    "${QM_REF_MAX_DX}" "${QM_REF_MIN_DX}" || failures=1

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
