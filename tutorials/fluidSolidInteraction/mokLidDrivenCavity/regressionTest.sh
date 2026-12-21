#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "${SCRIPT_DIR}/../../../applications/scripts/solids4FoamScripts.sh"
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
CASE_DIR="${REGRESSION_ROOT}/main"
DRIFT_CASE_DIR="${REGRESSION_ROOT}/meshDrift"

# ============================================================
# Mok lid-driven cavity with a flexible bottom regression test
# ============================================================

# Shortened regression horizon: the first 50 time-steps, during which the
# membrane is first pushed down and then lifted by the developing cavity flow
REG_END_TIME=5

# Reference values at REG_END_TIME and tolerances for each fork. The force
# reference is the total vertical force on the interface.
#
# These are for the partitioned IQN-ILS coupling with the high-order solid
# (./Allrun iqnils).
#
# OpenFOAM.com: the references are the v2512 values.
REF_MID_UY=0.13765
REF_FY=2.22542e-04
DISP_TOL=2e-4
FY_TOL=1e-5

if [[ "${WM_PROJECT:-}" == "foam" ]]; then
    # foam-extend 4.1: the vertical force is about 0.08 of that on the other
    # forks and the midpoint displacement 4% smaller. Part of the difference is
    # the side-wall condition: foam-extend keeps the fluid mesh sliding along
    # the side walls (slip for walls in 0/fluid/pointMotionU, with
    # velocityLaplacian), which has not been tested with fixed walls there,
    # whereas the other forks fix it; on OpenFOAM.com fixing the walls moves
    # the midpoint at REG_END_TIME by 1.4e-3 m. The pressure next to the
    # membrane is also lower than on the other forks. foam-extend runs with
    # unrelaxed PIMPLE outer correctors (fvSolution.unrelaxed), as pimpleFluid
    # there does not select pFinal and UFinal (#795). The references are from
    # one local run, so the tolerances allow for the machine dependence seen on
    # OpenFOAM.org
    REF_MID_UY=0.132567
    REF_FY=1.81995e-05
    DISP_TOL=1e-3
    FY_TOL=1.5e-5
elif [[ "${WM_PROJECT_VERSION:-}" != v* ]]; then
    # OpenFOAM.org: the result depends on the machine. With unrelaxed outer
    # correctors (fvSolution.unrelaxed), a local run and CI differ by 1.3e-3 m
    # in Uy and 1.8e-5 in Fy. The references are from a CI run with the relaxed
    # correctors
    REF_MID_UY=0.137169
    REF_FY=2.04886e-04
    DISP_TOL=1e-3
    FY_TOL=1.5e-5
fi

# Mesh drift check: in the periodic state the fluid mesh must return to the same
# position at the same phase of the 5 s lid period. The largest distance
# between the mesh points at the last two periods is about 3 mm with
# velocityLaplacian mesh motion, which accumulates the motion of each time step
# (#891)
DRIFT_TIMES=(35 40)
DRIFT_TOL=1e-3

ALLRUN_LOGFILE="log.Allrun"
DISP_FILE="postProcessing/0/solidPointDisplacement_midpoint.dat"

echo "============================================================"
echo "Mok lid-driven cavity regression test"
echo "Regression end time         = ${REG_END_TIME}"
echo "Midpoint Uy tolerance       < ${DISP_TOL}"
echo "Final Fy tolerance          < ${FY_TOL}"
echo "Fluid mesh drift tolerance  < ${DRIFT_TOL}"
echo "============================================================"
echo

prepare_case() {
    local case_dir="$1"

    rm -rf "${case_dir}"
    mkdir -p "${case_dir}"

    for item in "${SCRIPT_DIR}"/*; do
        base_item=$(basename "${item}")
        if [[ "${base_item}" == "regressionTests" \
           || "${base_item}" == "verification" ]]; then
            continue
        fi
        cp -a "${item}" "${case_dir}/"
    done
    solids4Foam::restoreCaseVariantInCopy "${SCRIPT_DIR}" "${case_dir}"

    solids4Foam::requireGnuSed
}

set_control() {
    "${SOLIDS4FOAM_SED}" -i "s/^\($2[[:space:]]*\).*/\1$3;/" \
        "$1/system/controlDict"
}

run_case() {
    local case_dir="$1"
    shift
    (
        cd "${case_dir}"
        ./Allclean > /dev/null 2>&1 || true
        ./Allrun "$@" > "${ALLRUN_LOGFILE}" 2>&1
    )
}

# The coarsest mesh of the verification study, with the standard solid
prepare_drift_case() {
    prepare_case "${DRIFT_CASE_DIR}"
    set_control "${DRIFT_CASE_DIR}" endTime "${DRIFT_TIMES[1]}"
    set_control "${DRIFT_CASE_DIR}" deltaT 0.2
    set_control "${DRIFT_CASE_DIR}" writeInterval 25
    set_control "${DRIFT_CASE_DIR}" writePrecision 10
    "${SOLIDS4FOAM_SED}" -i \
        -e "s/(32 28 1)/(16 14 1)/" \
        -e "s/(32 4 1)/(16 2 1)/" \
        "${DRIFT_CASE_DIR}/system/fluid/blockMeshDict"
    "${SOLIDS4FOAM_SED}" -i "s/(32 8 1)/(16 8 1)/" \
        "${DRIFT_CASE_DIR}/system/solid/blockMeshDict"
}

# Largest distance between the points of two point files with the same topology
max_point_distance() {
    awk '
    /^\([-+0-9.eE]+ [-+0-9.eE]+ [-+0-9.eE]+\)$/ {
        gsub(/[()]/, "")
        if (NR == FNR)
        {
            x[++n] = $1; y[n] = $2; z[n] = $3
        }
        else
        {
            ++m
            d = sqrt(($1 - x[m])^2 + ($2 - y[m])^2 + ($3 - z[m])^2)
            if (d > max) max = d
        }
    }
    END {
        if (n > 0 && n == m) printf "%.6g\n", max
    }' "$1" "$2"
}

abs() {
    awk -v x="$1" 'BEGIN {print (x < 0 ? -x : x)}'
}

latest_numeric_time() {
    local file="$1"
    awk '
        ($1 + 0) == $1 { time = $1 }
        END {
            if (time != "") print time
        }
    ' "$file"
}

extract_final_mid_uy() {
    awk '
    ($1 + 0) == $1 {
        uy = $3
    }
    END {
        if (uy != "") print uy
    }' "${CASE_DIR}/${DISP_FILE}"
}

extract_final_force_components() {
    # The forces functionObject writes a different set of columns depending on
    # the OpenFOAM version: OpenFOAM.com writes the total force followed by the
    # pressure and viscous contributions, whereas OpenFOAM.org and foam-extend
    # write the pressure and viscous contributions followed by the moments. The
    # number of columns is used to tell them apart.
    awk '
    ($1 + 0) == $1 {
        gsub(/[()]/, "", $0)
        if (NF >= 13)
        {
            # time, pressure, viscous, moments: sum the contributions
            fx = $2 + $5
            fy = $3 + $6
        }
        else
        {
            # time, total, pressure, viscous: use the total directly
            fx = $2
            fy = $3
        }
    }
    END {
        if (fx != "" && fy != "") print fx, fy
    }' "$1"
}

find_force_file() {
    # OpenFOAM.com and OpenFOAM.org write the forces under postProcessing,
    # whereas foam-extend writes them to <case>/forces/<startTime>
    local candidate
    for candidate in \
        "${CASE_DIR}/postProcessing/fluid/forces/0/force.dat" \
        "${CASE_DIR}/postProcessing/fluid/forces/0/forces.dat" \
        "${CASE_DIR}/postProcessing/forces/0/force.dat" \
        "${CASE_DIR}/postProcessing/forces/0/forces.dat" \
        "${CASE_DIR}/forces/0/forces.dat"
    do
        if [[ -f "${candidate}" ]]; then
            echo "${candidate}"
            return 0
        fi
    done
    return 1
}

prepare_case "${CASE_DIR}"
set_control "${CASE_DIR}" endTime "${REG_END_TIME}"
run_case "${CASE_DIR}" iqnils

# A skip is only valid if the tutorial declared one in the Allrun log. Anything
# else that leaves the expected output missing or incomplete is a failure.
if solids4Foam::regressionCaseSkipped "${CASE_DIR}/${ALLRUN_LOGFILE}"; then
    echo "Skipping regression checks because the tutorial skipped in this environment"
    exit 0
fi

mid_time=$(latest_numeric_time "${CASE_DIR}/${DISP_FILE}" || true)

if [[ -z "${mid_time}" ]]; then
    echo "FAIL: the case did not run or did not complete in this environment:"
    echo "      displacement output is missing and the tutorial did not declare a skip"
    echo "      (see ${CASE_DIR}/${ALLRUN_LOGFILE})"
    exit 1
fi

if ! awk "BEGIN {exit !(${mid_time} + 0 >= ${REG_END_TIME})}"; then
    echo "FAIL: the midpoint displacement history stops at t = ${mid_time}, short of the"
    echo "      requested end time ${REG_END_TIME}: the case did not complete"
    exit 1
fi

if ! force_file=$(find_force_file); then
    echo "FAIL: the case did not run or did not complete in this environment:"
    echo "      force output is missing and the tutorial did not declare a skip"
    echo "      (see ${CASE_DIR}/${ALLRUN_LOGFILE})"
    exit 1
fi

force_time=$(latest_numeric_time "${force_file}" || true)

if [[ -z "${force_time}" ]]; then
    echo "FAIL: the case did not complete in this environment:"
    echo "      the force output contains no time data and the tutorial did not"
    echo "      declare a skip (see ${CASE_DIR}/${ALLRUN_LOGFILE})"
    exit 1
fi

if ! awk "BEGIN {exit !(${force_time} + 0 >= ${REG_END_TIME})}"; then
    echo "FAIL: the force history stops at t = ${force_time}, short of the"
    echo "      requested end time ${REG_END_TIME}: the case did not complete"
    exit 1
fi

mid_uy=$(extract_final_mid_uy)
force_components=$(extract_final_force_components "${force_file}")

if [[ -z "${mid_uy}" ]]; then
    echo "FAIL: Could not extract the midpoint displacement"
    exit 1
fi

if [[ -z "${force_components}" ]]; then
    echo "FAIL: Could not extract the force components from ${force_file}"
    exit 1
fi

final_fy=$(awk '{print $2}' <<< "${force_components}")

mid_uy_diff_abs=$(abs "$(awk "BEGIN {print ${mid_uy} - ${REF_MID_UY}}")")
final_fy_diff_abs=$(abs "$(awk "BEGIN {print ${final_fy} - ${REF_FY}}")")

failures=0

if awk "BEGIN {exit !(${mid_uy_diff_abs} < ${DISP_TOL})}"; then
    printf "PASS: final midpoint Uy = %.6g\n" "${mid_uy}"
else
    printf "FAIL: final midpoint Uy = %.6g\n" "${mid_uy}"
    failures=$((failures + 1))
fi

if awk "BEGIN {exit !(${final_fy_diff_abs} < ${FY_TOL})}"; then
    printf "PASS: final Fy = %.6g\n" "${final_fy}"
else
    printf "FAIL: final Fy = %.6g\n" "${final_fy}"
    failures=$((failures + 1))
fi

# foam-extend does not support displacement-based mesh motion in FSI, so its
# mesh drifts
if [[ "${WM_PROJECT:-}" == "foam" ]]; then
    echo "SKIP: fluid mesh drift (velocity-based mesh motion on foam-extend)"
else
    prepare_drift_case
    run_case "${DRIFT_CASE_DIR}" iqnils standard

    drift=""
    points0="${DRIFT_CASE_DIR}/${DRIFT_TIMES[0]}/fluid/polyMesh/points"
    points1="${DRIFT_CASE_DIR}/${DRIFT_TIMES[1]}/fluid/polyMesh/points"
    if [[ -f "${points0}" && -f "${points1}" ]]; then
        drift=$(max_point_distance "${points0}" "${points1}")
    fi

    if [[ -z "${drift}" ]]; then
        echo "FAIL: the mesh drift case did not complete"
        echo "      (see ${DRIFT_CASE_DIR}/${ALLRUN_LOGFILE})"
        failures=$((failures + 1))
    elif awk "BEGIN {exit !(${drift} < ${DRIFT_TOL})}"; then
        printf "PASS: fluid mesh drift in one lid period = %.3g m\n" "${drift}"
    else
        printf "FAIL: fluid mesh drift in one lid period = %.3g m\n" "${drift}"
        failures=$((failures + 1))
    fi
fi

# ------------------------------------------------------------
# Quasi-monolithic coupling
# ------------------------------------------------------------
# The same horizon run with the quasi-monolithic coupling (the default on
# OpenFOAM.com) and each solid discretisation: the midpoint displacement must
# match the reference, recorded with OpenFOAM v2512, and the mean number of
# Krylov iterations per Newton iteration of the coupled system must stay small
# (about 17 with the standard solid and 40 with the high-order solid)
run_monolithic()
{
    local solid="$1"
    local QM_REF_MID_UY="$2"
    local QM_DISP_TOL="$3"
    local QM_MAX_KRYLOV="$4"
    local QM_CASE_DIR="${REGRESSION_ROOT}/monolithic_${solid}"

    echo "Quasi-monolithic coupling, ${solid} solid"

    prepare_case "${QM_CASE_DIR}"
    set_control "${QM_CASE_DIR}" endTime "${REG_END_TIME}"
    run_case "${QM_CASE_DIR}" monolithic "${solid}" || true

    if solids4Foam::regressionCaseSkipped "${QM_CASE_DIR}/${ALLRUN_LOGFILE}"; then
        echo "Skipping the quasi-monolithic checks: the tutorial skipped in" \
             "this environment"
    elif ! grep -q "^End[[:space:]]*$" "${QM_CASE_DIR}/log.solids4Foam" \
        2>/dev/null; then
        echo "FAIL: quasi-monolithic solids4Foam did not finish" \
             "(see ${QM_CASE_DIR}/log.solids4Foam)"
        failures=$((failures + 1))
    else
        awk \
            -v endTime="${REG_END_TIME}" \
            -v ref="${QM_REF_MID_UY}" \
            -v tol="${QM_DISP_TOL}" '
        /^#/ { next }
        { t = $1; v = $3 }
        END {
            d = v - ref; if (d < 0) d = -d
            if ((t - endTime)^2 > 1e-12 || d >= tol) {
                printf "FAIL: QM final midpoint Uy at t = %g s = %.6g", t, v
                printf " (reference %.6g)\n", ref
                exit 1
            }
            printf "PASS: QM final midpoint Uy = %.6g", v
            printf " (reference %.6g, diff %.3g)\n", ref, d
        }' "${QM_CASE_DIR}/${DISP_FILE}" || failures=$((failures + 1))

        awk -v maxK="${QM_MAX_KRYLOV}" '
        /Solving the monolithic momentum-continuity system/ { coupled = 1; next }
        # The end of the coupled solve, so that the iterations of the mesh-motion
        # solve, which has its own header, are never counted
        /^Time = / { coupled = 0 }
        /Nonlinear .*solve (converged|did not converge) due to/ { coupled = 0 }
        coupled && /Linear solve (converged|did not converge) due to/ {
            sum += $NF; n++
        }
        END {
            if (n == 0) { print "FAIL: no coupled linear solves found"; exit 1 }
            mean = sum/n
            if (mean > maxK) {
                printf "FAIL: mean Krylov iterations per Newton iteration"
                printf " %.1f > %g\n", mean, maxK
                exit 1
            }
            printf "PASS: mean Krylov iterations per Newton iteration"
            printf " %.1f (limit %g)\n", mean, maxK
        }' "${QM_CASE_DIR}/log.solids4Foam" || failures=$((failures + 1))
    fi
}

# Solid discretisation, midpoint Uy reference and tolerance, and limit of the
# mean number of Krylov iterations. With the high-order solid, the result on 4
# ranks differs from the serial one by 1.1e-5 m, hence the wider tolerance.
# The coupling needs OpenFOAM.com and a PETSc build with hypre
if [[ "${WM_PROJECT_VERSION:-}" == v* ]] && solids4Foam::petscHasHypre; then
    run_monolithic standard 0.142635 1e-5 40
    run_monolithic highOrder 0.130803 1e-4 80
else
    echo "Skipping the quasi-monolithic checks: they need OpenFOAM.com and a" \
         "PETSc build with hypre"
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
