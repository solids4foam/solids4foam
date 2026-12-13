#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "${SCRIPT_DIR}/../../../applications/scripts/solids4FoamScripts.sh"

# GNU sed, for the in-place edits below
solids4Foam::requireGnuSed
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
CASE_DIR="${REGRESSION_ROOT}/main"

# ============================================================
# Hron-Turek FSI3 regression test
# ============================================================

# Shortened regression run: 100 time-steps, coupled from t = 0, with the FSI3
# inflow ramped up over the run. The benchmark keeps the plate fixed until
# t = 2, which would take 2000 fluid time-steps before the first coupled one;
# here the ramped start-up loads and bends the plate from the first step.
REG_END_TIME=0.1

# Regression tolerances
# At the end time, the results of the velocityLaplacian fluid mesh motion
# (OpenFOAM.org and foam-extend) differ from those of the pseudo-solid motion
# (OpenFOAM.com with PETSc) by 6e-5 of the tip displacement, 2e-5 of Fx and
# 3e-3 of Fy, and those of an FSI tolerance of 1e-6 instead of 1e-5 by less.
# The tip displacement tolerance is 1.4% of the reference
DISP_TOL=2e-6
# The force tolerances are relative to the reference. Fx is dominated by the
# cylinder drag; Fy, which comes from the asymmetry of the channel about the
# cylinder and plate, is two orders of magnitude smaller, and so is given a
# wider tolerance
FX_REL_TOL=1e-3
FY_REL_TOL=1e-2

# Reference values at REG_END_TIME
# The force references are the total force on the plate and cylinder, in N
# before the plotting depth correction. All references use the benchmark
# St. Venant-Kirchhoff law and FSI3 interface tolerance of 1e-5.
# The displacement and force values are from OpenFOAM-v2512 with PETSc, with
# the pseudo-solid fluid mesh motion
REF_TIP_UY=-0.000143503
REF_FX=7.55377
REF_FY=-0.0479641

# foam-extend uses GGI rather than AMI for the interface interpolation and has
# its own references, from the foam-extend-4.1 CI run with velocityLaplacian:
# its tip displacement is 7% larger and its Fy 34% larger than those above
if [[ "${WM_PROJECT:-}" == "foam" ]]; then
    REF_TIP_UY=-0.000153307
    REF_FX=7.54501
    REF_FY=-0.0642456
fi

ALLRUN_LOGFILE="log.Allrun"
DISP_FILE="postProcessing/0/solidPointDisplacement_pointDisp.dat"

echo "============================================================"
echo "Hron-Turek FSI3 regression test"
echo "Regression end time         = ${REG_END_TIME}"
echo "Tip Uy tolerance            < ${DISP_TOL}"
echo "Final Fx relative tolerance < ${FX_REL_TOL}"
echo "Final Fy relative tolerance < ${FY_REL_TOL}"
echo "============================================================"
echo

prepare_case() {
    rm -rf "${CASE_DIR}"
    mkdir -p "${CASE_DIR}"

    for item in "${SCRIPT_DIR}"/*; do
        base_item=$(basename "${item}")
        if [[ "${base_item}" == "regressionTests" || "${base_item}" == "verification" ]]; then
            continue
        fi
        cp -a "${item}" "${CASE_DIR}/"
    done
    solids4Foam::restoreCaseVariantInCopy "${SCRIPT_DIR}" "${CASE_DIR}"

    "${SOLIDS4FOAM_SED}" -i "s/^\(endTime[[:space:]]*\).*/\1${REG_END_TIME};/" "${CASE_DIR}/system/controlDict"

    # Couple from the start, with the inflow ramped up to that of FSI3 over
    # the run
    "${SOLIDS4FOAM_SED}" -i \
        -e "s/^\([[:space:]]*maxValue[[:space:]]*\).*/\13;/" \
        -e "s/^\([[:space:]]*transitionPeriod[[:space:]]*\).*/\1${REG_END_TIME};/" \
        "${CASE_DIR}/0/fluid/U.dirichletNeumann"
    "${SOLIDS4FOAM_SED}" -i \
        -e "s/^\([[:space:]]*coupled[[:space:]]*\).*/\1yes;/" \
        -e "/^[[:space:]]*couplingStartTime[[:space:]]/d" \
        "${CASE_DIR}/constant/fsiProperties.iqnils"
}

run_case() {
    (
        cd "${CASE_DIR}"
        ./Allclean > /dev/null 2>&1 || true
        ./Allrun > "${ALLRUN_LOGFILE}" 2>&1
    )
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

extract_final_tip_uy() {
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

prepare_case
run_case

# A skip is only valid if the tutorial declared one in the Allrun log. Anything
# else that leaves the expected output missing or incomplete is a failure.
if solids4Foam::regressionCaseSkipped "${CASE_DIR}/${ALLRUN_LOGFILE}"; then
    echo "Skipping regression checks because the tutorial skipped in this environment"
    exit 0
fi

tip_time=$(latest_numeric_time "${CASE_DIR}/${DISP_FILE}" || true)

if [[ -z "${tip_time}" ]]; then
    echo "FAIL: the case did not run or did not complete in this environment:"
    echo "      displacement output is missing and the tutorial did not declare a skip"
    echo "      (see ${CASE_DIR}/${ALLRUN_LOGFILE})"
    exit 1
fi

if ! awk "BEGIN {exit !(${tip_time} + 0 >= ${REG_END_TIME})}"; then
    echo "FAIL: the tip displacement history stops at t = ${tip_time}, short of the"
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

tip_uy=$(extract_final_tip_uy)
force_components=$(extract_final_force_components "${force_file}")

if [[ -z "${tip_uy}" ]]; then
    echo "FAIL: Could not extract tip displacement"
    exit 1
fi

if [[ -z "${force_components}" ]]; then
    echo "FAIL: Could not extract the force components from ${force_file}"
    exit 1
fi

final_fx=$(awk '{print $1}' <<< "${force_components}")
final_fy=$(awk '{print $2}' <<< "${force_components}")

tip_uy_diff_abs=$(abs "$(awk "BEGIN {print ${tip_uy} - ${REF_TIP_UY}}")")
final_fx_diff_rel=$(abs "$(awk "BEGIN {print (${final_fx} - ${REF_FX})/${REF_FX}}")")
final_fy_diff_rel=$(abs "$(awk "BEGIN {print (${final_fy} - ${REF_FY})/${REF_FY}}")")

failures=0

if awk "BEGIN {exit !(${tip_uy_diff_abs} < ${DISP_TOL})}"; then
    printf "PASS: final tip Uy = %.6g\n" "${tip_uy}"
else
    printf "FAIL: final tip Uy = %.6g\n" "${tip_uy}"
    failures=$((failures + 1))
fi

if awk "BEGIN {exit !(${final_fx_diff_rel} < ${FX_REL_TOL})}"; then
    printf "PASS: final Fx = %.6g\n" "${final_fx}"
else
    printf "FAIL: final Fx = %.6g\n" "${final_fx}"
    failures=$((failures + 1))
fi

if awk "BEGIN {exit !(${final_fy_diff_rel} < ${FY_REL_TOL})}"; then
    printf "PASS: final Fy = %.6g\n" "${final_fy}"
else
    printf "FAIL: final Fy = %.6g\n" "${final_fy}"
    failures=$((failures + 1))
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
