#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
CASE_DIR="${REGRESSION_ROOT}/main"
SOLIDS4FOAM_SCRIPTS="${SCRIPT_DIR}/../../../../applications/scripts/solids4FoamScripts.sh"

if [[ -f "${SOLIDS4FOAM_SCRIPTS}" ]]; then
    source "${SOLIDS4FOAM_SCRIPTS}"
fi

# ============================================================
# multiMaterialPlate regression test
# Runs the default case, with a mid-layer of thickness
# h = 0.01W, on a coarse mesh with the segregated and the
# PETSc SNES solution algorithms, each on one processor and
# on two, and checks the largest equivalent strain and stress
# and the normal stress sampled along the two interfaces.
# ============================================================

W=0.03
SIGMA0=1e6

# The test runs level 1 of the mesh family of the verification study: a
# quarter of the block divisions of the tutorial mesh in each direction, which
# is 11 100 cells in place of 177 600. All the references below were recorded
# on this mesh with OpenFOAM.com v2412
N_CELLS=11100

# The largest equivalent strain and stress, as logged by the solver. They are
# found at the singular points, so they grow with the mesh density and mean
# nothing beyond this mesh, but they are sensitive to any change in the
# solution and do not pass through the sample utility. The references are the
# values of PETSc SNES, which the three forks give to eight figures on one
# processor and on two. The same references hold the segregated solution,
# which stops at rTol = 1e-9: on the three forks its stress is between 8e-6
# and 1.1e-5 below them, and its strain between 5e-6 and 7e-6
REF_EPSILON_EQ=0.000479844861
REF_SIGMA_EQ=4078270.50
LOGGED_REL_ERR_MAX=5e-5

# Equilibrium: the mean of the normal stress over an interface is the applied
# stress, whatever the materials. The trapezoidal rule over the sampled points
# gives 1 + 1.1e-4 and 1 + 1.2e-4 on this mesh on the three forks; with
# OpenFOAM.com this error falls to 2e-6 on the tutorial mesh. Where the sample
# utility does not write the last point of the line, on the symmetry plane,
# the stress is taken as uniform from the last sampled point to the symmetry
# plane, where its gradient is zero
MEAN_STRESS_ERR_MAX=5e-4

# The order of the singularity is fitted in R_MIN < r/W < R_MAX, as in the
# plots of the tutorial, and compared with the orders recorded on this mesh,
# which OpenFOAM.org 9 reproduces. They are not the orders of the tutorial
# mesh, 0.2876 and 0.2191, nor the analytical ones, 0.2823 and 0.2392: the
# comparison with the analytical order is part of the verification study.
# This check is skipped on foam-extend, because its sample utility
# interpolates the stress next to the free edge differently: for a solution
# that is the same to eleven figures, the sampled stress differs by up to 0.3%
# in the fitted range and the orders, 0.3879 and 0.3023, by 1.1% and 1.3%
R_MIN=1e-4
R_MAX=3e-4
REF_ORDER13=0.383539
REF_ORDER23=0.298492
ORDER_REL_ERR_MAX=0.01

# Further from the free edge, the stress has a local minimum and then a local
# maximum, where the two interfaces carry nearly the same stress. foam-extend
# 4.1 is within 6e-4 of these values. They are within 2e-3 of those of the
# tutorial mesh, 0.99869, 1.09742, 0.80732 and 1.09989, which agree with
# Figure 11 of Tuković et al. (2013)
REF_MIN13=0.999208
REF_MAX13=1.097492
REF_MIN23=0.808691
REF_MAX23=1.100102
EXTREMA_REL_ERR_MAX=0.01

SOLVER_LOGFILE="log.solids4Foam"
ALLRUN_LOGFILE="log.Allrun"
MESH_LOGFILE="log.blockMesh"

APPROACHES=(
    segregated
    petscSnes
)

# Each solution algorithm runs on one processor and then on the two of
# system/decomposeParDict, whose boundary cuts across the material interfaces.
# The parallel runs are held to the same references: on the three forks their
# largest equivalent strain and stress are within 3e-6 of those of the serial
# runs, and the sampled stress gives the same values to five figures
RUN_MODES=(
    serial
    parallel
)
N_PROCS=2

echo "============================================================"
echo "multiMaterialPlate regression test"
echo "Mesh                          : ${N_CELLS} cells"
echo "Run modes                     : serial, parallel (${N_PROCS} processors)"
echo "Max epsilonEq, sigmaEq error  < ${LOGGED_REL_ERR_MAX}"
echo "Mean interface stress error   < ${MEAN_STRESS_ERR_MAX}"
echo "Singularity order error       < ${ORDER_REL_ERR_MAX}"
echo "Local stress extrema error    < ${EXTREMA_REL_ERR_MAX}"
echo "============================================================"
echo

prepare_case() {
    rm -rf "${CASE_DIR}"
    mkdir -p "${CASE_DIR}"

    # The verification study is not copied: it is not needed here, and it may
    # hold the cases and the sampled stress of an earlier study
    for item in "${SCRIPT_DIR}"/*; do
        base_item=$(basename "${item}")
        if [[ "${base_item}" == "regressionTests" \
            || "${base_item}" == "verification" ]]; then
            continue
        fi
        cp -a "${item}" "${CASE_DIR}/"
    done

    # Coarsen the mesh of the copy to level 1 of the mesh family
    local mesh_dict="${CASE_DIR}/system/blockMeshDict.threeMaterials.m4"

    sed -e 's/(120 240 1)/(30 60 1)/' \
        -e 's/(nxMid 240 1)/(nxMid 60 1)/' \
        -e 's/0\.01, 500, 250/0.01, 125, 250/' \
        "${mesh_dict}" > "${mesh_dict}.tmp"
    mv "${mesh_dict}.tmp" "${mesh_dict}"
}

sample_file() {
    find "${CASE_DIR}" -name "$1_sigma.xy" | sort | tail -n 1
}

# The last value that the solver logged as "<label> = <value>"
logged_value() {
    { grep "$1" "${CASE_DIR}/${SOLVER_LOGFILE}" 2> /dev/null || true; } \
        | tail -n 1 \
        | awk -F '=' '{print $2}' \
        | tr -d '[:space:]'
}

# From a sampled interface stress, as "mean<TAB>order<TAB>min<TAB>max": the
# mean of sigma_xx/sigma0 over the interface, the order fitted in
# R_MIN < r/W < R_MAX, the minimum in 1e-4 < r/W < 1e-2 and the maximum in
# 2e-3 < r/W < 1e-1
interface_stress() {
    awk -v W="${W}" -v sigma0="${SIGMA0}" -v rMin="${R_MIN}" -v rMax="${R_MAX}" '
    NF >= 7 {
        r = $1/W
        s = $2/sigma0

        if (n > 0) { integral += 0.5*(s + sPrev)*(r - rPrev) }
        n++
        rPrev = r
        sPrev = s

        if (r > rMin && r < rMax && s > 0) {
            x = log(r); y = log(s)
            m++; sx += x; sy += y; sxx += x*x; sxy += x*y
        }
        if (r > 1e-4 && r < 1e-2 && (!haveMin || s < sMin)) {
            sMin = s; haveMin = 1
        }
        if (r > 2e-3 && r < 1e-1 && (!haveMax || s > sMax)) {
            sMax = s; haveMax = 1
        }
    }
    END {
        if (n < 2 || m < 2 || !haveMin || !haveMax) { exit 1 }
        integral += sPrev*(1 - rPrev)
        printf "%.8g\t%.8g\t%.8g\t%.8g\n", integral, \
            -(m*sxy - sx*sy)/(m*sxx - sx*sx), sMin, sMax
    }' "$1"
}

# PASS if |value - reference| < tolerance*|scale|
check_value() {
    local label="$1" value="$2" reference="$3" scale="$4" tolerance="$5"
    local err

    err=$(awk "BEGIN {d = (${value}) - (${reference}); \
        if (d < 0) d = -d; s = (${scale}); if (s < 0) s = -s; \
        printf \"%.6g\", d/s}")

    if awk "BEGIN {exit !(${err} < ${tolerance})}"; then
        printf "PASS: %s = %.9g (reference %.9g, error %.3g)\n" \
            "${label}" "${value}" "${reference}" "${err}"
    else
        printf "FAIL: %s = %.9g (reference %.9g, error %.3g)\n" \
            "${label}" "${value}" "${reference}" "${err}"
        failures=$((failures + 1))
    fi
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

# check_case <run mode>
check_case() {
    local run_mode="$1"

    # A parallel run is one on the processors of system/decomposeParDict
    if [[ "${run_mode}" == "parallel" ]]; then
        if grep -Eq "^nProcs[[:space:]]*:[[:space:]]*${N_PROCS}[[:space:]]*$" \
            "${CASE_DIR}/${SOLVER_LOGFILE}" 2> /dev/null
        then
            echo "PASS: the solver ran on ${N_PROCS} processors"
        else
            echo "FAIL: the solver did not run on ${N_PROCS} processors"
            failures=$((failures + 1))
        fi
    fi

    # Three materials, each with its own law
    local n_laws
    n_laws=$({ grep -c "Selecting mechanical constitutive law" \
        "${CASE_DIR}/${SOLVER_LOGFILE}" 2> /dev/null || true; })

    if [[ "${n_laws}" == 3 ]]; then
        echo "PASS: the case constructed three mechanical constitutive laws"
    else
        echo "FAIL: the case constructed ${n_laws:-0} mechanical constitutive" \
            "laws, not three"
        failures=$((failures + 1))
    fi

    # The coarse mesh that the references were recorded on
    local n_cells
    n_cells=$({ grep "nCells:" "${CASE_DIR}/${MESH_LOGFILE}" 2> /dev/null \
        || true; } | head -n 1 | awk '{print $2}')

    if [[ "${n_cells}" == "${N_CELLS}" ]]; then
        echo "PASS: the mesh has ${N_CELLS} cells"
    else
        echo "FAIL: the mesh has ${n_cells:-an unknown number of} cells," \
            "not ${N_CELLS}"
        failures=$((failures + 1))
    fi

    # The largest equivalent strain and stress
    local epsilon_eq sigma_eq

    epsilon_eq=$(logged_value "Max epsilonEq")
    sigma_eq=$(logged_value "Max sigmaEq (von Mises stress)")

    if [[ -z "${epsilon_eq}" || -z "${sigma_eq}" ]]; then
        echo "FAIL: Could not find the largest equivalent strain and stress" \
            "in ${SOLVER_LOGFILE}"
        failures=$((failures + 1))
    else
        check_value "Max epsilonEq" "${epsilon_eq}" \
            "${REF_EPSILON_EQ}" "${REF_EPSILON_EQ}" "${LOGGED_REL_ERR_MAX}"
        check_value "Max sigmaEq" "${sigma_eq}" \
            "${REF_SIGMA_EQ}" "${REF_SIGMA_EQ}" "${LOGGED_REL_ERR_MAX}"
    fi

    local interface data_file result mean order s_min s_max
    local ref_order ref_min ref_max

    for interface in 13 23; do
        data_file="$(sample_file "interface${interface}")"

        if [[ -z "${data_file}" || ! -f "${data_file}" ]]; then
            echo "FAIL: Could not find the sampled stress of interface" \
                "${interface}"
            failures=$((failures + 1))
            continue
        fi

        if ! result=$(interface_stress "${data_file}"); then
            echo "FAIL: Could not extract the stress of interface ${interface}"
            failures=$((failures + 1))
            continue
        fi

        IFS=$'\t' read -r mean order s_min s_max <<< "${result}"

        if [[ "${interface}" == 13 ]]; then
            ref_order="${REF_ORDER13}"
            ref_min="${REF_MIN13}"
            ref_max="${REF_MAX13}"
        else
            ref_order="${REF_ORDER23}"
            ref_min="${REF_MIN23}"
            ref_max="${REF_MAX23}"
        fi

        check_value "Interface ${interface}: mean stress" \
            "${mean}" 1 1 "${MEAN_STRESS_ERR_MAX}"

        # Not on foam-extend, where the sample utility interpolates the stress
        # next to the free edge differently
        if [[ "${WM_PROJECT:-}" == "foam" ]]; then
            echo "SKIP: Interface ${interface}: singularity order (the" \
                "foam-extend sample utility interpolates the stress next to" \
                "the free edge differently)"
        else
            check_value "Interface ${interface}: singularity order" \
                "${order}" "${ref_order}" "${ref_order}" \
                "${ORDER_REL_ERR_MAX}"
        fi

        check_value "Interface ${interface}: local minimum stress" \
            "${s_min}" "${ref_min}" "${ref_min}" "${EXTREMA_REL_ERR_MAX}"
        check_value "Interface ${interface}: local maximum stress" \
            "${s_max}" "${ref_max}" "${ref_max}" "${EXTREMA_REL_ERR_MAX}"
    done
}

failures=0

if [ "$CHECK_ONLY" = false ]; then
    prepare_case

    for approach in "${APPROACHES[@]}"; do
        for run_mode in "${RUN_MODES[@]}"; do
            echo
            echo "------------------------------------------------------------"
            echo "Testing approach: ${approach}, ${run_mode}"
            echo "------------------------------------------------------------"

            # A run that fails is reported by the checks, not by stopping here
            ( cd "${CASE_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
            (
                cd "${CASE_DIR}"
                ./Allrun "${approach}" "${run_mode}" \
                    > "${ALLRUN_LOGFILE}" 2>&1
            ) || true

            if solids4Foam::regressionCaseSkipped \
                "${CASE_DIR}/${ALLRUN_LOGFILE}"
            then
                echo "Skipping ${approach} because it is unavailable in" \
                    "this environment"
                continue
            fi

            check_case "${run_mode}"
        done
    done

    ( cd "${CASE_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
else
    echo "Running in check-only mode: skipping Allclean and Allrun"

    if solids4Foam::regressionCaseSkipped "${CASE_DIR}/${ALLRUN_LOGFILE}"; then
        echo "Skipping regression checks because the tutorial skipped in this environment"
        exit 0
    fi

    # The run mode of the case that was left in place, from what Allrun prints
    run_mode="serial"
    if grep -q "^Running in parallel" "${CASE_DIR}/${ALLRUN_LOGFILE}" \
        2> /dev/null
    then
        run_mode="parallel"
    fi

    check_case "${run_mode}"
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
