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
# layeredPipeShear regression test
# Runs the default case, E2/E1 = 10, on a coarse mesh with the
# segregated and the PETSc SNES solution algorithms, each on
# one processor and on two, and checks the largest equivalent
# strain and stress, and that the shear stress is the only
# stress component in cylindrical coordinates that is loaded.
# ============================================================

# Tangential traction on the outer surface
TAU=4e6

# The test runs the tutorial mesh with half the block divisions in the radial
# and the circumferential directions, which is 6000 cells in place of 24 000.
# All the values below are for this mesh
N_CELLS=6000

# The largest equivalent strain and stress
REF_EPSILON_EQ=0.00123044408
REF_SIGMA_EQ=27343201.8
LOGGED_REL_ERR_MAX=1e-6

# The stress of every cell in cylindrical components, sigma:Transformed,
# relative to the tangential traction. The cylinder is in pure shear: the
# shear component, xy, reaches 3.95 times the traction and the largest of the
# other five components is 3e-8
SHEAR_STRESS_MIN=1
OTHER_STRESS_MAX=1e-6

SOLVER_LOGFILE="log.solids4Foam"
ALLRUN_LOGFILE="log.Allrun"
MESH_LOGFILE="log.blockMesh"

APPROACHES=(
    segregated
    petscSnes
)

# Each solution algorithm runs on one processor and then on the two of
# system/decomposeParDict, whose boundary cuts across the material interface.
# The parallel runs are held to the same references and tolerances
RUN_MODES=(
    serial
    parallel
)
N_PROCS=2

echo "============================================================"
echo "layeredPipeShear regression test"
echo "Mesh                           : ${N_CELLS} cells"
echo "Run modes                      : serial, parallel (${N_PROCS} processors)"
echo "Max epsilonEq, sigmaEq error   < ${LOGGED_REL_ERR_MAX}"
echo "Shear stress / traction        > ${SHEAR_STRESS_MIN}"
echo "Other stresses / traction      < ${OTHER_STRESS_MAX}"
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

    # Halve the block divisions of the mesh of the copy
    local mesh_dict="${CASE_DIR}/system/blockMeshDict"

    sed -e 's/(20 120 1)/(10 60 1)/' \
        -e 's/(30 120 1)/(15 60 1)/' \
        "${mesh_dict}" > "${mesh_dict}.tmp"
    mv "${mesh_dict}.tmp" "${mesh_dict}"
}

# The last value that the solver logged as "<label> = <value>"
logged_value() {
    { grep "$1" "${CASE_DIR}/${SOLVER_LOGFILE}" 2> /dev/null || true; } \
        | tail -n 1 \
        | awk -F '=' '{print $2}' \
        | tr -d '[:space:]'
}

# From a field of the stress in cylindrical components, as
# "shear<TAB>other": the largest magnitude of the shear component and the
# largest magnitude of the other five components over the cells, relative to
# the traction. The six components of a cell are xx, xy, xz, yy, yz and zz
stress_components() {
    local values

    values=$(solids4Foam::internalFieldValues "$1" 2> /dev/null) || return 1

    awk -v tau="${TAU}" '
    {
        v = ($1 < 0 ? -$1 : $1)
        if (NR % 6 == 2) {
            if (v > shear) { shear = v }
        } else if (v > other) {
            other = v
        }
    }
    END {
        if (NR == 0 || NR % 6 != 0) { exit 1 }
        printf "%.8g\t%.8g\n", shear/tau, other/tau
    }' <<< "${values}"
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

    # Allrun does not stop when a step fails, and the checks below read
    # results that a failed run may still have written. So the solver must
    # have finished, and no step that solids4Foam::runApplication ran may have
    # failed (solids4Foam::runParallel reports no failure; the End check
    # covers the parallel solver)
    if grep -q "^End[[:space:]]*$" "${CASE_DIR}/${SOLVER_LOGFILE}" \
        2> /dev/null
    then
        echo "PASS: the solver finished"
    else
        echo "FAIL: the solver did not finish; see" \
            "${CASE_DIR}/${SOLVER_LOGFILE}"
        failures=$((failures + 1))
    fi

    if [[ ! -r "${CASE_DIR}/${ALLRUN_LOGFILE}" ]]; then
        echo "FAIL: Could not read ${CASE_DIR}/${ALLRUN_LOGFILE}"
        failures=$((failures + 1))
    elif grep -q "failed with exit code" "${CASE_DIR}/${ALLRUN_LOGFILE}"
    then
        echo "FAIL: a step of Allrun failed; see ${CASE_DIR}/${ALLRUN_LOGFILE}"
        failures=$((failures + 1))
    else
        echo "PASS: every step of Allrun succeeded"
    fi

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

    # Two materials, each with its own law
    local n_laws
    n_laws=$({ grep -c "Selecting mechanical constitutive law" \
        "${CASE_DIR}/${SOLVER_LOGFILE}" 2> /dev/null || true; })

    if [[ "${n_laws}" == 2 ]]; then
        echo "PASS: the case constructed two mechanical constitutive laws"
    else
        echo "FAIL: the case constructed ${n_laws:-0} mechanical constitutive" \
            "laws, not two"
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

    # The stress in cylindrical components
    local latest_time stress_file result shear other

    latest_time=$(solids4Foam::latestTime "${CASE_DIR}")
    stress_file="${CASE_DIR}/${latest_time}/sigma:Transformed"

    if [[ -z "${latest_time}" || ! -f "${stress_file}" ]]; then
        echo "FAIL: Could not find the stress in cylindrical components"
        failures=$((failures + 1))
    elif ! result=$(stress_components "${stress_file}"); then
        echo "FAIL: Could not read the stress in cylindrical components"
        failures=$((failures + 1))
    else
        IFS=$'\t' read -r shear other <<< "${result}"

        if awk "BEGIN {exit !(${shear} > ${SHEAR_STRESS_MIN} \
            && ${other} < ${OTHER_STRESS_MAX})}"
        then
            printf "PASS: Only the shear stress is loaded: %.6g of the" \
                "${shear}"
        else
            printf "FAIL: Not only the shear stress is loaded: %.6g of the" \
                "${shear}"
            failures=$((failures + 1))
        fi
        printf " traction, against %.3g for the other components\n" "${other}"
    fi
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
