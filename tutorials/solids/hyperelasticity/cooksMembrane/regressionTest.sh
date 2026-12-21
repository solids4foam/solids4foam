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
# Hyperelastic cooksMembrane regression test
# Checks the vertical displacement of the reference point, the mid-point of
# the loaded edge, at the end of the loading.
# ============================================================

# ------------------------------------------------------------
# Regression tolerances
# ------------------------------------------------------------

# solids4foam gives 0.0146148 m on the 24 x 24 mesh with both approaches
# (OpenFOAM-v2512). The band is +/- 0.5% about this value. For comparison,
# Abaqus CPE4H gives 0.0146183 m on a mesh with the same number of cells
# (576), and the mesh-converged deal.II Q2 value is 0.01474 m; see
# reference/abaqus_tipDisplacement.dat and reference/dealII_tipDisplacement.dat
REF_DISP_MIN=0.01454
REF_DISP_MAX=0.01469

# The mixed displacement-pressure approach (petscSnesPressure) gives
# 0.014657 m on OpenFOAM.com (v2312 macOS, v2512 Linux) and OpenFOAM.org
# (OpenFOAM-9 CI), and 0.0146554 m on foam-extend 4.1 (CI), with PETSc. It
# must also lie within 0.2 % of 0.014657 m, as for the mixed arm of
# LandEtAl2015/problem2
MIXED_REF_DISP=0.014657
MIXED_REL_TOL=2e-3

# The load is fully applied at the end time
END_TIME=30

ALLRUN_LOGFILE="log.Allrun"
SOLVER_LOGFILE="log.solids4Foam"

APPROACHES=(
    segregated
    petscSnes
    petscSnesPressure
)

# The ddtSchemes (backward) and d2dt2Schemes (steadyState) defaults of this
# case differ. OpenFOAM's fvc::d2dt2 takes its scheme from ddtSchemes, so the
# solid models use fvcD2dt2Compat, which takes it from d2dt2Schemes as
# fvm::d2dt2 does (#502). Test-fvcD2dt2 checks the two agree on this mesh for
# each of these d2dt2Schemes defaults
FVC_D2DT2_DIR="${REGRESSION_ROOT}/fvcD2dt2"
FVC_D2DT2_SCHEMES=(
    steadyState
    Euler
)

echo "============================================================"
echo "cooksMembrane (hyperelastic) regression test"
echo "Reference point displacement in [${REF_DISP_MIN}, ${REF_DISP_MAX}] m"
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

check_solver_log() {
    local approach="$1"
    local log_file="${CASE_DIR}/${SOLVER_LOGFILE}"

    if [[ ! -f "${log_file}" ]]; then
        echo "FAIL: Could not find ${SOLVER_LOGFILE} for ${approach}"
        return 1
    fi

    if grep -qE 'FOAM FATAL|^ERROR$|\[stack trace\]' "${log_file}" \
        || ! grep -q '^End' "${log_file}"
    then
        echo "FAIL: solids4Foam did not complete for ${approach}"
        return 1
    fi

    # The mixed approach must converge every load increment without a
    # failed linear solve
    if [[ "${approach}" == "petscSnesPressure" ]] \
    && { grep -q 'Nonlinear solve did not converge' "${log_file}" \
         || grep -q 'Linear solve did not converge' "${log_file}"; }
    then
        echo "FAIL: ${approach} did not converge cleanly"
        return 1
    fi

    return 0
}

check_ref_disp() {
    local approach="$1"
    local value_file
    local final_time
    local ref_disp

    value_file=$(find "${CASE_DIR}/postProcessing" -name 'solidPointDisplacement_pointDisp.dat' -print 2>/dev/null | tail -n 1)
    if [[ -z "${value_file}" ]]; then
        echo "FAIL: Could not find point displacement output for ${approach}"
        return 1
    fi

    final_time=$(awk 'END {print $1}' "${value_file}")
    ref_disp=$(awk 'END {print $3}' "${value_file}")

    if [[ -z "${ref_disp}" ]]; then
        echo "FAIL: Could not extract reference point displacement for ${approach}"
        return 1
    fi

    if ! awk "BEGIN {exit !(${final_time} == ${END_TIME})}"; then
        echo "FAIL: Final time = ${final_time}, expected ${END_TIME} (${approach})"
        return 1
    fi

    if [[ "${approach}" == "petscSnesPressure" ]] \
    && ! awk "BEGIN {exit !((${ref_disp} - ${MIXED_REF_DISP})^2 \
        <= (${MIXED_REL_TOL}*${MIXED_REF_DISP})^2)}"
    then
        printf "FAIL: Reference point displacement = %.6g (%s), not within" \
            "${ref_disp}" "${approach}"
        printf " %g of %g\n" "${MIXED_REL_TOL}" "${MIXED_REF_DISP}"
        return 1
    fi

    if awk "BEGIN {exit !(${ref_disp} >= ${REF_DISP_MIN} && ${ref_disp} <= ${REF_DISP_MAX})}"; then
        printf "PASS: Reference point displacement = %.6g (%s)\n" "${ref_disp}" "${approach}"
        return 0
    fi

    printf "FAIL: Reference point displacement = %.6g (%s)\n" "${ref_disp}" "${approach}"
    return 1
}

check_fvc_d2dt2() {
    local scheme

    # errexit does not apply inside this function, as it is called from an
    # if statement, so each step checks for failure
    if ! rm -rf "${FVC_D2DT2_DIR}" \
        || ! mkdir -p "${FVC_D2DT2_DIR}" \
        || ! cp -a "${SCRIPT_DIR}/0" "${SCRIPT_DIR}/constant" \
            "${SCRIPT_DIR}/system" "${FVC_D2DT2_DIR}/"
    then
        echo "FAIL: Could not prepare the Test-fvcD2dt2 case"
        return 1
    fi

    if ! ( cd "${FVC_D2DT2_DIR}" \
        && solids4Foam::convertCaseFormat . > log.convertCaseFormat 2>&1 \
        && blockMesh > log.blockMesh 2>&1 )
    then
        echo "FAIL: Could not create the mesh for Test-fvcD2dt2"
        return 1
    fi

    for scheme in "${FVC_D2DT2_SCHEMES[@]}"; do
        # An attached -i suffix is portable to both GNU and BSD (macOS) sed
        sed -i.bak \
            "/^d2dt2Schemes/,/^}/s/\(default[[:space:]]*\).*;/\1${scheme};/" \
            "${FVC_D2DT2_DIR}/system/fvSchemes"
        rm -f "${FVC_D2DT2_DIR}/system/fvSchemes.bak"

        if ! sed -n '/^d2dt2Schemes/,/^}/p' \
            "${FVC_D2DT2_DIR}/system/fvSchemes" \
            | grep -qE "^[[:space:]]*default[[:space:]]+${scheme};"
        then
            echo "FAIL: Could not set the d2dt2Schemes default to ${scheme}"
            return 1
        fi

        if ( cd "${FVC_D2DT2_DIR}" \
            && Test-fvcD2dt2 > "log.Test-fvcD2dt2.${scheme}" 2>&1 )
        then
            echo "PASS: Test-fvcD2dt2 (d2dt2Schemes default ${scheme})"
        else
            echo "FAIL: Test-fvcD2dt2 (d2dt2Schemes default ${scheme}); see" \
                "${FVC_D2DT2_DIR}/log.Test-fvcD2dt2.${scheme}"
            return 1
        fi
    done

    rm -rf "${FVC_D2DT2_DIR}"
    return 0
}

failures=0

if [ "$CHECK_ONLY" = false ]; then
    echo "------------------------------------------------------------"
    echo "Testing fvcD2dt2Compat against fvm::d2dt2"
    echo "------------------------------------------------------------"
    if ! check_fvc_d2dt2; then
        failures=$((failures + 1))
    fi

    prepare_case
    for approach in "${APPROACHES[@]}"; do
        echo
        echo "------------------------------------------------------------"
        echo "Testing approach: ${approach}"
        echo "------------------------------------------------------------"

        ( cd "${CASE_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
        ( cd "${CASE_DIR}" && ./Allrun "${approach}" > "${ALLRUN_LOGFILE}" 2>&1 )

        if solids4Foam::regressionCaseSkipped "${CASE_DIR}/${ALLRUN_LOGFILE}"; then
            echo "Skipping ${approach} because it is unavailable in this environment"
            continue
        fi

        if ! check_solver_log "${approach}"; then
            failures=$((failures + 1))
            continue
        fi

        if ! check_ref_disp "${approach}"; then
            failures=$((failures + 1))
        fi
    done
else
    echo "Running in check-only mode: skipping Allclean and Allrun"
    if solids4Foam::regressionCaseSkipped "${CASE_DIR}/${ALLRUN_LOGFILE}"; then
        echo "Skipping regression checks because the tutorial skipped in this environment"
        exit 0
    fi

    if ! check_solver_log "check-only"; then
        failures=$((failures + 1))
    elif ! check_ref_disp "check-only"; then
        failures=$((failures + 1))
    fi
fi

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
