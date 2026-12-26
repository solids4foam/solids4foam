#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
SOLIDS4FOAM_SCRIPTS="${SCRIPT_DIR}/../../../../applications/scripts/solids4FoamScripts.sh"

if [[ -f "${SOLIDS4FOAM_SCRIPTS}" ]]; then
    source "${SOLIDS4FOAM_SCRIPTS}"
fi

# ============================================================
# narrowTmember regression test
# Runs the petscSnes (default) and segregated variants and checks the
# final solver extrema reported in the log.
# Also checks the fixedDisplacementZeroShear condition at finite strain: with a
# soft neo-Hookean material and one load step, the updated and the total
# Lagrangian models with PETSc SNES must give the same stress. So must
# normalDisplacementZeroShear, with a zero normal displacement, in place of
# fixedDisplacementZeroShear.
# The finite strain cases need PETSc and are skipped where petscSnes is.
# ============================================================

SIGMA_MIN=1.3e7
SIGMA_MAX=1.7e7

# Relative tolerance between the two finite strain models
FINITE_STRAIN_REL_TOL=1e-4

SOLVER_LOGFILE="log.solids4Foam"
ALLRUN_LOGFILE="log.Allrun"

echo "============================================================"
echo "narrowTmember regression test"
echo "Max sigmaEq in [${SIGMA_MIN}, ${SIGMA_MAX}]"
echo "============================================================"
echo

prepare_case() {
    local CASE_DIR="$1"
    local item base_item

    rm -rf "${CASE_DIR}"
    mkdir -p "${CASE_DIR}"

    for item in "${SCRIPT_DIR}"/*; do
        base_item=$(basename "${item}")
        if [[ "${base_item}" == "regressionTests" ]]; then
            continue
        fi
        cp -a "${item}" "${CASE_DIR}/"
    done

    solids4Foam::restoreCaseVariantInCopy "${SCRIPT_DIR}" "${CASE_DIR}"
}

# Prepare and run a finite strain variant of the case
# Arguments: case directory, solid model, field that is solved for, and the
# condition on the symmetry planes
run_finite_strain_case() {
    local dir="$1" model="$2" field="$3" condition="$4"

    prepare_case "${dir}"
    (
        cd "${dir}"
        ./Allclean > /dev/null 2>&1 || true
        if [[ "${condition}" == "normalDisplacementZeroShear" ]]; then
            sed -i.bak "s/fixedDisplacementZeroShear;/${condition};\\
        normalDisplacement uniform 0;/" 0/D
            rm -f 0/D.bak
        fi
        if [[ "${field}" != "D" ]]; then
            sed "s/^\( *object *\)D;/\1${field};/" 0/D > "0/${field}"
            rm -f 0/D
        fi
        sed -i.bak "s/linearGeometryTotalDisplacement/${model}/" \
            constant/solidProperties
        sed -i.bak \
            -e "s/linearElastic;/neoHookeanElastic;/" -e "s/210e+09/1e+08/" \
            constant/mechanicalProperties
        sed -i.bak "s/^    D$/    ${field}/" system/fvSolution
        sed -i.bak "s/default  *none;/default leastSquaresS4f;/" \
            system/fvSchemes
        # Do not run, and so fail, if the material was not changed
        grep -q "neoHookeanElastic;" constant/mechanicalProperties \
            && grep -q "1e+08" constant/mechanicalProperties \
            && grep -q "${condition};" "0/${field}" \
            && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1
    ) || true
}

TL_DIR="${REGRESSION_ROOT}/totalLagrangian"
UL_DIR="${REGRESSION_ROOT}/updatedLagrangian"
TL_NORMAL_DIR="${REGRESSION_ROOT}/totalLagrangianNormal"
UL_NORMAL_DIR="${REGRESSION_ROOT}/updatedLagrangianNormal"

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

if [ "$CHECK_ONLY" = true ]; then
    echo "Running in check-only mode: skipping Allclean and Allrun"
fi

extract_max_sigma() {
    # A missing solver log or a log without the expected line is reported as an
    # empty result, so that the check below can fail with a clear message
    { grep "Max sigmaEq (von Mises stress)" "$1/${SOLVER_LOGFILE}" \
        2> /dev/null || true; } \
        | tail -n 1 \
        | awk '{print $NF}'
}

# Clean a case, but keep its logs, which the check-only mode reads
clean_case() {
    local dir="$1"

    if [ "$CHECK_ONLY" = false ]; then
        (
            cd "${dir}"
            mkdir keptLogs
            mv log.* keptLogs/ 2> /dev/null
            ./Allclean > /dev/null 2>&1 || true
            mv keptLogs/log.* . 2> /dev/null
            rmdir keptLogs
        ) || true
    fi
}

failures=0

# Variants that the tutorial skipped
skipped=""

run_and_check() {
    local variant="$1"
    local case_dir="${REGRESSION_ROOT}/${variant}"
    local sigma

    if [ "$CHECK_ONLY" = false ]; then
        prepare_case "${case_dir}"
        ( cd "${case_dir}" && ./Allclean > /dev/null 2>&1 ) || true
        if ! ( cd "${case_dir}" \
            && ./Allrun "${variant}" > "${ALLRUN_LOGFILE}" 2>&1 )
        then
            echo "FAIL [${variant}]: Allrun failed" \
                "(see ${case_dir}/${ALLRUN_LOGFILE})"
            failures=$((failures + 1))
            return 0
        fi
    fi

    # A skip is only valid if the tutorial declared one in the Allrun log.
    # Anything else that leaves the expected output missing is a failure.
    if solids4Foam::regressionCaseSkipped "${case_dir}/${ALLRUN_LOGFILE}"; then
        echo "SKIP [${variant}]: the tutorial skipped in this environment"
        skipped="${skipped} ${variant}"
        return 0
    fi

    sigma=$(extract_max_sigma "${case_dir}")

    if [[ -z "${sigma}" ]]; then
        echo "FAIL [${variant}]: no 'Max sigmaEq' line was found in"
        echo "      ${case_dir}/${SOLVER_LOGFILE}"
        echo "      and the tutorial did not declare a skip"
        echo "      (see ${case_dir}/${ALLRUN_LOGFILE})"
        failures=$((failures + 1))
        return 0
    fi

    if awk "BEGIN {exit !(${sigma} >= ${SIGMA_MIN} && ${sigma} <= ${SIGMA_MAX})}"
    then
        printf "PASS [%s]: Max sigmaEq = %.6g\n" "${variant}" "${sigma}"
    else
        printf "FAIL [%s]: Max sigmaEq = %.6g\n" "${variant}" "${sigma}"
        failures=$((failures + 1))
    fi

    clean_case "${case_dir}"
}

run_and_check petscSnes
run_and_check segregated

# Compare the stress of a finite strain case with that of the total Lagrangian
# model with fixedDisplacementZeroShear
check_finite_strain() {
    local label="$1" dir="$2" value

    value=$(extract_max_sigma "${dir}")

    if [[ -n "${sigmaTL}" && -n "${value}" ]] \
        && grep -q "^End" "${TL_DIR}/${SOLVER_LOGFILE}" \
        && grep -q "^End" "${dir}/${SOLVER_LOGFILE}" \
        && awk "BEGIN {e = ${value}/${sigmaTL} - 1; \
            exit !(e*e <= ${FINITE_STRAIN_REL_TOL}^2)}"
    then
        echo "PASS: finite strain, ${label}: Max sigmaEq = ${value}" \
            "(${sigmaTL} expected)"
    else
        echo "FAIL: finite strain, ${label}: Max sigmaEq = '${value}'" \
            "('${sigmaTL}' expected)"
        failures=$((failures + 1))
    fi
}

if [[ "${skipped}" == *petscSnes* ]]; then
    echo "SKIP: the finite strain cases, which need PETSc"
else
    if [ "$CHECK_ONLY" = false ]; then
        TL_MODEL=nonLinearGeometryTotalLagrangianTotalDisplacement
        UL_MODEL=nonLinearGeometryUpdatedLagrangian
        run_finite_strain_case "${TL_DIR}" "${TL_MODEL}" D \
            fixedDisplacementZeroShear
        run_finite_strain_case "${UL_DIR}" "${UL_MODEL}" DD \
            fixedDisplacementZeroShear
        run_finite_strain_case "${TL_NORMAL_DIR}" "${TL_MODEL}" D \
            normalDisplacementZeroShear
        run_finite_strain_case "${UL_NORMAL_DIR}" "${UL_MODEL}" DD \
            normalDisplacementZeroShear
    fi

    sigmaTL=$(extract_max_sigma "${TL_DIR}")

    check_finite_strain "updated Lagrangian" "${UL_DIR}"
    check_finite_strain "total Lagrangian, normalDisplacementZeroShear" \
        "${TL_NORMAL_DIR}"
    check_finite_strain "updated Lagrangian, normalDisplacementZeroShear" \
        "${UL_NORMAL_DIR}"

    for dir in "${TL_DIR}" "${UL_DIR}" "${TL_NORMAL_DIR}" "${UL_NORMAL_DIR}"
    do
        clean_case "${dir}"
    done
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
