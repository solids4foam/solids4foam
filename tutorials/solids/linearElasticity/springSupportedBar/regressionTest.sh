#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
SOLIDS4FOAM_SCRIPTS="${SCRIPT_DIR}/../../../../applications/scripts/solids4FoamScripts.sh"

if [[ -f "${SOLIDS4FOAM_SCRIPTS}" ]]; then
    source "${SOLIDS4FOAM_SCRIPTS}"
else
    source solids4FoamScripts.sh
fi

# ============================================================
# springSupportedBar regression test
# Compares the spring-end and loaded-end displacements with the exact
# solutions, for the linearGeometry, totalLagrangian and dashpot cases, and
# for the high-order residual (totalLagrangianHighOrder and
# totalLagrangianHighOrderNonuniform), in serial and on 2 processors
# ============================================================

# Relative tolerance against the exact solutions
REL_TOL=1e-6

# Exact solutions (see README.md)
# linearGeometry: t = 1 kPa, k = 1e7 Pa/m, L = 10 mm, E = 100 kPa, nu = 0.3
LG_SPRING_END=1e-4
LG_LOADED_END=1.742857142857e-4
# totalLagrangian: F = 9 x 0.02 N, kN = 1e8 Pa/m, A0 = 9 mm^2
TL_SPRING_END=2e-4
# dashpot: linearGeometry with c = 1e7 Pa s/m, 10 steps of 0.1 s
DP_SPRING_END=6.144567105705e-5
DP_LOADED_END=1.357313853428e-4
# totalLagrangianHighOrder: the totalLagrangian force on a spring and dashpot,
# cN = 1e8 Pa s/m, 10 steps of 0.1 s: 2e-4*(1 - (10/11)^n) after n steps
HO_SPRING_END_STEP1=1.818181818182e-5
HO_SPRING_END=1.228913421141e-4
# totalLagrangianHighOrderNonuniform: columns 2 to 10 of the solidDisplacements
# file (minimum, maximum and average x, y and z displacement of springEnd), at
# the centres of the 9 faces
NU_SPRING_END=(
    8.5e-5 1.825e-4 -1.95e-4
    1.45e-4 2.325e-4 -1.35e-4
    1.15e-4 2.075e-4 -1.65e-4
)

ALLRUN_LOGFILE="log.Allrun"

echo "============================================================"
echo "springSupportedBar regression test"
echo "Relative tolerance: ${REL_TOL}"
echo "============================================================"
echo

prepare_case() {
    local case_dir="$1"
    rm -rf "${case_dir}"
    mkdir -p "${case_dir}"

    for item in "${SCRIPT_DIR}"/*; do
        base_item=$(basename "${item}")
        if [[ "${base_item}" == "regressionTests" ]]; then
            continue
        fi
        cp -a "${item}" "${case_dir}/"
    done
    # never start a variant from another variant's mesh
    \rm -rf "${case_dir}/constant/polyMesh"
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

for option in linearGeometry totalLagrangian dashpot; do
    if [ "$CHECK_ONLY" = false ]; then
        prepare_case "${REGRESSION_ROOT}/${option}"
        ( cd "${REGRESSION_ROOT}/${option}" \
            && ./Allrun "${option}" > "${ALLRUN_LOGFILE}" 2>&1 ) || true
    fi
done

# The high-order residual, in serial and on 2 processors, where the PETSc case
# runs
HIGH_ORDER=totalLagrangianHighOrder
NONUNIFORM=totalLagrangianHighOrderNonuniform
if [ "$CHECK_ONLY" = false ]; then
    for option in "${HIGH_ORDER}" "${NONUNIFORM}"; do
        serial="${REGRESSION_ROOT}/${option}"
        parallel="${serial}Parallel"

        prepare_case "${serial}"
        ( cd "${serial}" && ./Allrun "${option}" > "${ALLRUN_LOGFILE}" 2>&1 ) \
            || true

        rm -rf "${parallel:?}"
        if solids4Foam::regressionCaseSkipped "${serial}/${ALLRUN_LOGFILE}"
        then
            continue
        fi

        prepare_case "${parallel}"
        (
            cd "${parallel}"
            cp -a "caseOptions/${option}/." .
            solids4Foam::convertCaseFormat .
            solids4Foam::runApplication blockMesh
            solids4Foam::runApplication decomposePar
            solids4Foam::runParallel solids4Foam
        ) > "${parallel}/${ALLRUN_LOGFILE}" 2>&1 || true
    done
fi

# Average x displacement of a patch at the last time, or at the time $3
# (column 8 of the solidDisplacements file)
extract_avg_dx() {
    local file="${REGRESSION_ROOT}/$1/postProcessing/0/solidDisplacements$2.dat"
    if [[ -f "${file}" ]]; then
        awk -v t="${3:-}" \
            '!/^#/ && (t == "" || $1 == t) {v = $8} END {print v}' "${file}"
    fi
}

# Column $3 of the solidDisplacements file at the last time
extract_column() {
    local file="${REGRESSION_ROOT}/$1/postProcessing/0/solidDisplacements$2.dat"
    if [[ -f "${file}" ]]; then
        awk -v c="$3" '!/^#/ {v = $c} END {print v}' "${file}"
    fi
}

failures=0

check() {
    local name="$1" value="$2" exact="$3"

    if [[ -z "${value}" ]]; then
        echo "FAIL: ${name}: could not extract the value"
        failures=$((failures + 1))
        return
    fi

    if awk "BEGIN {e = (${value} - ${exact})/${exact}; if (e < 0) e = -e; \
        exit !(e <= ${REL_TOL})}"; then
        printf "PASS: %s = %.10g (exact %.10g)\n" "${name}" "${value}" "${exact}"
    else
        printf "FAIL: %s = %.10g (exact %.10g)\n" "${name}" "${value}" "${exact}"
        failures=$((failures + 1))
    fi
}

check "linearGeometry Dx(springEnd)" \
    "$(extract_avg_dx linearGeometry springEnd)" "${LG_SPRING_END}"
check "linearGeometry Dx(loadedEnd)" \
    "$(extract_avg_dx linearGeometry loadedEnd)" "${LG_LOADED_END}"
check "totalLagrangian Dx(springEnd)" \
    "$(extract_avg_dx totalLagrangian springEnd)" "${TL_SPRING_END}"
check "dashpot Dx(springEnd)" \
    "$(extract_avg_dx dashpot springEnd)" "${DP_SPRING_END}"
check "dashpot Dx(loadedEnd)" \
    "$(extract_avg_dx dashpot loadedEnd)" "${DP_LOADED_END}"

if solids4Foam::regressionCaseSkipped \
    "${REGRESSION_ROOT}/${HIGH_ORDER}/${ALLRUN_LOGFILE}"
then
    echo "SKIP: ${HIGH_ORDER} is not available in this environment"
else
    for case_name in "${HIGH_ORDER}" "${HIGH_ORDER}Parallel"; do
        check "${case_name} Dx(springEnd) at 0.1 s" \
            "$(extract_avg_dx "${case_name}" springEnd 0.1)" \
            "${HO_SPRING_END_STEP1}"
        check "${case_name} Dx(springEnd)" \
            "$(extract_avg_dx "${case_name}" springEnd)" "${HO_SPRING_END}"
    done

    # The loaded end has no exact value: compare with the serial run
    check "${HIGH_ORDER}Parallel Dx(loadedEnd), against serial" \
        "$(extract_avg_dx "${HIGH_ORDER}Parallel" loadedEnd)" \
        "$(extract_avg_dx "${HIGH_ORDER}" loadedEnd)"

    for case_name in "${NONUNIFORM}" "${NONUNIFORM}Parallel"; do
        column=2
        for quantity in minDx minDy minDz maxDx maxDy maxDz Dx Dy Dz; do
            check "${case_name} ${quantity}(springEnd)" \
                "$(extract_column "${case_name}" springEnd "${column}")" \
                "${NU_SPRING_END[column - 2]}"
            column=$((column + 1))
        done
    done
fi

# Clean cases again
if [ "$CHECK_ONLY" = false ]; then
    for option in linearGeometry totalLagrangian dashpot \
        "${HIGH_ORDER}" "${HIGH_ORDER}Parallel" \
        "${NONUNIFORM}" "${NONUNIFORM}Parallel"
    do
        [[ -d "${REGRESSION_ROOT}/${option}" ]] || continue
        ( cd "${REGRESSION_ROOT}/${option}" && ./Allclean > /dev/null 2>&1 ) \
            || true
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
