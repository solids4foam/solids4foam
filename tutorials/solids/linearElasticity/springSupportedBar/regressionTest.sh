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
# for the dashpot case with an additional traction on the support.
# Also for the high-order residual (totalLagrangianHighOrder and
# totalLagrangianHighOrderNonuniform), in serial and on 2 processors, and for
# the velocity models, with both residuals, on 2 processors and restarted.
# Also runs Test-solidModelMesh on the mesh of the linearGeometry case, to
# check that a solid model deletes the mesh it creates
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
# dashpotTraction: the dashpot case with an additional traction of 0.5 kPa
# along x on springEnd, so the support carries 1.5 kPa. After the first step
# and at the end
DT_SPRING_END_STEP1=1.363636363636e-5
DT_SPRING_END=9.216850658558e-5
DT_LOADED_END=1.664542208713e-4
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

for option in linearGeometry totalLagrangian dashpot dashpotTraction; do
    if [ "$CHECK_ONLY" = false ]; then
        prepare_case "${REGRESSION_ROOT}/${option}"
        ( cd "${REGRESSION_ROOT}/${option}" \
            && ./Allrun "${option}" > "${ALLRUN_LOGFILE}" 2>&1 ) || true
    fi
done

# dashpotTraction also runs with the total Lagrangian model. The sides are
# symmetry planes, so the area of the spring face does not change and its exact
# displacement is the same
TL_TRACTION=dashpotTractionTotalLagrangian
if [ "$CHECK_ONLY" = false ]; then
    prepare_case "${REGRESSION_ROOT}/${TL_TRACTION}"
    (
        cd "${REGRESSION_ROOT}/${TL_TRACTION}"
        cp -a caseOptions/totalLagrangian/constant \
            caseOptions/dashpotTraction/ \
            && cp -a caseOptions/totalLagrangian/system/fvSolution \
                caseOptions/dashpotTraction/system/ \
            && ./Allrun dashpotTraction > "${ALLRUN_LOGFILE}" 2>&1
    ) || true
fi

MESH_LOGFILE="${REGRESSION_ROOT}/log.Test-solidModelMesh"
mesh_status=0
solids4Foam::requireTestApp Test-solidModelMesh || mesh_status=$?

if [[ "$CHECK_ONLY" = false && "${mesh_status}" -eq 0 ]]; then
    ( cd "${REGRESSION_ROOT}/linearGeometry" \
        && Test-solidModelMesh > "${MESH_LOGFILE}" 2>&1 ) \
        || echo "FAIL: Test-solidModelMesh exited with an error" \
            >> "${MESH_LOGFILE}"
fi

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

# The velocity models: one variant per line, with the case it is made from and
# the case that gives its solid model and schemes. They have no exact value of
# their own: the spring and dashpot act on the displacement, so the exact
# displacements are those of the displacement models
VELOCITY=velocity
VELOCITY_LINEAR=velocityLinearGeometry
VELOCITY_HO=velocityHighOrder
VELOCITY_NU=velocityHighOrderNonuniform
VELOCITY_RESTART=velocityHighOrderRestart

# Copy the files of the velocity option $1 that do not depend on the load
velocity_files() {
    cp "caseOptions/$1/constant/solidProperties" \
        "caseOptions/$1/constant/mechanicalProperties" constant/
    cp "caseOptions/$1/system/fvSchemes" \
        "caseOptions/$1/system/fvSolution" system/
    cp "caseOptions/$1/0/U" 0/
}

run_velocity() (
    variant="$1"
    cd "${REGRESSION_ROOT}/${variant}"
    solids4Foam::requirePetscOrExitSilently
    solids4Foam::caseDoesNotRunWithFoamExtend

    case "${variant}" in
        "${VELOCITY_LINEAR}")
            cp -a caseOptions/dashpotTraction/. .
            velocity_files velocity
            cp caseOptions/dashpotTraction/constant/mechanicalProperties \
                constant/
            sed -i.bak 's/] 1000;/] 0.01;/' constant/mechanicalProperties
            # The sides are symmetry planes
            awk '{print} /^boundaryField/ {b = 1} b && /^{/ {
                    print "    sides { type symmetry; }"; b = 0
                }' 0/U > 0/U.tmp
            mv 0/U.tmp 0/U
            sed -i.bak \
                's/nonLinearGeometryTotalLagrangianVelocity/linearGeometryVelocity/' \
                constant/solidProperties
            ;;
        "${VELOCITY_NU}"*)
            cp -a caseOptions/totalLagrangianHighOrderNonuniform/. .
            velocity_files velocityHighOrder
            ;;
        "${VELOCITY_HO}"*)
            cp -a caseOptions/velocityHighOrder/. .
            ;;
        *)
            cp -a caseOptions/velocity/. .
            ;;
    esac

    solids4Foam::convertCaseFormat .
    solids4Foam::runApplication blockMesh

    if [[ "${variant}" == *Parallel ]]; then
        solids4Foam::runApplication decomposePar
        solids4Foam::runParallel solids4Foam
    elif [[ "${variant}" == *Restart ]]; then
        sed -i.bak 's/^endTime .*/endTime 0.5;/' system/controlDict
        solids4Foam::runApplication -s first solids4Foam
        sed -i.bak 's/^endTime .*/endTime 1;/; s/^startFrom .*/startFrom latestTime;/' \
            system/controlDict
        solids4Foam::runApplication -s second solids4Foam
    else
        solids4Foam::runApplication solids4Foam
    fi
)

VELOCITY_VARIANTS=(
    "${VELOCITY}" "${VELOCITY}Parallel" "${VELOCITY_LINEAR}"
    "${VELOCITY_HO}" "${VELOCITY_RESTART}"
    "${VELOCITY_NU}" "${VELOCITY_NU}Parallel"
)
if [ "$CHECK_ONLY" = false ]; then
    for variant in "${VELOCITY_VARIANTS[@]}"; do
        prepare_case "${REGRESSION_ROOT}/${variant}"
        run_velocity "${variant}" \
            > "${REGRESSION_ROOT}/${variant}/${ALLRUN_LOGFILE}" 2>&1 || true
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

# As extract_avg_dx, for a run restarted at 0.5 s
extract_restarted_dx() {
    local dir="${REGRESSION_ROOT}/$1/postProcessing/0.5"
    local file="${dir}/solidDisplacements$2.dat"
    if [[ -f "${file}" ]]; then
        awk '!/^#/ {v = $8} END {print v}' "${file}"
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
for case_name in dashpotTraction "${TL_TRACTION}"; do
    check "${case_name} Dx(springEnd) at 0.1 s" \
        "$(extract_avg_dx "${case_name}" springEnd 0.1)" \
        "${DT_SPRING_END_STEP1}"
    check "${case_name} Dx(springEnd)" \
        "$(extract_avg_dx "${case_name}" springEnd)" "${DT_SPRING_END}"
done
# Both models have the same exact values, so check which one ran
if grep -q "solidModel nonLinearGeometryTotalLagrangianTotalDisplacement" \
    "${REGRESSION_ROOT}/${TL_TRACTION}/log.solids4Foam" 2>/dev/null
then
    echo "PASS: ${TL_TRACTION} used the total Lagrangian model"
else
    echo "FAIL: ${TL_TRACTION} did not use the total Lagrangian model"
    failures=$((failures + 1))
fi
check "dashpotTraction Dx(loadedEnd)" \
    "$(extract_avg_dx dashpotTraction loadedEnd)" "${DT_LOADED_END}"

# A missing application fails in CI only (status 2)
if [[ "${mesh_status}" -eq 0 ]]; then
    grep -E "^(PASS|FAIL)" "${MESH_LOGFILE}" 2> /dev/null || true
    if ! grep -q "^All checks passed" "${MESH_LOGFILE}" 2> /dev/null \
        || grep -q "^FAIL" "${MESH_LOGFILE}"
    then
        echo "FAIL: Test-solidModelMesh did not pass (see ${MESH_LOGFILE})"
        failures=$((failures + 1))
    fi
elif [[ "${mesh_status}" -ne 1 ]]; then
    failures=$((failures + 1))
fi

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

if solids4Foam::regressionCaseSkipped \
    "${REGRESSION_ROOT}/${VELOCITY}/${ALLRUN_LOGFILE}"
then
    echo "SKIP: ${VELOCITY} is not available in this environment"
else
    for case_name in "${VELOCITY}" "${VELOCITY}Parallel" "${VELOCITY_HO}"; do
        check "${case_name} Dx(springEnd) at 0.1 s" \
            "$(extract_avg_dx "${case_name}" springEnd 0.1)" \
            "${HO_SPRING_END_STEP1}"
        check "${case_name} Dx(springEnd)" \
            "$(extract_avg_dx "${case_name}" springEnd)" "${HO_SPRING_END}"
    done

    # The restarted run writes its displacements from the restart time
    check "${VELOCITY_RESTART} Dx(springEnd)" \
        "$(extract_restarted_dx "${VELOCITY_RESTART}" springEnd)" \
        "${HO_SPRING_END}"

    check "${VELOCITY_LINEAR} Dx(springEnd) at 0.1 s" \
        "$(extract_avg_dx "${VELOCITY_LINEAR}" springEnd 0.1)" \
        "${DT_SPRING_END_STEP1}"
    check "${VELOCITY_LINEAR} Dx(springEnd)" \
        "$(extract_avg_dx "${VELOCITY_LINEAR}" springEnd)" \
        "${DT_SPRING_END}"
    check "${VELOCITY_LINEAR} Dx(loadedEnd)" \
        "$(extract_avg_dx "${VELOCITY_LINEAR}" loadedEnd)" \
        "${DT_LOADED_END}"

    for case_name in "${VELOCITY_NU}" "${VELOCITY_NU}Parallel"; do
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
        dashpotTraction "${TL_TRACTION}" \
        "${HIGH_ORDER}" "${HIGH_ORDER}Parallel" \
        "${NONUNIFORM}" "${NONUNIFORM}Parallel" \
        "${VELOCITY_VARIANTS[@]}"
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
