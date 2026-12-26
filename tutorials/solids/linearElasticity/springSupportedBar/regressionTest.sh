#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"

source "${SCRIPT_DIR}/../../../../applications/scripts/solids4FoamScripts.sh"

# ============================================================
# springSupportedBar regression test
# Compares the spring-end and loaded-end displacements with the exact
# solutions, for the linearGeometry, totalLagrangian and dashpot cases, and
# for the dashpot case with an additional traction on the support.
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

# Average x displacement of a patch at the last time, or at the time $3
# (column 8 of the solidDisplacements file)
extract_avg_dx() {
    local file="${REGRESSION_ROOT}/$1/postProcessing/0/solidDisplacements$2.dat"
    if [[ -f "${file}" ]]; then
        awk -v t="${3:-}" \
            '!/^#/ && (t == "" || $1 == t) {v = $8} END {print v}' "${file}"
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

# Clean cases again
if [ "$CHECK_ONLY" = false ]; then
    for option in linearGeometry totalLagrangian dashpot dashpotTraction \
        "${TL_TRACTION}"
    do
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
