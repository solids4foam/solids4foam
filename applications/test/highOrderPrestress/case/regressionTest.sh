#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"

# Source solids4Foam scripts. From PATH, as a tutorial's Allrun does, since
# this case is run both in place and from a copy at a different depth
source solids4FoamScripts.sh

# ============================================================
# highOrderPrestress regression test
#
# The high-order residual with a prestress Fpre: the displacement of a block
# that is released from its prestress, against the exact solution. Also runs
# Test-prestress on the mesh of the block.
# ============================================================

# Exact displacement of xMax, the same for both prestress fields
EXACT=(-0.008 0.005 -0.003)

# Largest error of a component of the displacement of xMax, relative to the
# largest component: for the uniform prestress, where the reconstruction is
# exact
TOL_UNIFORM=1e-6

# For the graded prestress, the error is that of the linear interpolation of
# Fpre, which falls by 4 when the cell size is halved
TOL_GRADED_16=1.6e-3
MIN_RATIO=3.5

echo "============================================================"
echo "highOrderPrestress regression test"
echo "============================================================"
echo

rm -rf "${REGRESSION_ROOT}"
mkdir -p "${REGRESSION_ROOT}"

prepare() {
    mkdir -p "${REGRESSION_ROOT}/$1"
    for item in 0 constant system Allrun Allclean; do
        cp -a "${SCRIPT_DIR}/${item}" "${REGRESSION_ROOT}/$1/"
    done
}

# run <name> <Allrun arguments>
run() {
    local name="$1"
    shift
    prepare "${name}"
    (
        cd "${REGRESSION_ROOT}/${name}"
        ./Allrun "$@" > log.Allrun 2>&1
    ) || true
}

run uniform uniform displacement 8

if solids4Foam::regressionCaseSkipped "${REGRESSION_ROOT}/uniform/log.Allrun"
then
    echo "Regression test SKIPPED"
    exit 0
fi

run uniformParallel uniform displacement 8 parallel
run uniformVelocity uniform velocity 8
run uniformVelocityParallel uniform velocity 8 parallel
run graded8 graded displacement 8
run graded16 graded displacement 16
run gradedVelocity8 graded velocity 8
run gradedVelocity16 graded velocity 16

# Restart the velocity model at time 2, which reads back the Fpre written there
(
    cd "${REGRESSION_ROOT}"
    cp -a uniformVelocity uniformVelocityRestart
    cd uniformVelocityRestart
    sed 's/^endTime .*/endTime 4;/' system/controlDict > controlDict.tmp
    mv controlDict.tmp system/controlDict
    rm -f 0/Fpre
    mv log.solids4Foam log.solids4Foam.first
    solids4Foam::runApplication solids4Foam > log.restart 2>&1
) || true

# Largest error of the last line of a solidDisplacements file, relative to the
# largest component of the exact displacement (columns 8 to 10: averages)
error_of() {
    local file
    file="${REGRESSION_ROOT}/$1/postProcessing/$2/solidDisplacementsxMax.dat"
    if [[ ! -s "${file}" ]]; then
        echo 1e9
        return
    fi
    awk -v x="${EXACT[0]}" -v y="${EXACT[1]}" -v z="${EXACT[2]}" '
        function abs(a) { return a < 0 ? -a : a }
        function max(a, b) { return a > b ? a : b }
        !/^#/ {
            n++
            e = max(abs($8 - x), max(abs($9 - y), abs($10 - z)))
        }
        END {
            if (!n) { print 1e9; exit }
            printf "%.3e\n", e/max(abs(x), max(abs(y), abs(z)))
        }' "${file}"
}

failed=0

check() {
    if awk "BEGIN {exit !($2 <= $3)}"; then
        echo "PASS: $1: relative error $2 <= $3"
    else
        echo "FAIL: $1: relative error $2 > $3"
        failed=1
    fi
}

for name in uniform uniformParallel uniformVelocity uniformVelocityParallel; do
    check "${name}" "$(error_of "${name}" 0)" "${TOL_UNIFORM}"
done
check uniformVelocityRestart "$(error_of uniformVelocityRestart 2)" \
    "${TOL_UNIFORM}"

for name in graded gradedVelocity; do
    coarse=$(error_of "${name}8" 0)
    fine=$(error_of "${name}16" 0)
    check "${name}16" "${fine}" "${TOL_GRADED_16}"
    ratio=$(awk "BEGIN {printf \"%.2f\", ${coarse}/${fine}}")
    if awk "BEGIN {exit !(${ratio} >= ${MIN_RATIO} && ${coarse} < 1)}"; then
        echo "PASS: ${name}: error ratio 8 to 16 cells ${ratio} >= ${MIN_RATIO}"
    else
        echo "FAIL: ${name}: error ratio 8 to 16 cells ${ratio} < ${MIN_RATIO}"
        failed=1
    fi
done

# The checks of Test-prestress, among them the stress at the face quadrature
# points. A missing application fails in CI only (status 2)
test_status=0
solids4Foam::requireTestApp Test-prestress || test_status=$?
if [[ "${test_status}" -eq 0 ]]; then
    log="${REGRESSION_ROOT}/log.Test-prestress"
    ( cd "${REGRESSION_ROOT}/uniform" && Test-prestress > "${log}" 2>&1 ) \
        || true
    if grep -q "^All prestress checks passed" "${log}"; then
        echo "PASS: Test-prestress"
    else
        echo "FAIL: Test-prestress (see ${log})"
        grep "FAIL\|FATAL" "${log}" || true
        failed=1
    fi
elif [[ "${test_status}" -ne 1 ]]; then
    failed=1
fi

echo "============================================================"
if [[ ${failed} -ne 0 ]]; then
    echo "Regression test FAILED"
    echo "============================================================"
    exit 1
fi
echo "Regression test PASSED"
echo "============================================================"
