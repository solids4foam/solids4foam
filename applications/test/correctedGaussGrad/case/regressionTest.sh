#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

# ============================================================
# correctedGauss gradient scheme: exactness for linear fields
# Runs Test-correctedGaussGrad on a box whose interior points are moved at
# random, which makes the faces skewed and non-planar, with every boundary
# patch fixedValue, fixedGradient, mixed or directionMixed: in 3-D in serial
# and on two processors, and in 2-D (empty) in serial. The converged
# correctedGauss gradient of a linear field must be exact to round-off, with
# the lagged start, started from Gauss, wrapped by cellLimited and for a
# scalar field; Gauss linear must not be, or the mesh is not skewed enough
# for the check. See README.md
# ============================================================

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
APP="Test-correctedGaussGrad"

# Largest error relative to the exact gradient: round-off is about 1e-14
EXACT_TOL=1e-10
# Smallest relative error of Gauss linear on this mesh: about 0.1
SKEWED_MIN=1e-2

BCS=(fixedValue fixedGradient mixed directionMixed)

# Source solids4Foam scripts. From PATH, as a tutorial's Allrun does, since
# this case is run both in place and from a copy at a different depth
source solids4FoamScripts.sh

echo "============================================================"
echo "correctedGauss gradient scheme: exactness for linear fields"
echo "============================================================"

# correctedGauss is built for OpenFOAM.com and OpenFOAM.org only
solids4Foam::caseDoesNotRunWithFoamExtend

# A skip where the application is not built, and a failure in CI, where it
# always is
solids4Foam::requireTestApp "${APP}" || exit $(( $? - 1 ))

function failed()
{
    echo "FAIL: $1"
    echo "============================================================"
    echo "Regression test FAILED"
    echo "============================================================"
    exit 1
}

# Copy the case to regressionTests/<name> and make its mesh
function newCase()
{
    local name="$1"
    local dict="$2"
    local dir="${SCRIPT_DIR}/regressionTests/${name}"

    rm -rf "${dir}"
    mkdir -p "${dir}/constant"
    cp -a "${SCRIPT_DIR}/system" "${dir}/"
    cd "${dir}"
    solids4Foam::runApplication blockMesh -dict "system/${dict}" \
        || failed "blockMesh in ${name}"
}

LOGS=()

newCase serial blockMeshDict
for bc in "${BCS[@]}"
do
    solids4Foam::runApplication -s "${bc}" "${APP}" -bc "${bc}" \
        || failed "${APP} -bc ${bc} (serial)"
    LOGS+=("${PWD}/log.${APP}.${bc}")
done

newCase twoD blockMeshDict.2d
for bc in "${BCS[@]}"
do
    solids4Foam::runApplication -s "${bc}" "${APP}" -bc "${bc}" \
        || failed "${APP} -bc ${bc} (2-D)"
    LOGS+=("${PWD}/log.${APP}.${bc}")
done

PARALLEL=true
if ! command -v mpirun > /dev/null 2>&1
then
    PARALLEL=false
    echo "SKIP: the parallel runs, which need mpirun"
else
    newCase parallel blockMeshDict
    solids4Foam::runApplication decomposePar || failed "decomposePar"
    for bc in "${BCS[@]}"
    do
        solids4Foam::runParallel -s "${bc}" "${APP}" -bc "${bc}" \
            || failed "${APP} -bc ${bc} (parallel)"
        LOGS+=("${PWD}/log.${APP}.${bc}")
    done
fi

# Each log has one line per gradient, "<bc> grad(<field>): error <e> calls
# <n>": five lines, or four with directionMixed, which has no scalar field.
# The check fails if a log lacks a line or if an error is not a finite
# number
NRUNS=2
if [[ "${PARALLEL}" == true ]]
then
    NRUNS=3
fi
NEXPECTED=$(( NRUNS*(5*(${#BCS[@]} - 1) + 4) ))

cd "${SCRIPT_DIR}/regressionTests"
status=0
awk \
    -v exactTol="${EXACT_TOL}" \
    -v skewedMin="${SKEWED_MIN}" \
    -v nExpected="${NEXPECTED}" \
'
BEGIN {
    number = "^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?$"
}

$2 ~ /^grad\(.*\):$/ && $3 == "error" {
    run = FILENAME
    sub(/\/log\..*/, "", run)
    sub(/.*\//, "", run)
    label = run " " $1 " " $2 " " $4 " (" $6 " calls)"
    nLines++
    if ($4 !~ number)
    {
        print "FAIL: " label ": not a finite number"
        nFail++
        next
    }
    if ($2 == "grad(Dlin):")
    {
        ok = ($4 + 0 > skewedMin)
        bound = "> " skewedMin
    }
    else
    {
        ok = ($4 + 0 < exactTol)
        bound = "< " exactTol
    }
    if (ok)
    {
        print "PASS: " label " " bound
    }
    else
    {
        print "FAIL: " label " " bound
        nFail++
    }
}

END {
    if (nLines != nExpected)
    {
        print "FAIL: " (nLines + 0) " results, expected " nExpected
        nFail++
    }
    print "correctedGauss checks: " (nLines - nFail + 0) " passed, " \
        (nFail + 0) " failed"
    exit (nFail > 0)
}
' "${LOGS[@]}" > log.checks || status=$?

cat log.checks

if [[ ${status} -ne 0 ]]
then
    failed "$(grep -E "^correctedGauss checks" log.checks || echo "checks")"
fi

echo "============================================================"
echo "Regression test PASSED"
echo "============================================================"
