#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

# ============================================================
# BDF ddt scheme on a moving mesh
# Runs Test-bdfDdtMovingMesh, which moves the points of a box every step so
# that the cell volumes are known in closed form: the observed order of BDF 1
# to 6 from four time steps, exactness for a polynomial motion and field,
# and, with the mesh moved again after the last ddt call of each step, the
# implicit form, the geometric conservation law and the weights returned by
# fieldWeights; the conservation law also with meshPhi first called late in
# the run; the same results with ddt terms also evaluated before the mesh
# moves on each step; and, with a variable time step, the observed order,
# exactness, the implicit form and the conservation law. See README.md
# ============================================================

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
APP="Test-bdfDdtMovingMesh"

# Source solids4Foam scripts. From PATH, as a tutorial's Allrun does, since
# this case is run both in place and from a copy at a different depth
source solids4FoamScripts.sh

echo "============================================================"
echo "BDF ddt scheme on a moving mesh"
echo "============================================================"

# The BDF ddt scheme is only built for OpenFOAM.com
solids4Foam::caseDoesNotRunWithFoamExtend
solids4Foam::caseDoesNotRunWithOpenFOAMOrg

# A skip where the application is not built, and a failure in CI, where it
# always is
solids4Foam::requireTestApp "${APP}" || exit $(( $? - 1 ))

CASE_DIR="${SCRIPT_DIR}/regressionTests/main"
rm -rf "${CASE_DIR}"
mkdir -p "${CASE_DIR}/constant"
cp -a "${SCRIPT_DIR}/system" "${CASE_DIR}/"
cd "${CASE_DIR}"

function failed()
{
    echo "FAIL: $1"
    echo "============================================================"
    echo "Regression test FAILED"
    echo "============================================================"
    exit 1
}

solids4Foam::runApplication blockMesh || failed "blockMesh"

# Convergence: four time steps, each half the previous
DELTA_TS=(0.1 0.05 0.025 0.0125)
for dt in "${DELTA_TS[@]}"
do
    solids4Foam::runApplication -s "dt${dt}" "${APP}" -deltaT "${dt}" \
        || failed "${APP} -deltaT ${dt}"
done

# Exactness for a polynomial motion and field
solids4Foam::runApplication -s poly "${APP}" -deltaT 0.05 -poly \
    || failed "${APP} -poly"

# The mesh moved again after the last ddt call of each step
MOVE_DTS=(0.05 0.025)
for dt in "${MOVE_DTS[@]}"
do
    solids4Foam::runApplication -s "moveAfterDdt.dt${dt}" "${APP}" \
        -deltaT "${dt}" -moveAfterDdt \
        || failed "${APP} -deltaT ${dt} -moveAfterDdt"
done

# meshPhi first called in the second half of the run
LATE_DTS=(0.05)
for dt in "${LATE_DTS[@]}"
do
    solids4Foam::runApplication -s "lateMeshPhi.dt${dt}" "${APP}" \
        -deltaT "${dt}" -lateMeshPhi \
        || failed "${APP} -deltaT ${dt} -lateMeshPhi"
done

# ddt terms also evaluated before the mesh moves on each step, at a time
# step of the convergence study (the third)
BEFORE_DTS=(0.025)
for dt in "${BEFORE_DTS[@]}"
do
    solids4Foam::runApplication -s "ddtBeforeMove.dt${dt}" "${APP}" \
        -deltaT "${dt}" -ddtBeforeMove \
        || failed "${APP} -deltaT ${dt} -ddtBeforeMove"
done

# A variable time step, cycling through 0.6 to 1.4 times deltaT: two time
# steps of the convergence study, and the polynomial motion and field
VAR_DTS=(0.025 0.0125)
for dt in "${VAR_DTS[@]}"
do
    solids4Foam::runApplication -s "variableStep.dt${dt}" "${APP}" \
        -deltaT "${dt}" -variableStep \
        || failed "${APP} -deltaT ${dt} -variableStep"
done
solids4Foam::runApplication -s variableStep.poly "${APP}" -deltaT 0.05 \
    -poly -variableStep \
    || failed "${APP} -poly -variableStep"

LOGS=()
for dt in "${DELTA_TS[@]}"
do
    LOGS+=("log.${APP}.dt${dt}")
done
LOGS+=("log.${APP}.poly")
for dt in "${MOVE_DTS[@]}"
do
    LOGS+=("log.${APP}.moveAfterDdt.dt${dt}")
done
for dt in "${LATE_DTS[@]}"
do
    LOGS+=("log.${APP}.lateMeshPhi.dt${dt}")
done
for dt in "${BEFORE_DTS[@]}"
do
    LOGS+=("log.${APP}.ddtBeforeMove.dt${dt}")
done
for dt in "${VAR_DTS[@]}"
do
    LOGS+=("log.${APP}.variableStep.dt${dt}")
done
LOGS+=("log.${APP}.variableStep.poly")

# Each log has one line per order,
# "BDF q: [ddt error e] fvm-fvc f GCL g weights w order o".
# Checks, for each order q:
#   - the observed order from the two smallest time steps is at least
#     q - 0.5, unless the error has reached the round-off floor (1e-9);
#   - fvm-fvc and GCL are below 1e-9 in the convergence runs;
#   - the polynomial run has a ddt error, fvm-fvc and GCL below 1e-9;
#   - the runs with the mesh moved after the ddt terms have fvm-fvc and GCL
#     below 1e-9;
#   - the runs with meshPhi first called late have fvm-fvc and GCL below
#     1e-9;
#   - the run with ddt terms also evaluated before the move has the ddt
#     error of the convergence run at the same time step (relative
#     difference below 1e-6), and fvm-fvc and GCL below 1e-9;
#   - with a variable time step, the observed order from the two time steps
#     is at least q - 0.5, unless the error has reached the round-off
#     floor, and the polynomial run has a ddt error, and all the runs have
#     fvm-fvc and GCL, below 1e-9;
#   - in every run, fvc::ddt rebuilt from the weights of fieldWeights agrees
#     with fvc::ddt to 1e-9 and the order of the final step is q
# The checks fail if a log does not have all six orders, or if a line lacks
# a metric or gives one that is not a finite number.
# The time steps as one string, for the table heading
DT_LIST=$(printf '%s ' "${DELTA_TS[@]}")

awk \
    -v nConv="${#DELTA_TS[@]}" \
    -v nMove="${#MOVE_DTS[@]}" \
    -v nLate="${#LATE_DTS[@]}" \
    -v nBefore="${#BEFORE_DTS[@]}" \
    -v nVar="${#VAR_DTS[@]}" \
    -v beforeConv=3 \
    -v dtList="${DT_LIST% }" \
'
# The value after the token name, or "" if name is missing or not followed
# by a finite number, e.g. "nan" or "inf"
function token(name,    i)
{
    for (i = 3; i < NF; i++)
    {
        if ($i == name)
        {
            if ($(i + 1) ~ number)
            {
                return $(i + 1)
            }
            return ""
        }
    }
    return ""
}

# Records the value of name for the current line, or marks it missing
function value(name,    v)
{
    v = token(name)
    if (v == "")
    {
        missing[file, q] = missing[file, q] " " name
        return 0
    }
    return v + 0
}

function check(ok, message)
{
    if (ok)
    {
        print "PASS: " message
        nPass++
    }
    else
    {
        print "FAIL: " message
        nFail++
    }
}

function maxOver(values, first, last, q,    f, m)
{
    m = 0
    for (f = first; f <= last; f++)
    {
        if (values[f, q] > m)
        {
            m = values[f, q]
        }
    }
    return m
}

BEGIN {
    number = "^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?$"
}

FNR == 1 {
    file++
    isMoveFile[file] = (file > nConv + 1 && file <= nConv + 1 + nMove)
}

/^BDF [1-6]:/ {
    q = $2 + 0
    seen[file, q] = 1
    # The runs with the mesh moved after the ddt terms do not measure the
    # ddt error
    if (!isMoveFile[file])
    {
        ddt[file, q] = value("error")
    }
    fvm[file, q] = value("fvm-fvc")
    gcl[file, q] = value("GCL")
    wts[file, q] = value("weights")
    ord[file, q] = value("order")
}

END {
    tol = 1e-9
    roundOff = 1e-9
    poly = nConv + 1
    lastLate = poly + nMove + nLate
    lastBefore = lastLate + nBefore
    lastVar = lastBefore + nVar
    varPoly = lastVar + 1
    nRuns = varPoly
    gsub(" ", ", ", dtList)

    printf "order | ddt error at dt = %s | observed orders\n", dtList

    for (q = 1; q <= 6; q++)
    {
        complete = 1
        for (f = 1; f <= nRuns; f++)
        {
            if (!seen[f, q] || missing[f, q] != "")
            {
                complete = 0
            }
        }
        if (!complete)
        {
            check(0, "BDF " q ": missing, or a metric missing or not a" \
                " finite number, in a log")
            continue
        }

        line = sprintf("  %d   |", q)
        for (f = 1; f <= nConv; f++)
        {
            line = line sprintf(" %.2e", ddt[f, q])
        }
        line = line " |"
        for (f = 1; f < nConv; f++)
        {
            p = 0
            if (ddt[f + 1, q] > 0)
            {
                p = log(ddt[f, q]/ddt[f + 1, q])/log(2)
            }
            line = line sprintf(" %.2f", p)
        }
        print line

        # p is now the order from the two smallest time steps
        check(p >= q - 0.5 || ddt[nConv, q] < roundOff, \
            sprintf("BDF %d: observed order %.2f >= %.1f", q, p, q - 0.5))

        mf = maxOver(fvm, 1, nConv, q)
        mg = maxOver(gcl, 1, nConv, q)
        check(mf < tol && mg < tol, \
            sprintf("BDF %d: fvm-fvc %.1e, GCL %.1e < %g", q, mf, mg, tol))

        check(ddt[poly, q] < tol && fvm[poly, q] < tol && gcl[poly, q] < tol, \
            sprintf("BDF %d: polynomial ddt error %.1e < %g", \
                q, ddt[poly, q], tol))

        mf = maxOver(fvm, poly + 1, poly + nMove, q)
        mg = maxOver(gcl, poly + 1, poly + nMove, q)
        check(mf < tol && mg < tol, \
            sprintf("BDF %d: moved after ddt, fvm-fvc %.1e, GCL %.1e < %g", \
                q, mf, mg, tol))

        mf = maxOver(fvm, poly + nMove + 1, lastLate, q)
        mg = maxOver(gcl, poly + nMove + 1, lastLate, q)
        check(mf < tol && mg < tol, \
            sprintf("BDF %d: meshPhi first called late, fvm-fvc %.1e, " \
                "GCL %.1e < %g", q, mf, mg, tol))

        mf = maxOver(fvm, lastLate + 1, lastBefore, q)
        mg = maxOver(gcl, lastLate + 1, lastBefore, q)
        dd = 0
        for (f = lastLate + 1; f <= lastBefore; f++)
        {
            d = ddt[f, q] - ddt[beforeConv, q]
            d = (d < 0 ? -d : d)/ddt[beforeConv, q]
            if (d > dd)
            {
                dd = d
            }
        }
        check(dd < 1e-6 && mf < tol && mg < tol, \
            sprintf("BDF %d: ddt before the move, ddt error change %.1e, " \
                "fvm-fvc %.1e, GCL %.1e", q, dd, mf, mg))

        p = 0
        if (ddt[lastVar, q] > 0)
        {
            p = log(ddt[lastVar - 1, q]/ddt[lastVar, q])/log(2)
        }
        check(p >= q - 0.5 || ddt[lastVar, q] < roundOff, \
            sprintf("BDF %d: variable step, observed order %.2f >= %.1f", \
                q, p, q - 0.5))

        mf = maxOver(fvm, lastBefore + 1, varPoly, q)
        mg = maxOver(gcl, lastBefore + 1, varPoly, q)
        check(ddt[varPoly, q] < tol && mf < tol && mg < tol, \
            sprintf("BDF %d: variable step, polynomial ddt error %.1e, " \
                "fvm-fvc %.1e, GCL %.1e < %g", q, ddt[varPoly, q], mf, mg, \
                tol))

        mw = maxOver(wts, 1, nRuns, q)
        orderReached = 1
        for (f = 1; f <= nRuns; f++)
        {
            if (ord[f, q] != q)
            {
                orderReached = 0
            }
        }
        check(mw < tol && orderReached, \
            sprintf("BDF %d: fieldWeights, ddt from weights %.1e < %g, " \
                "final order %d", q, mw, tol, ord[poly, q]))
    }

    print "BDF moving-mesh checks: " (nPass + 0) " passed, " \
        (nFail + 0) " failed"
    exit (nFail > 0 || nPass != 54)
}
' "${LOGS[@]}" > log.checks || status=$?

cat log.checks

if [[ ${status:-0} -ne 0 ]]
then
    failed "$(grep -E "^BDF moving-mesh checks" log.checks || echo "checks")"
fi

echo "============================================================"
echo "Regression test PASSED"
echo "============================================================"
