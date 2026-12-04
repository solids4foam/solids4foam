#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

# ============================================================
# newMovingWallVelocity with the Euler, backward and BDF ddt schemes
# Runs Test-newMovingWallVelocity, which translates a box rigidly so that
# its top wall slides in its own plane and moves along its normal, and
# compares the wall velocity and acceleration of the condition with the
# exact ones: the observed orders for Euler, backward and BDF 1 to 4, BDF 1
# and BDF 2 against Euler and backward, and a BDF 4 restart on a static
# mesh, with the condition evaluated at the loaded time. See README.md
# ============================================================

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
APP="Test-newMovingWallVelocity"

# Source solids4Foam scripts. From PATH, as a tutorial's Allrun does, since
# this case is run both in place and from a copy at a different depth
source solids4FoamScripts.sh

echo "============================================================"
echo "newMovingWallVelocity with the Euler, backward and BDF ddt schemes"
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
cp -a "${SCRIPT_DIR}/0" "${SCRIPT_DIR}/system" "${CASE_DIR}/"
cd "${CASE_DIR}"

function failed()
{
    echo "FAIL: $1"
    echo "============================================================"
    echo "Regression test FAILED"
    echo "============================================================"
    exit 1
}

# Remove the time directories a run wrote
function removeTimes()
{
    foamListTimes -rm > /dev/null 2>&1 || failed "foamListTimes -rm"
}

solids4Foam::runApplication blockMesh || failed "blockMesh"

# The schemes, the labels of their logs and their orders
SCHEMES=("Euler" "backward" "BDF 1" "BDF 2" "BDF 3" "BDF 4")
LABELS=("Euler" "backward" "BDF1" "BDF2" "BDF3" "BDF4")
ORDERS=(1 2 1 2 3 4)

# Convergence: four time steps, each half the previous
DELTA_TS=(0.01 0.005 0.0025 0.00125)

for i in "${!SCHEMES[@]}"
do
    foamDictionary -entry ddtSchemes/default -set "${SCHEMES[i]}" \
        system/fvSchemes > /dev/null 2>&1 || failed "foamDictionary"

    for dt in "${DELTA_TS[@]}"
    do
        solids4Foam::runApplication -s "${LABELS[i]}.dt${dt}" "${APP}" \
            -deltaT "${dt}" || failed "${APP} ${SCHEMES[i]} -deltaT ${dt}"
        removeTimes
    done
done

# Restart on a static mesh: the condition is evaluated at the loaded time,
# where BDF 4 resumes at full order from the written old-time fields
foamDictionary -entry ddtSchemes/default -set "BDF 4" system/fvSchemes \
    > /dev/null 2>&1 || failed "foamDictionary"
solids4Foam::runApplication -s static "${APP}" -static -endTime 0.05 \
    || failed "${APP} -static"
[[ -f 0.05/U_0_0_0 ]] || failed "BDF 4 did not write U_0_0_0 at 0.05"
foamDictionary -entry startFrom -set latestTime system/controlDict \
    > /dev/null 2>&1 || failed "foamDictionary"
solids4Foam::runApplication -s staticRestart "${APP}" -static \
    -endTime 0.1 || failed "${APP} -static, restarted"

# Each convergence log has one line
# "deltaT dt steps n velocity error e acceleration error f", and the static
# logs also "load velocity error g load acceleration error h". Checks:
#   - for each scheme of order q, the observed orders of the velocity and
#     the acceleration, from the two smallest time steps whose finer error
#     is above the round-off floor (1e-9 for the velocity, 1e-7 for the
#     acceleration), are at least q - 0.5; there must be such a pair;
#   - BDF 1 gives the errors of Euler, and BDF 2 those of backward, to a
#     relative 1e-6 at every time step;
#   - the static runs give a zero velocity and acceleration (below 1e-9, the
#     round-off of the written history),
#     also when evaluated at the loaded time of the restart.
# A check fails if a log lacks its line or a metric is not a finite number.
LOGS=()
for label in "${LABELS[@]}"
do
    for dt in "${DELTA_TS[@]}"
    do
        LOGS+=("log.${APP}.${label}.dt${dt}")
    done
done
LOGS+=("log.${APP}.static" "log.${APP}.staticRestart")

# Space-separated, as IFS joins arrays with a newline
LABEL_LIST=$(IFS=' '; echo "${LABELS[*]}")
ORDER_LIST=$(IFS=' '; echo "${ORDERS[*]}")

awk \
    -v nDt="${#DELTA_TS[@]}" \
    -v labels="${LABEL_LIST}" \
    -v orders="${ORDER_LIST}" \
'
# The value after the words "name error", or "" if they are missing or not
# followed by a finite number
function metric(line, name,    n, w, i)
{
    n = split(line, w, " ")
    for (i = 1; i + 2 <= n; i++)
    {
        if (w[i] == name && w[i + 1] == "error")
        {
            if (w[i + 2] ~ number)
            {
                return w[i + 2]
            }
            return ""
        }
    }
    return ""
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

function log2(x)
{
    return log(x)/log(2)
}

# The observed order from the two smallest steps whose finer error e[s, j]
# is above floor, or -1 if there is no such pair
function observed(s, kind, floor,    j)
{
    for (j = nDt; j >= 2; j--)
    {
        if (have[s, j] && have[s, j - 1] && err[s, kind, j] > floor)
        {
            return log2(err[s, kind, j - 1]/err[s, kind, j])
        }
    }
    return -1
}

BEGIN {
    number = "^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?$"
    nLabels = split(labels, label, " ")
    split(orders, order, " ")
}

FNR == 1 {
    nFile++
}

/^deltaT / {
    line[nFile] = $0
}

END {
    nPass = 0
    nFail = 0

    for (s = 1; s <= nLabels; s++)
    {
        for (j = 1; j <= nDt; j++)
        {
            f = (s - 1)*nDt + j
            ve = metric(line[f], "velocity")
            ae = metric(line[f], "acceleration")
            have[s, j] = (ve != "" && ae != "")
            check(have[s, j], label[s] " log " j " has finite errors")
            err[s, "v", j] = ve + 0
            err[s, "a", j] = ae + 0
        }

        printf "%-8s velocity:", label[s]
        for (j = 1; j <= nDt; j++)
        {
            printf " %.3e", err[s, "v", j]
        }
        printf "\n%-8s acceleration:", label[s]
        for (j = 1; j <= nDt; j++)
        {
            printf " %.3e", err[s, "a", j]
        }
        printf "\n"

        pv = observed(s, "v", 1e-9)
        pa = observed(s, "a", 1e-7)
        check(pv >= order[s] - 0.5,
            label[s] " velocity order " sprintf("%.2f", pv) " >= " \
            order[s] - 0.5)
        check(pa >= order[s] - 0.5,
            label[s] " acceleration order " sprintf("%.2f", pa) " >= " \
            order[s] - 0.5)
    }

    # BDF 1 against Euler (labels 3 and 1), BDF 2 against backward (4, 2)
    split("3 4", bdf, " ")
    split("1 2", ref, " ")
    split("v a", kinds2, " ")
    for (p = 1; p <= 2; p++)
    {
        same = 1
        for (j = 1; j <= nDt; j++)
        {
            for (k = 1; k <= 2; k++)
            {
                e1 = err[bdf[p], kinds2[k], j]
                e0 = err[ref[p], kinds2[k], j]
                if (!have[bdf[p], j] || !have[ref[p], j] ||
                    e1 - e0 > 1e-6*e0 || e0 - e1 > 1e-6*e0)
                {
                    same = 0
                }
            }
        }
        check(same, label[bdf[p]] " gives the errors of " label[ref[p]])
    }

    # The static runs
    for (f = nLabels*nDt + 1; f <= nLabels*nDt + 2; f++)
    {
        name = (f == nLabels*nDt + 1) ? "static" : "static restart"
        zero = 1
        split("velocity acceleration", m, " ")
        for (k = 1; k <= 2; k++)
        {
            v = metric(line[f], m[k])
            if (v == "" || v + 0 > 1e-9)
            {
                zero = 0
            }
        }
        n = split(line[f], w, " ")
        for (i = 1; i + 3 <= n; i++)
        {
            if (w[i] == "load" && w[i + 2] == "error")
            {
                if (w[i + 3] !~ number || w[i + 3] + 0 > 1e-9)
                {
                    zero = 0
                }
                nLoad++
            }
        }
        check(zero, name ": zero velocity and acceleration")
    }
    check(nLoad == 4, "static runs report the loaded-time errors")

    print ""
    print "Passed " nPass ", failed " nFail
    exit (nFail > 0)
}
' "${LOGS[@]}" | tee log.checks || failed "see log.checks in ${CASE_DIR}"

echo "============================================================"
echo "Regression test PASSED"
echo "============================================================"
