#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
CASE_DIR="${SCRIPT_DIR}/regressionTests/main"

# Source solids4Foam scripts. From PATH, as a tutorial's Allrun does, since
# this case is run both in place and from a copy at a different depth
source solids4FoamScripts.sh

# ============================================================
# windkesselMovingOutlet regression test
#
# The outlet pressure of a Windkessel on an outlet that moves at a constant
# velocity, against the exact solution. The flow rate into the Windkessel is
# the flow rate relative to the moving outlet.
# ============================================================

# Largest error over the run, relative to the final pressure (1.1e-4 with
# OpenFOAM-v2512)
TOL=5e-4

echo "============================================================"
echo "windkesselMovingOutlet regression test"
echo "============================================================"
echo

rm -rf "${CASE_DIR}"
mkdir -p "${CASE_DIR}"
for item in 0 constant system Allrun Allclean; do
    cp -a "${SCRIPT_DIR}/${item}" "${CASE_DIR}/"
done

failed=0

if ! (
        cd "${CASE_DIR}"
        ./Allclean > /dev/null 2>&1
        ./Allrun > log.Allrun 2>&1
    )
then
    echo "FAIL: Allrun failed"
    tail -n 20 "${CASE_DIR}/log.Allrun" || true
    failed=1
fi

if solids4Foam::regressionCaseSkipped "${CASE_DIR}/log.Allrun"; then
    echo "Regression test SKIPPED"
    exit 0
fi

pressure="${CASE_DIR}/postProcessing/outletPressure/0/p"

if [[ ! -s "${pressure}" ]]; then
    echo "FAIL: ${pressure} was not written"
    failed=1
else
    # Exact solution, with the charging pressure pc = p - Rch*Q:
    #     R C dpc/dt + pc = R Q,  pc(0) = -Rch*Q0
    # Q0 is the flow rate at the start, before the outlet moves, and Q the one
    # relative to the moving outlet. R, Rch and tau = R*C are set in 0/p, the
    # inlet velocity (1 m/s) in 0/U, the outlet velocity (0.1 m/s) in
    # 0/pointMotionU, and the area of the outlet is 0.1 m^2
    error=$(awk '
        BEGIN { R = 100; Rch = 20; tau = 1; Q0 = 0.1; Q = 0.1 - 0.1*0.1 }
        /^[ \t]*[0-9]/ {
            p = R*Q - (Rch*Q0 + R*Q)*exp(-$1/tau) + Rch*Q
            if ($1 > 0)
            {
                e = $2 - p; if (e < 0) e = -e; if (e > m) m = e; n++
            }
        }
        END { if (n < 100) m = 1e9; printf "%.3e\n", m/p }' "${pressure}")

    if awk "BEGIN {exit !(${error} <= ${TOL})}"; then
        echo "PASS: outlet pressure: largest relative error ${error} <= ${TOL}"
    else
        echo "FAIL: outlet pressure: largest relative error ${error} > ${TOL}"
        failed=1
    fi
fi

echo "============================================================"
if [[ ${failed} -ne 0 ]]; then
    echo "Regression test FAILED"
    echo "============================================================"
    exit 1
fi
echo "Regression test PASSED"
echo "============================================================"
