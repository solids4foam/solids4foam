#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"

# Source solids4Foam scripts. From PATH, as a tutorial's Allrun does, since
# this case is run both in place and from a copy at a different depth
source solids4FoamScripts.sh

# ============================================================
# quasiMonolithicNonNewtonian regression test
#
# channel: a power-law fluid in a plane channel with a Windkessel outlet. The
# outlet pressure is compared with the exact solution of the Windkessel
# equation for the prescribed flow rate, and the developed flow at the end of
# the run with the exact power-law solution.
#
# pressureInletVelocity, meanVelocityForce: newtonIcoFluid does not support
# this velocity condition and this fvOption, and must stop with an error.
# ============================================================

# Largest errors of the outlet pressure over the run, relative to its final
# value; of the pressure gradient, relative; and of the velocity, relative to
# the centreline velocity (3.4e-4, 3.1e-3 and 2.4e-3 with OpenFOAM-v2512)
WINDKESSEL_TOL=1e-3
GRADIENT_TOL=6e-3
VELOCITY_TOL=5e-3

ALLRUN_LOGFILE="log.Allrun"

echo "============================================================"
echo "quasiMonolithicNonNewtonian regression test"
echo "============================================================"
echo

prepare_variant() {
    local case_dir=$1

    rm -rf "${case_dir}"
    mkdir -p "${case_dir}"

    # Only the case inputs, and cleaned: runApplication skips an application
    # whose log already exists
    for item in 0 constant system Allrun Allclean; do
        cp -a "${SCRIPT_DIR}/${item}" "${case_dir}/"
    done

    ( cd "${case_dir}" && ./Allclean > /dev/null 2>&1 )
}

run_variant() {
    ( cd "$1" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 )
}

failed=0

check() {
    local label=$1
    local value=$2
    local tol=$3

    if awk "BEGIN {exit !(${value} <= ${tol})}"; then
        echo "PASS: ${label}: ${value} <= ${tol}"
    else
        echo "FAIL: ${label}: ${value} > ${tol}"
        failed=1
    fi
}

# ------------------------------------------------------------
# Channel
# ------------------------------------------------------------

channel="${REGRESSION_ROOT}/channel"
prepare_variant "${channel}"

if ! run_variant "${channel}"; then
    echo "FAIL: channel: Allrun failed"
    tail -n 20 "${channel}/${ALLRUN_LOGFILE}" || true
    failed=1
fi

if solids4Foam::regressionCaseSkipped "${channel}/${ALLRUN_LOGFILE}"
then
    echo "Regression test SKIPPED"
    exit 0
fi

pressure="${channel}/postProcessing/fluid/outletPressure/0/surfaceFieldValue.dat"
probes="${channel}/postProcessing/pressureProbes/fluid/0/p"
profile="${channel}/postProcessing/velocityProfile/fluid/2/profile_U.xy"

if ! grep -q "^End" "${channel}/log.solids4Foam" 2> /dev/null; then
    echo "FAIL: channel: the solver did not run to the end time"
    failed=1
fi

for file in "${pressure}" "${probes}" "${profile}"; do
    if [[ ! -s "${file}" ]]; then
        echo "FAIL: ${file} was not written"
        failed=1
    fi
done

if [[ ${failed} -eq 0 ]]; then
    # Exact outlet pressure for Q = Qmax*min(t, 1), from
    #     p + R C dp/dt = (R + Rch) Q + C R Rch dQ/dt,  p(0) = 0
    check "channel: Windkessel outlet pressure" \
        "$(awk '
            function ramp(t)
            {
                return (R + Rch)*Qmax*t - tau*R*Qmax*(1 - exp(-t/tau))
            }
            function exact(t)
            {
                if (t <= 1) return ramp(t)
                return (R + Rch)*Qmax \
                  + (ramp(1) - Rch*Qmax - R*Qmax)*exp(-(t - 1)/tau)
            }
            BEGIN { R = 100; Rch = 20; C = 0.01; Qmax = 0.1; tau = R*C }
            /^[ \t]*[0-9]/ {
                e = $2 - exact($1); if (e < 0) e = -e; if (e > m) m = e; t = $1
            }
            END { printf "%.3e\n", m/exact(t) }' "${pressure}")" \
        "${WINDKESSEL_TOL}"

    # Exact pressure gradient, k*(Um*(2*n + 1)/n)^n = 2, between the probes,
    # which are 2 m apart
    check "channel: pressure gradient of the power-law fluid" \
        "$(awk '/^[ \t]*[0-9]/ {g = ($2 - $3)/2}
            END {e = g/2 - 1; printf "%.3e\n", (e < 0 ? -e : e)}' \
            "${probes}")" \
        "${GRADIENT_TOL}"

    # Exact velocity profile, u = 4/3*(1 - (1 - y)^3)
    check "channel: velocity profile of the power-law fluid" \
        "$(awk '/^[ \t]*[0-9]/ {
                e = $2/(4/3) - (1 - (1 - $1)^3)
                if (e < 0) e = -e
                if (e > m) m = e
                n++
            }
            END {if (n < 10) m = 1; printf "%.3e\n", m}' "${profile}")" \
        "${VELOCITY_TOL}"
fi

# ------------------------------------------------------------
# Refused set-ups
# ------------------------------------------------------------

check_refused() {
    local label=$1
    local message=$2
    local log="${REGRESSION_ROOT}/${label}/log.solids4Foam"

    run_variant "${REGRESSION_ROOT}/${label}" || true

    if grep -q "FOAM FATAL ERROR" "${log}" 2> /dev/null \
        && grep -q "${message}" "${log}"
    then
        echo "PASS: ${label}: refused"
    else
        echo "FAIL: ${label}: not refused with \"${message}\""
        failed=1
    fi
}

prepare_variant "${REGRESSION_ROOT}/pressureInletVelocity"
foamDictionary -entry boundaryField.outlet.type -set pressureInletVelocity \
    "${REGRESSION_ROOT}/pressureInletVelocity/0/fluid/U" > /dev/null
foamDictionary -entry boundaryField.outlet.value -set "uniform (0 0 0)" \
    "${REGRESSION_ROOT}/pressureInletVelocity/0/fluid/U" > /dev/null
check_refused pressureInletVelocity \
    "condition of U on patch outlet is not supported by newtonIcoFluid"

prepare_variant "${REGRESSION_ROOT}/meanVelocityForce"
cp "${SCRIPT_DIR}/constant/fluid/fvOptions.meanVelocityForce" \
    "${REGRESSION_ROOT}/meanVelocityForce/constant/fluid/fvOptions"
check_refused meanVelocityForce "newtonIcoFluid does not support the fvOption"

echo "============================================================"
if [[ ${failed} -ne 0 ]]; then
    echo "Regression test FAILED"
    echo "============================================================"
    exit 1
fi
echo "Regression test PASSED"
echo "============================================================"
