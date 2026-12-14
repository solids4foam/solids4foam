#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
CASE_DIR="${REGRESSION_ROOT}/main"
RESTART_DIR="${REGRESSION_ROOT}/restart"
PF_DIR="${REGRESSION_ROOT}/pimpleFoam"
ITP_DIR="${REGRESSION_ROOT}/inflowTotalPressure"

# Source solids4Foam scripts
source "${SCRIPT_DIR}/../../../../applications/scripts/solids4FoamScripts.sh"

# ============================================================
# pipeWindkessel regression test
# 1. The outlet pressure against the exact solution of the Windkessel
#    (solids4Foam, pimpleFluid)
# 2. A restart: the case run to t = 0.5 on two ranks, reconstructed, and
#    continued in serial to t = 1, against the continuous run of 1.
# 3. The pipe solved by stock pimpleFoam (./Allrun pimpleFoam): the outlet
#    pressure against the exact solution, and its coupling records against
#    those of the solids4Foam run.
# 4. The backflow stabilisation of circulationPressure (inflowTotalPressure
#    yes on the outlet), which acts while the flow enters through the outlet
#    (0.5 < t < 1). The pipe is rigid and the flow incompressible, so the
#    network sees the same flow and its records must match those of run 1;
#    the area-weighted mean of the outlet pressure must stay the network's
#    pressure; and the pressure must no longer be uniform over the outlet.
# ============================================================

# ------------------------------------------------------------
# Regression tolerances and reference values
# ------------------------------------------------------------

# RMSE of the outlet pressure Po over 0 < t <= 1 against the exact solution
# (see analyse.py); about 1 % of the amplitude of Po
REF_RMSE=0.3385
RMSE_TOL=0.005

# Largest difference of a restarted row from the continuous one, relative to
# the range of its column: round-off, the restart being exact
RESTART_TOL=1e-9

# Largest difference of a row of the pimpleFoam run from the solids4Foam one,
# relative to the range of its column: round-off, the two solvers taking the
# same steps on the same mesh
PF_TOL=1e-9

# inflowTotalPressure: the largest difference of the area-weighted mean
# outlet pressure from the network's, relative to the range of the network
# pressure (measured: 2.7e-10, the precision of the written records), and the
# smallest largest spread of the kinematic pressure over the outlet (measured:
# 1.0 m2/s2 at t = 0.75; without the option it is 0)
ITP_MEAN_TOL=1e-8
ITP_SPREAD_MIN=0.1

# Log files
ALLRUN_LOGFILE="log.Allrun"

# Data files
COUPLING_FILE="postProcessing/circulationCoupling/0/coupling.dat"
RESTART_FILE="postProcessing/circulationCoupling/0.5/coupling.dat"

echo "============================================================"
echo "pipeWindkessel regression test"
echo "|RMSE - ${REF_RMSE}| < ${RMSE_TOL}, restart difference < ${RESTART_TOL},"
echo "pimpleFoam: |RMSE - ${REF_RMSE}| < ${RMSE_TOL}, difference from solids4Foam < ${PF_TOL}"
echo "inflowTotalPressure: difference from run 1 < ${PF_TOL}, mean outlet pressure"
echo "within ${ITP_MEAN_TOL} of range of the network's, outlet spread > ${ITP_SPREAD_MIN}"
echo "============================================================"
echo

prepare_case() {
    local d="$1"
    rm -rf "${d}"
    mkdir -p "${d}"

    # Copy the inputs only: no results of a previous run of the tutorial
    for item in "${SCRIPT_DIR}"/*; do
        base_item=$(basename "${item}")
        case "${base_item}" in
            regressionTests|postProcessing|processor*|log.*)
                continue
                ;;
        esac
        if [[ "${base_item}" != "0" \
           && "${base_item}" =~ ^[0-9.eE+-]+$ ]]; then
            continue
        fi
        cp -a "${item}" "${d}/"
    done
}

set_entry() {
    foamDictionary -entry "$2" -set "$3" "$1" > /dev/null
}

# ------------------------------------------------------------
# Clean & run cases
# ------------------------------------------------------------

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

if [ "$CHECK_ONLY" = false ]; then
    prepare_case "${CASE_DIR}"
    ( cd "${CASE_DIR}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 )
else
    echo "Running in check-only mode: skipping Allclean and Allrun"
fi

if solids4Foam::regressionCaseSkipped "${CASE_DIR}/${ALLRUN_LOGFILE}"; then
    echo "Skipping regression checks because the tutorial skipped in this environment"
    exit 0
fi

if [ "$CHECK_ONLY" = false ]; then
    prepare_case "${RESTART_DIR}"
    (
        cd "${RESTART_DIR}"
        set_entry system/decomposeParDict numberOfSubdomains 2
        set_entry system/decomposeParDict method scotch
        set_entry system/controlDict endTime 0.5
        set_entry system/controlDict writeInterval 10
        solids4Foam::runApplication blockMesh
        solids4Foam::runApplication decomposePar
        solids4Foam::runParallel solids4Foam
        solids4Foam::runApplication reconstructPar -latestTime
        rm -rf processor*
        set_entry system/controlDict endTime 1
        set_entry system/controlDict startFrom latestTime
        solids4Foam::runApplication -s restart solids4Foam
    ) > "${RESTART_DIR}/${ALLRUN_LOGFILE}" 2>&1 || true

    prepare_case "${PF_DIR}"
    ( cd "${PF_DIR}" && ./Allrun pimpleFoam > "${ALLRUN_LOGFILE}" 2>&1 )

    # The outlet pressure's area-weighted mean, minimum and maximum, every
    # step
    prepare_case "${ITP_DIR}"
    # foamDictionary reports an added entry on stderr; the spread check below
    # fails if the option is not set
    set_entry "${ITP_DIR}/0/p" boundaryField/outlet/inflowTotalPressure yes \
        2> /dev/null
    cat >> "${ITP_DIR}/system/controlDict" << 'FUNCTIONS'

functions
{
    outletMean
    {
        type            surfaceFieldValue;
        libs            (fieldFunctionObjects);
        regionType      patch;
        name            outlet;
        operation       areaAverage;
        fields          (p);
        writeFields     false;
        log             false;
    }
    outletMin
    {
        $outletMean;
        operation       min;
    }
    outletMax
    {
        $outletMean;
        operation       max;
    }
}
FUNCTIONS
    ( cd "${ITP_DIR}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 ) || true
fi

# ------------------------------------------------------------
# Checks
# ------------------------------------------------------------

failures=0

# The RMSE of the outlet pressure of a coupling.dat against the exact solution
#    Pc(t) = A R/(1+(wRC)^2) [sin wt - wRC cos wt + wRC exp(-t/RC)]
#    Po(t) = Pc(t) + Rch A sin wt,  A = 1, w = 2 pi, R = 10, Rch = 1, C = 0.01
outlet_rmse() {
    [[ -f "$1" ]] || return 0
    awk '
        /^# time/ { for (i = 3; i <= NF; i++) if ($i == "outlet.Ppatch") c = i - 1 }
        /^#/ || NF == 0 { next }
        $1 > 0 && $1 <= 1 + 1e-9 {
            A = 1; w = 8*atan2(1, 1); R = 10; Rch = 1; C = 0.01; k = w*R*C
            t = $1
            pc = A*R/(1 + k*k)*(sin(w*t) - k*cos(w*t) + k*exp(-t/(R*C)))
            e = $c - (pc + Rch*A*sin(w*t))
            s += e*e; n++
        }
        END { if (n > 0 && c > 0) printf "%.6g", sqrt(s/n) }
    ' "$1"
}

# check_rmse <label> <coupling.dat>
check_rmse() {
    local rmse
    rmse=$(outlet_rmse "$2")
    if [[ -z "${rmse}" ]]; then
        echo "FAIL: Could not compute the ${1} RMSE from ${COUPLING_FILE}"
        failures=$((failures + 1))
    elif awk -v r="${rmse}" -v ref="${REF_RMSE}" -v tol="${RMSE_TOL}" \
        'BEGIN { d = r - ref; exit !((d < 0 ? -d : d) < tol) }'
    then
        printf "PASS: %s RMSE of the outlet pressure = %s (reference %s)\n" \
            "$1" "${rmse}" "${REF_RMSE}"
    else
        printf "FAIL: %s RMSE of the outlet pressure = %s (reference %s)\n" \
            "$1" "${rmse}" "${REF_RMSE}"
        failures=$((failures + 1))
    fi
}

# The largest difference between the rows of two coupling.dat files with
# t > tmin, relative to the range of each column; "rows" if they do not have
# the same times, "none" if a file is missing
coupling_diff() {
    local tmin="$3"
    [[ -f "$1" && -f "$2" ]] || { echo "none"; return; }
    awk -v tmin="${tmin}" '
        /^#/ || NF == 0 { next }
        FNR == NR {
            if ($1 > tmin + 1e-9) {
                for (i = 1; i <= NF; i++) {
                    ref[$1, i] = $i
                    if (!(i in lo) || $i < lo[i]) lo[i] = $i
                    if (!(i in hi) || $i > hi[i]) hi[i] = $i
                }
                nref++
            }
            next
        }
        $1 > tmin + 1e-9 {
            if (!(($1, 1) in ref)) { missing++; next }
            for (i = 2; i <= NF; i++) {
                range = hi[i] - lo[i]
                d = $i - ref[$1, i]
                d = (d < 0 ? -d : d)/(range > 0 ? range : 1)
                if (d > worst) worst = d
            }
            n++
        }
        END {
            if (missing > 0 || n == 0 || n != nref) print "rows"
            else printf "%.3g", worst + 0
        }
    ' "$1" "$2"
}

# 1. The outlet pressure against the exact solution
check_rmse "solids4Foam" "${CASE_DIR}/${COUPLING_FILE}"

# 2. The restart: the rows of (0.5, 1] against the continuous run
if grep -q "circulationCoupler: resumed from" \
    "${RESTART_DIR}/log.solids4Foam.restart" 2> /dev/null
then
    echo "PASS: the restarted run resumed from the circulation checkpoint"
else
    echo "FAIL: the restarted run did not resume from the circulation checkpoint"
    failures=$((failures + 1))
fi

restart_diff=$(coupling_diff "${CASE_DIR}/${COUPLING_FILE}" \
    "${RESTART_DIR}/${RESTART_FILE}" 0.5)

if [[ "${restart_diff}" == "none" || "${restart_diff}" == "rows" ]]; then
    echo "FAIL: the restarted run's rows do not match those of the continuous run"
    failures=$((failures + 1))
elif awk -v d="${restart_diff}" -v tol="${RESTART_TOL}" \
    'BEGIN { exit !(d < tol) }'
then
    printf "PASS: restarted rows differ from the continuous run by %s of range\n" \
        "${restart_diff}"
else
    printf "FAIL: restarted rows differ from the continuous run by %s of range\n" \
        "${restart_diff}"
    failures=$((failures + 1))
fi

# 3. The pipe solved by stock pimpleFoam: against the exact solution, and
#    against the solids4Foam run row by row
check_rmse "pimpleFoam" "${PF_DIR}/${COUPLING_FILE}"

pf_diff=$(coupling_diff "${CASE_DIR}/${COUPLING_FILE}" \
    "${PF_DIR}/${COUPLING_FILE}" 0)

if [[ "${pf_diff}" == "none" || "${pf_diff}" == "rows" ]]; then
    echo "FAIL: the pimpleFoam run's rows do not match those of the solids4Foam run"
    failures=$((failures + 1))
elif awk -v d="${pf_diff}" -v tol="${PF_TOL}" \
    'BEGIN { exit !(d < tol) }'
then
    printf "PASS: pimpleFoam rows differ from the solids4Foam run by %s of range\n" \
        "${pf_diff}"
else
    printf "FAIL: pimpleFoam rows differ from the solids4Foam run by %s of range\n" \
        "${pf_diff}"
    failures=$((failures + 1))
fi

# 4. inflowTotalPressure: the network sees the same flow, the mean outlet
#    pressure is the network's, and the outlet pressure is not uniform
itp="inflowTotalPressure"
itp_diff=$(coupling_diff "${CASE_DIR}/${COUPLING_FILE}" \
    "${ITP_DIR}/${COUPLING_FILE}" 0)

if [[ "${itp_diff}" == "none" || "${itp_diff}" == "rows" ]]; then
    echo "FAIL: ${itp}: the coupling rows do not match those of run 1"
    failures=$((failures + 1))
elif awk -v d="${itp_diff}" -v tol="${PF_TOL}" 'BEGIN { exit !(d < tol) }'
then
    printf "PASS: %s: coupling rows differ from run 1 by %s of range\n" \
        "${itp}" "${itp_diff}"
else
    printf "FAIL: %s: coupling rows differ from run 1 by %s of range\n" \
        "${itp}" "${itp_diff}"
    failures=$((failures + 1))
fi

# The largest |rho*mean(p) - P| over the steps, relative to the range of P
itp_mean=""
mean_file=$(find "${ITP_DIR}/postProcessing/outletMean" \
    -name surfaceFieldValue.dat 2> /dev/null | head -1 || true)
if [[ -n "${mean_file}" && -f "${ITP_DIR}/${COUPLING_FILE}" ]]; then
    rho=$(foamDictionary -entry coupling/rho -value \
        "${ITP_DIR}/constant/circulationProperties")
    itp_mean=$(awk -v rho="${rho}" '
        FNR == NR {
            if (!/^#/ && NF > 1) mean[sprintf("%.6g", $1)] = $2
            next
        }
        /^# time/ {
            for (i = 3; i <= NF; i++) if ($i == "outlet.Ppatch") c = i - 1
        }
        /^#/ || NF == 0 { next }
        {
            t = sprintf("%.6g", $1)
            if (!(t in mean) || c == 0) next
            if (n == 0 || $c < lo) lo = $c
            if (n == 0 || $c > hi) hi = $c
            d = rho*mean[t] - $c
            d = (d < 0 ? -d : d)
            if (d > worst) worst = d
            n++
        }
        END { if (n > 0 && hi > lo) printf "%.3g", worst/(hi - lo) }
    ' "${mean_file}" "${ITP_DIR}/${COUPLING_FILE}")
fi

if [[ -z "${itp_mean}" ]]; then
    echo "FAIL: ${itp}: no mean outlet pressure record"
    failures=$((failures + 1))
elif awk -v d="${itp_mean}" -v tol="${ITP_MEAN_TOL}" \
    'BEGIN { exit !(d < tol) }'
then
    printf "PASS: %s: mean outlet pressure differs from P by %s of range\n" \
        "${itp}" "${itp_mean}"
else
    printf "FAIL: %s: mean outlet pressure differs from P by %s of range\n" \
        "${itp}" "${itp_mean}"
    failures=$((failures + 1))
fi

# The largest spread, max(p) - min(p), of the kinematic pressure over the
# outlet
itp_spread=""
min_file=$(find "${ITP_DIR}/postProcessing/outletMin" \
    -name surfaceFieldValue.dat 2> /dev/null | head -1 || true)
max_file=$(find "${ITP_DIR}/postProcessing/outletMax" \
    -name surfaceFieldValue.dat 2> /dev/null | head -1 || true)
if [[ -n "${min_file}" && -n "${max_file}" ]]; then
    itp_spread=$(awk '
        /^#/ || NF < 2 { next }
        FNR == NR { lo[$1] = $2; next }
        ($1 in lo) { s = $2 - lo[$1]; if (s > worst) worst = s; n++ }
        END { if (n > 0) printf "%.3g", worst }
    ' "${min_file}" "${max_file}")
fi

if [[ -z "${itp_spread}" ]]; then
    echo "FAIL: ${itp}: no outlet pressure minimum or maximum record"
    failures=$((failures + 1))
elif awk -v s="${itp_spread}" -v m="${ITP_SPREAD_MIN}" \
    'BEGIN { exit !(s > m) }'
then
    printf "PASS: %s: largest spread of the outlet pressure %s m2/s2\n" \
        "${itp}" "${itp_spread}"
else
    printf "FAIL: %s: largest spread of the outlet pressure %s m2/s2 (> %s)\n" \
        "${itp}" "${itp_spread}" "${ITP_SPREAD_MIN}"
    failures=$((failures + 1))
fi

# Clean cases again, keeping them when a check failed
if [[ "$CHECK_ONLY" = false && ${failures} -eq 0 ]]; then
    ( cd "${CASE_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
    ( cd "${RESTART_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
    ( cd "${PF_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
    ( cd "${ITP_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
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
