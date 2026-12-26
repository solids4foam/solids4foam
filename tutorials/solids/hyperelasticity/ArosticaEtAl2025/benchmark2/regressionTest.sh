#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
SOLIDS4FOAM_SCRIPTS="${SCRIPT_DIR}/../../../../../applications/scripts/solids4FoamScripts.sh"

if [[ -f "${SOLIDS4FOAM_SCRIPTS}" ]]; then
    source "${SOLIDS4FOAM_SCRIPTS}"
fi

# GNU sed, for the in-place edits below
solids4Foam::requireGnuSed

# ============================================================
# Arostica et al. (2025) benchmark 2 regression test
#
# The mixed displacement-pressure formulation on the coarse mesh, in serial and
# in parallel, for the first five time steps. This exercises the Schur field
# split with BoomerAMG, the scaled momentum Jacobian, the spring-dashpot
# conditions, the two cavity pressures and the decomposition of the
# tetrahedral mesh and its fibre fields.
#
# The displacement components of p0, p1 and p2 and the norms of the pressure
# field at the end are checked against reference values of this test, which are
# the same for both runs: these agree to about 1e-6. The run covers only the
# start of filling: it does not reach the active contraction, and is no check
# of the benchmark answer.
# ============================================================

END_TIME=0.005
N_PROCS=2

# Reference displacement components [m], and the largest and mean magnitude of
# the cell pressures [Pa]. The tolerance is relative to the displacement
# magnitude of the point and to the largest pressure
POINTS=(p0 p1 p2)
U_REF=(
    "-1.477845e-6 2.721260e-6 1.965766e-6"
    "-5.762735e-6 2.839163e-6 1.204232e-6"
    "-8.634418e-7 1.072e-9 5.346550e-7"
)
P_MAX_REF=52.98487
P_MEAN_REF=27.69488
REL_TOL=1e-3

ALLRUN_LOGFILE="log.Allrun"
SOLVER_LOGFILE="log.solids4Foam"

echo "============================================================"
echo "Arostica et al. (2025) benchmark 2 regression test"
echo "Coarse mesh, 1 and ${N_PROCS} processes, to t = ${END_TIME} s:"
for i in "${!POINTS[@]}"; do
    echo "${POINTS[$i]} u: (${U_REF[$i]}) m, within ${REL_TOL} |u|"
done
echo "Pressure, max and mean: ${P_MAX_REF} and ${P_MEAN_REF} Pa, within ${REL_TOL}"
echo "============================================================"
echo

# The plot script and the data cache shared by the benchmarks: next to this
# case, or, when this case is a copy (as Alltest-regression makes), in the
# source tree, which is at the same depth below the repository root
ARO_DIR="${SCRIPT_DIR}/.."
if [[ ! -f "${ARO_DIR}/plotVsReference.gnuplot" ]]; then
    ARO_DIR="${SCRIPT_DIR}/../../../../../tutorials/solids/hyperelasticity/ArosticaEtAl2025"
fi
export ARO_DIR

failures=0

# Run the case and check it. Arguments: the number of processes, and any
# further arguments of Allrun
run_and_check()
{
    local nProcs="$1"
    shift
    local allrunStatus=0
    local log i point ref dispFile u
    CASE_DIR="${REGRESSION_ROOT}/${nProcs}proc"

    echo "Running on ${nProcs} process(es)"

    rm -rf "${CASE_DIR}"
    mkdir -p "${CASE_DIR}"
    for item in "${SCRIPT_DIR}"/*; do
        [[ "$(basename "${item}")" == "regressionTests" ]] && continue
        cp -a "${item}" "${CASE_DIR}/"
    done

    # If this case has been run in place, leave its logs and results out: with
    # them, Allrun would not run the solver again
    rm -rf "${CASE_DIR}"/log.* "${CASE_DIR}"/postProcessing "${CASE_DIR}"/processor*

    "${SOLIDS4FOAM_SED}" -i "s/^endTime .*/endTime         ${END_TIME};/" \
        "${CASE_DIR}/system/controlDict"
    "${SOLIDS4FOAM_SED}" -i "s/^writeInterval .*/writeInterval   ${END_TIME};/" \
        "${CASE_DIR}/system/controlDict"
    "${SOLIDS4FOAM_SED}" -i \
        "s/^numberOfSubdomains .*/numberOfSubdomains  ${N_PROCS};/" \
        "${CASE_DIR}/system/decomposeParDict"

    ( cd "${CASE_DIR}" && ./Allrun coarse pressure "$@" \
        > "${ALLRUN_LOGFILE}" 2>&1 ) || allrunStatus=$?

    if solids4Foam::regressionCaseSkipped "${CASE_DIR}/${ALLRUN_LOGFILE}"; then
        echo "Skipping regression checks because the tutorial skipped here:"
        tail -n 2 "${CASE_DIR}/${ALLRUN_LOGFILE}" | sed 's/^/      | /'
        exit 0
    fi

    # The ends of the logs are printed, so that the cause is in the test output
    # itself (e.g. in CI, where the logs may not be kept)
    if (( allrunStatus != 0 )); then
        echo "FAIL: Allrun stopped with exit code ${allrunStatus}"
        for log in "${ALLRUN_LOGFILE}" "${SOLVER_LOGFILE}"; do
            echo "      (see ${CASE_DIR}/${log}, which ends with:)"
            tail -n 15 "${CASE_DIR}/${log}" 2>/dev/null | sed 's/^/      | /' \
                || true
        done
        exit 1
    fi

    # The run must have used the right number of processes and have finished,
    # with every linear and Newton solve converged
    if ! grep -Eq "^nProcs +: ${nProcs}$" "${CASE_DIR}/${SOLVER_LOGFILE}"; then
        echo "FAIL: the solver did not run on ${nProcs} process(es)"
        failures=$((failures + 1))
    fi

    if ! grep -q "^End" "${CASE_DIR}/${SOLVER_LOGFILE}"; then
        echo "FAIL: the solver did not run to completion"
        failures=$((failures + 1))
    elif grep -Eq "solve did not converge|SNES convergence error" \
        "${CASE_DIR}/${SOLVER_LOGFILE}"
    then
        echo "FAIL: a linear or Newton solve did not converge"
        failures=$((failures + 1))
    else
        echo "PASS: the solver ran to completion"
    fi

    for i in "${!POINTS[@]}"; do
        point="${POINTS[$i]}"
        ref="${U_REF[$i]}"
        dispFile="${CASE_DIR}/postProcessing/0"
        dispFile="${dispFile}/solidPointDisplacement_${point}.dat"

        # Columns: time ux uy uz |u|
        u=""
        if [[ -f "${dispFile}" ]]; then
            u=$(awk -v te="${END_TIME}" \
                '!/^#/ && ($1 - te)^2 <= 1e-12 {v = $2 " " $3 " " $4}
                END {print v}' "${dispFile}")
        fi

        if [[ -z "${u}" ]]; then
            echo "FAIL: no ${point} displacement at t = ${END_TIME} s"
            failures=$((failures + 1))
        elif awk -v v="${u}" -v r="${ref}" -v tol="${REL_TOL}" '
            BEGIN {
                n = split(v, a, " "); split(r, b, " ")
                for (k = 1; k <= 3; k++) {
                    if (a[k] !~ /^[-+]?[0-9.]+([eE][-+]?[0-9]+)?$/) n = 0
                    dd += (a[k] - b[k])^2
                    rr += b[k]^2
                }
                exit !(n == 3 && dd <= tol^2*rr)
            }'
        then
            echo "PASS: ${point} u = (${u}) m, reference (${ref}) m"
        else
            echo "FAIL: ${point} u = (${u}) m, reference (${ref}) m"
            failures=$((failures + 1))
        fi
    done

    solids4Foam::checkFieldNorms "pressure" "${CASE_DIR}/${END_TIME}/p" \
        "${P_MAX_REF}" "${P_MEAN_REF}" "${REL_TOL}" \
        || failures=$((failures + 1))
}

run_and_check 1
echo
run_and_check "${N_PROCS}" parallel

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
