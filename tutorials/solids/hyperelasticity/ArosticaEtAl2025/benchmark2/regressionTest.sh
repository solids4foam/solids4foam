#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
CASE_DIR="${REGRESSION_ROOT}/coarse"
SOLIDS4FOAM_SCRIPTS="${SCRIPT_DIR}/../../../../../applications/scripts/solids4FoamScripts.sh"

if [[ -f "${SOLIDS4FOAM_SCRIPTS}" ]]; then
    source "${SOLIDS4FOAM_SCRIPTS}"
fi

# GNU sed, for the in-place edits below
solids4Foam::requireGnuSed

# ============================================================
# Arostica et al. (2025) benchmark 2 regression test
#
# The mixed displacement-pressure formulation on the coarse mesh, in
# parallel, for the first five time steps. This exercises the Schur field
# split with BoomerAMG, the scaled momentum Jacobian, the spring-dashpot
# conditions, the two cavity pressures and the decomposition of the
# tetrahedral mesh and its fibre fields.
#
# The displacement magnitudes of p0, p1 and p2 at the end are checked against
# reference values of this test. The run covers only the start of filling: it
# does not reach the active contraction, and is no check of the benchmark
# answer.
# ============================================================

END_TIME=0.005
N_PROCS=2

# Reference displacement magnitudes [m], and the relative tolerance
POINTS=(p0 p1 p2)
MAG_U_REF=(3.5580e-6 6.5153e-6 1.0302e-6)
REL_TOL=0.02

ALLRUN_LOGFILE="log.Allrun"
SOLVER_LOGFILE="log.solids4Foam"

echo "============================================================"
echo "Arostica et al. (2025) benchmark 2 regression test"
echo "Coarse mesh, ${N_PROCS} processes, to t = ${END_TIME} s:"
for i in "${!POINTS[@]}"; do
    echo "${POINTS[$i]} |u|: ${MAG_U_REF[$i]} m, within ${REL_TOL}"
done
echo "============================================================"
echo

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

# The plot script and the data cache shared by the benchmarks: next to this
# case, or, when this case is a copy (as Alltest-regression makes), in the
# source tree, which is at the same depth below the repository root
ARO_DIR="${SCRIPT_DIR}/.."
if [[ ! -f "${ARO_DIR}/plotVsReference.gnuplot" ]]; then
    ARO_DIR="${SCRIPT_DIR}/../../../../../tutorials/solids/hyperelasticity/ArosticaEtAl2025"
fi
export ARO_DIR

allrunStatus=0
( cd "${CASE_DIR}" && ./Allrun coarse pressure parallel \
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

failures=0

# The run must have been parallel and have finished, with every linear and
# Newton solve converged
if ! grep -Eq "^nProcs +: ${N_PROCS}$" "${CASE_DIR}/${SOLVER_LOGFILE}"; then
    echo "FAIL: the solver did not run on ${N_PROCS} processes"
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
    ref="${MAG_U_REF[$i]}"
    dispFile="${CASE_DIR}/postProcessing/0/solidPointDisplacement_${point}.dat"

    # Columns: time ux uy uz |u|
    magU=""
    if [[ -f "${dispFile}" ]]; then
        magU=$(awk -v te="${END_TIME}" \
            '!/^#/ && ($1 - te)^2 <= 1e-12 {v = $5} END {print v}' \
            "${dispFile}")
    fi

    if [[ -z "${magU}" ]]; then
        echo "FAIL: no ${point} displacement at t = ${END_TIME} s"
        failures=$((failures + 1))
    elif awk -v v="${magU}" -v r="${ref}" -v tol="${REL_TOL}" \
        'BEGIN {d = v - r; if (d < 0) d = -d; exit !(d <= tol*r)}'
    then
        printf "PASS: %s |u| = %.6g m (reference %s m)\n" \
            "${point}" "${magU}" "${ref}"
    else
        printf "FAIL: %s |u| = %.6g m (reference %s m)\n" \
            "${point}" "${magU}" "${ref}"
        failures=$((failures + 1))
    fi
done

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
