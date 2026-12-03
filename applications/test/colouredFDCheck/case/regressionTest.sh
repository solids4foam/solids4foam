#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

# ============================================================
# colouredFiniteDifferenceJacobian directional check metric
# Runs Test-colouredFDCheck, which checks that a check that cannot be
# evaluated (zero reference, NaN or infinite norms, overflow) rejects the
# finite-difference block, and that a finite error is compared with the
# tolerance as before
# ============================================================

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
LOGFILE="log.Test-colouredFDCheck"

source solids4FoamScripts.sh

echo "============================================================"
echo "colouredFiniteDifferenceJacobian directional check metric"
echo "============================================================"

solids4Foam::requireTestApp Test-colouredFDCheck \
    || exit $(( $? - 1 ))

CASE_DIR="${SCRIPT_DIR}/regressionTests/main"
rm -rf "${CASE_DIR}"
mkdir -p "${CASE_DIR}"
cd "${CASE_DIR}"

status=0
Test-colouredFDCheck > "${LOGFILE}" 2>&1 || status=$?

if grep -q "^SKIP:" "${LOGFILE}"; then
    grep "^SKIP:" "${LOGFILE}"
    exit 0
fi

grep -E "^(PASS|FAIL):" "${LOGFILE}" || true

summary=$(grep -E "^Directional check metric: [0-9]+ passed, 0 failed" "${LOGFILE}" || true)

echo
if [[ ${status} -ne 0 || -z "${summary}" ]]; then
    echo "FAIL: ${summary:-see ${LOGFILE}}"
    tail -n 20 "${LOGFILE}"
    echo "============================================================"
    echo "Regression test FAILED"
    echo "============================================================"
    exit 1
fi

echo "PASS: ${summary}"
echo "============================================================"
echo "Regression test PASSED"
echo "============================================================"
