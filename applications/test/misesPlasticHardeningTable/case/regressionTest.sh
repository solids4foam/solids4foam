#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

# ============================================================
# Hardening table checks
# Runs Test-misesPlasticHardeningTable on a one-cell mesh, which drives
# linearElasticMisesPlastic and neoHookeanElasticMisesPlastic, with a
# two-point hardening table, within the table and past its ends, for each
# outOfBounds setting
# ============================================================

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
LOGFILE="log.Test-misesPlasticHardeningTable"

# Source solids4Foam scripts. From PATH, as a tutorial's Allrun does, since
# this case is run both in place and from a copy at a different depth
source solids4FoamScripts.sh

echo "============================================================"
echo "Hardening table checks"
echo "============================================================"

# A skip where the application is not built, and a failure in CI, where it
# always is
solids4Foam::requireTestApp Test-misesPlasticHardeningTable \
    || exit $(( $? - 1 ))

# Run on a copy, as the tutorials' regression tests do: converting the case
# format moves files, which must not happen to the case itself
CASE_DIR="${SCRIPT_DIR}/regressionTests/main"
rm -rf "${CASE_DIR}"
mkdir -p "${CASE_DIR}/0"
cp -a "${SCRIPT_DIR}/constant" "${SCRIPT_DIR}/system" "${CASE_DIR}/"
cd "${CASE_DIR}"

solids4Foam::convertCaseFormat . > /dev/null
blockMesh > log.blockMesh 2>&1

status=0
Test-misesPlasticHardeningTable > "${LOGFILE}" 2>&1 || status=$?

grep -E "^(PASS|FAIL):" "${LOGFILE}" || true

summary=$(grep -E "^Hardening table checks: [0-9]+ passed, 0 failed" "${LOGFILE}" \
    || true)

echo
if [[ ${status} -ne 0 || -z "${summary}" ]]; then
    echo "FAIL: the application failed or did not finish"
    tail -n 20 "${LOGFILE}"
    echo "============================================================"
    echo "Regression test FAILED"
    echo "============================================================"
    exit 1
fi

echo "PASS: ${summary}"

# Each law warns in the one step that has no solution, and in no other
warnings=$(grep -c "Newton loop .*not converging" "${LOGFILE}" || true)

if [[ "${warnings}" -ne 2 ]]; then
    echo "FAIL: ${warnings} Newton loop warnings, where 2 are expected"
    echo "============================================================"
    echo "Regression test FAILED"
    echo "============================================================"
    exit 1
fi

echo "PASS: the Newton loop warns only where there is no solution"
echo "============================================================"
echo "Regression test PASSED"
echo "============================================================"
