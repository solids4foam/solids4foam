#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

# ============================================================
# highOrderPatchRemap checks
# Runs Test-highOrderPatchRemap, which checks the high-order conservative
# face remap on 2-D and planar 3-D non-matching interfaces: polynomial
# reproduction, conservation, convergence order and the reporting of
# invalid interfaces
# ============================================================

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
LOGFILE="log.Test-highOrderPatchRemap"

# Source solids4Foam scripts. From PATH, as a tutorial's Allrun does, since
# this case is run both in place and from a copy at a different depth
source solids4FoamScripts.sh

echo "============================================================"
echo "highOrderPatchRemap checks"
echo "============================================================"

# The remap is only built for OpenFOAM.com
solids4Foam::caseDoesNotRunWithFoamExtend
solids4Foam::caseDoesNotRunWithOpenFOAMOrg

# A skip where the application is not built, and a failure in CI, where it
# always is
solids4Foam::requireTestApp Test-highOrderPatchRemap \
    || exit $(( $? - 1 ))

# Run in a copy, so that the log is not written next to the case files
CASE_DIR="${SCRIPT_DIR}/regressionTests/main"
rm -rf "${CASE_DIR}"
mkdir -p "${CASE_DIR}"
cd "${CASE_DIR}"

status=0
Test-highOrderPatchRemap > "${LOGFILE}" 2>&1 || status=$?

grep -E "^ *(PASS|FAIL):" "${LOGFILE}" || true

summary=$(grep -E "^ALL PASSED: 0 failed checks" "${LOGFILE}" || true)

echo
if [[ ${status} -ne 0 || -z "${summary}" ]]; then
    echo "FAIL: $(grep -E "^FAILED: " "${LOGFILE}" || echo "the application did not finish")"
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
