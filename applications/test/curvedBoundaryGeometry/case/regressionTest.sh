#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

# ============================================================
# Curved boundary geometry
# Runs Test-curvedPatchGeometry and Test-curvedBoundaryGeometry on the mesh of
# an annulus, whose inner wall is given as a cylinder and whose outer wall as
# an analytic surface in constant/curvedBoundaryDict. See README.md
# ============================================================

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
APPS=(Test-curvedPatchGeometry Test-curvedBoundaryGeometry)

# Source solids4Foam scripts. From PATH, as a tutorial's Allrun does, since
# this case is run both in place and from a copy at a different depth
source solids4FoamScripts.sh

echo "============================================================"
echo "Curved boundary geometry"
echo "============================================================"

# A skip where an application is not built, and a failure in CI, where they
# always are
for app in "${APPS[@]}"
do
    solids4Foam::requireTestApp "${app}" || exit $(( $? - 1 ))
done

# Run on a copy, as the tutorials' regression tests do: converting the case
# format moves files, which must not happen to the case itself
CASE_DIR="${SCRIPT_DIR}/regressionTests/main"
rm -rf "${CASE_DIR}"
mkdir -p "${CASE_DIR}"
cp -a "${SCRIPT_DIR}/constant" "${SCRIPT_DIR}/system" "${CASE_DIR}/"
cd "${CASE_DIR}"

solids4Foam::convertCaseFormat . > /dev/null
blockMesh > log.blockMesh 2>&1

failures=0

for app in "${APPS[@]}"
do
    status=0
    "${app}" > "log.${app}" 2>&1 || status=$?

    # The last line is "<app> PASSED" only if no check failed and none was
    # skipped
    if [[ ${status} -eq 0 ]] && grep -qx "${app} PASSED" "log.${app}"
    then
        echo "PASS: ${app}"
    else
        echo "FAIL: ${app}"
        grep -E "FAILED|SKIPPED" "log.${app}" || tail -n 20 "log.${app}"
        failures=$((failures + 1))
    fi
done

echo "============================================================"
if (( failures == 0 ))
then
    echo "Regression test PASSED"
    echo "============================================================"
    exit 0
fi

echo "Regression test FAILED (${failures} applications)"
echo "============================================================"
exit 1
