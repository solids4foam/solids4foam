#!/bin/bash
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# Script
#     testAlltestReport.sh
#
# Description
#     Shell tests for the way the top-level Alltest reports passed, skipped and
#     failed tests.
#
#     Alltest is copied to a temporary directory and run there on small stub
#     tutorials, one for each way in which a test can end. No OpenFOAM
#     installation or build of solids4foam is needed.
#
# Usage
#     ./testAlltestReport.sh
#
# License
#     GNU Lesser General Public License, version 3.
#     https://www.gnu.org/licenses/lgpl-3.0.en.html
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#

set -u

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"

WORK_DIR="$(mktemp -d)"
trap 'rm -rf "${WORK_DIR}"' EXIT

N_PASS=0
N_FAIL=0

# check <description> <file> <extended regular expression>
check()
{
    if grep -Eq -- "$3" "$2"
    then
        echo "  PASS: $1"
        N_PASS=$((N_PASS + 1))
    else
        echo "  FAIL: $1: no line matches '$3'"
        N_FAIL=$((N_FAIL + 1))
    fi
}

# checkStatus <description> <expected> <actual>
checkStatus()
{
    if [[ "$2" == "$3" ]]
    then
        echo "  PASS: $1"
        N_PASS=$((N_PASS + 1))
    else
        echo "  FAIL: $1: expected exit status $2 but got $3"
        N_FAIL=$((N_FAIL + 1))
    fi
}

# addScript <case> <Allrun|regressionTest.sh>, with its body on the standard
# input
addScript()
{
    local file="${WORK_DIR}/tutorials/$1/$2"
    mkdir -p "$(dirname "${file}")"
    {
        echo '#!/bin/bash'
        echo "source '${WORK_DIR}/applications/scripts/solids4FoamScripts.sh'"
        cat
    } > "${file}"
    chmod +x "${file}"
}

# runAlltest <log> <regression cases>...: run Alltest with these cases listed
runAlltest()
{
    local log="$1"
    shift

    rm -rf "${WORK_DIR}/tutorialsTest"
    awk -v cases="$*" '
        /^(REGRESSION_TESTS|START_FIRST)=\($/ {
            print
            n = split(cases, c, " ")
            for (i = 1; i <= n; i++) print "    \"" c[i] "\""
            inList = 1
            next
        }
        inList && /^\)$/ { inList = 0 }
        !inList
    ' "${REPO_DIR}/Alltest" > "${WORK_DIR}/Alltest"

    WM_PROJECT_DIR="${WORK_DIR}/OpenFOAM" WM_PROJECT=OpenFOAM \
        WM_PROJECT_VERSION=v0000 PETSC_DIR="" \
        bash "${WORK_DIR}/Alltest" -j 2 > "${log}" 2>&1
}

mkdir -p "${WORK_DIR}/applications/scripts" "${WORK_DIR}/OpenFOAM/bin/tools" \
    "${WORK_DIR}/tutorials"
cp "${REPO_DIR}/applications/scripts/solids4FoamScripts.sh" \
    "${WORK_DIR}/applications/scripts/"
touch "${WORK_DIR}/OpenFOAM/bin/tools/RunFunctions"

# Regression tests ------------------------------------------------------------
#
# Each script names ./Allrun, as Alltest smoke-tests a listed case whose
# regressionTest.sh does not run its Allrun

addScript reg/full regressionTest.sh <<'EOT'
./Allrun > log.Allrun
echo "PASS: stress"
EOT

addScript reg/partial regressionTest.sh <<'EOT'
./Allrun > log.Allrun
echo "PASS: segregated arm"
echo "SKIP: parallel arm (no mpirun)"
echo "SKIP: restart arm"
EOT

# The reason is only in the log of the Allrun
addScript reg/petsc regressionTest.sh <<'EOT'
mkdir -p arm
(solids4Foam::requirePetscOrExitSilently) > arm/log.Allrun
: ./Allrun
if solids4Foam::regressionCaseSkipped arm/log.Allrun
then
    echo "Skipping regression checks because the tutorial skipped here"
    exit 0
fi
echo "PASS: stress"
EOT

addScript reg/silent regressionTest.sh <<'EOT'
: ./Allrun
exit 0
EOT

addScript reg/noPassLine regressionTest.sh <<'EOT'
echo "Running in check-only mode: skipping Allclean and ./Allrun"
echo "parallel equals serial"
EOT

addScript reg/failing regressionTest.sh <<'EOT'
echo "SKIP: restart arm of ./Allrun"
echo "FAIL: stress"
exit 1
EOT

for c in full partial petsc silent noPassLine failing
do
    addScript "reg/$c" Allrun <<< 'echo done'
done

# Smoke tests -----------------------------------------------------------------

addScript smoke/runs Allrun <<< 'solids4Foam::runApplication echo End'

addScript smoke/foamExtend Allrun <<< 'solids4Foam::caseOnlyRunsWithFoamExtend'

addScript smoke/declaredTool Allrun <<'EOT'
echo "unzip: command not found, which is required for this case"
exit 0
EOT

addScript smoke/missingTool Allrun <<'EOT'
aToolThatDoesNotExist archive.zip
exit 0
EOT

addScript smoke/nothingRan Allrun <<< 'exit 0'

addScript smoke/solverError Allrun <<'EOT'
solids4Foam::runApplication false
exit 0
EOT

# Two cases that share a directory form one unit: the second must run when the
# first returns an error
mkdir -p "${WORK_DIR}/tutorials/smoke/unit"
touch "${WORK_DIR}/tutorials/smoke/unit/sharedFile"
addScript smoke/unit/first Allrun <<'EOT'
solids4Foam::runApplication echo End
exit 3
EOT
addScript smoke/unit/second Allrun <<< 'solids4Foam::runApplication echo End'

# Runs ------------------------------------------------------------------------

echo "A run with failures"
log="${WORK_DIR}/log.failures"
runAlltest "${log}" reg/full reg/partial reg/petsc reg/silent reg/noPassLine \
    reg/failing
checkStatus "the exit status is 1" 1 $?
check "a full test passes" "${log}" '^PASS: regression test passed in reg/full$'
check "a partly skipped test passes, and says so" "${log}" \
    '^PASS: .* reg/partial, with some checks skipped: parallel arm .*1 more'
check "a skipped test gives the reason of the tutorial" "${log}" \
    '^SKIP: .* reg/petsc: Skipping this case as PETSc is not installed$'
check "a silent test is not a pass" "${log}" '^SKIP: .* reg/silent: '
check "a test without PASS lines passes" "${log}" \
    '^PASS: regression test passed in reg/noPassLine$'
check "a failing test fails" "${log}" '^FAIL: .* reg/failing: exit status 1$'
check "the regression summary counts the tests" "${log}" \
    'regression tests: 3 passed, 2 skipped, 1 failed$'
check "a smoke test passes" "${log}" '^PASS: smoke test passed in smoke/runs$'
check "a smoke test skips on another OpenFOAM" "${log}" \
    '^SKIP: .* smoke/foamExtend: This case currently only runs in foam-extend$'
check "a smoke test skips when it declares a missing tool" "${log}" \
    '^SKIP: .* smoke/declaredTool: unzip: command not found'
check "a smoke test fails on an undeclared missing tool" "${log}" \
    '^FAIL: .* smoke/missingTool: .*aToolThatDoesNotExist: command not found$'
check "a smoke test that runs nothing fails" "${log}" \
    '^FAIL: .* smoke/nothingRan: no application ran'
check "a smoke test with an error in a log fails" "${log}" \
    '^FAIL: .* smoke/solverError: a log file has an error'
check "a case runs after an error in another case of its unit" "${log}" \
    '^PASS: smoke test passed in smoke/unit/second$'
check "the smoke summary counts the tests" "${log}" \
    'smoke tests: 3 passed, 2 skipped, 3 failed$'

echo "A run with skips and no failure"
rm -rf "${WORK_DIR}"/tutorials/smoke/{missingTool,nothingRan,solverError} \
    "${WORK_DIR}/tutorials/reg/failing"
log="${WORK_DIR}/log.skips"
runAlltest "${log}" reg/full reg/partial reg/petsc reg/silent reg/noPassLine
checkStatus "the exit status is 0" 0 $?
check "the regression summary counts the tests" "${log}" \
    'regression tests: 3 passed, 2 skipped, 0 failed$'
check "the smoke summary counts the tests" "${log}" \
    'smoke tests: 3 passed, 2 skipped, 0 failed$'
check "the summary lists the skipped tests" "${log}" \
    '^    reg/petsc: Skipping this case as PETSc is not installed$'

if (( N_FAIL > 0 ))
then
    echo
    echo "Output of the last run:"
    cat "${log}"
fi

echo
echo "${N_PASS} passed, ${N_FAIL} failed"
(( N_FAIL == 0 ))
