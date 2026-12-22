#!/bin/bash
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# Script
#     testSourceRoot.sh
#
# Description
#     Tests of the solids4foam source root that the installed copy of
#     solids4FoamScripts.sh sets for a case outside of a source tree, and that
#     the Make/options of the libraries inside tutorial cases use.
#
#     The tests run in a temporary directory and do not require an OpenFOAM
#     installation or a build of solids4foam.
#
#     Tests:
#       1. A case outside of a source tree gets the recorded root
#       2. A case inside a source tree is left to find its own root
#       3. SOLIDS4FOAM_ROOT from the environment is kept
#       4. An interactive shell is left as it is
#       5. The path of the source tree can have special characters
#       6. Nothing is set if the recorded source tree does not exist
#       7. Every tutorial Make/options that needs the root builds with it, and
#          stops with a clear error without it
#
# Usage
#     ./testSourceRoot.sh
#
# License
#     GNU Lesser General Public License, version 3.
#     https://www.gnu.org/licenses/lgpl-3.0.en.html
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#

set -u

TEST_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "${TEST_DIR}/../../.." && pwd)"

WORK_DIR="$(cd "$(mktemp -d)" && pwd)"
trap 'rm -rf "${WORK_DIR}"' EXIT

unset SOLIDS4FOAM_ROOT
mkdir -p "${WORK_DIR}/bin" "${WORK_DIR}/case"

N_FAIL=0

check()
{
    if [[ "$2" == "$3" ]]
    then
        echo "PASS: $1"
    else
        echo "FAIL: $1: expected '$2', got '$3'"
        N_FAIL=$((N_FAIL + 1))
    fi
}

# Install as applications/scripts/Allwmake does
FOAM_USER_APPBIN="${WORK_DIR}/bin" "${REPO}/applications/scripts/Allwmake" \
    > /dev/null
INSTALLED="${WORK_DIR}/bin/solids4FoamScripts.sh"

# The root set by sourcing the script $1 in the directory $2
root_from()
{
    ( cd "$2" && set -eu && source "$1" && echo "${SOLIDS4FOAM_ROOT:-unset}" )
}

check "outside a source tree" "${REPO}" \
    "$(root_from "${INSTALLED}" "${WORK_DIR}/case")"
check "inside a source tree" "unset" \
    "$(root_from "${INSTALLED}" "${REPO}/tutorials/fluids")"
check "SOLIDS4FOAM_ROOT is kept" "/some/root" \
    "$(export SOLIDS4FOAM_ROOT=/some/root; \
       root_from "${INSTALLED}" "${WORK_DIR}/case")"
check "interactive shell" "unset" \
    "$(cd "${WORK_DIR}/case" && bash --norc -i -c \
       "source '${INSTALLED}'; echo \${SOLIDS4FOAM_ROOT:-unset}" 2> /dev/null)"

# A source tree with special characters in its path, before and after it is
# removed
ODD="${WORK_DIR}/R&D o'brien a|b"
mkdir -p "${ODD}/applications/scripts" "${ODD}/etc" \
    "${ODD}/src/solids4FoamModels" "${WORK_DIR}/bin2"
cp "${REPO}/applications/scripts/Allwmake" \
    "${REPO}/applications/scripts/solids4FoamScripts.sh" \
    "${ODD}/applications/scripts/"
cp "${REPO}/etc/wmake-options" "${ODD}/etc/"
FOAM_USER_APPBIN="${WORK_DIR}/bin2" "${ODD}/applications/scripts/Allwmake" \
    > /dev/null
ODD_INSTALLED="${WORK_DIR}/bin2/solids4FoamScripts.sh"
check "special characters in the path" "${ODD}" \
    "$(root_from "${ODD_INSTALLED}" "${WORK_DIR}/case")"
rm -rf "${ODD}"
check "recorded source tree missing" "unset" \
    "$(root_from "${ODD_INSTALLED}" "${WORK_DIR}/case")"

# Make/options, read by make in a directory outside of the source tree
cat > "${WORK_DIR}/case/Makefile" << 'MAKEFILE'
WM_PROJECT = OpenFOAM
WM_PROJECT_VERSION = v2512
include options
show: ; @echo '$(firstword $(VERSION_SPECIFIC_INC))'
MAKEFILE

N_OPTIONS=0
while IFS= read -r OPTIONS
do
    N_OPTIONS=$((N_OPTIONS + 1))
    NAME="${OPTIONS#"${REPO}/tutorials/"}"
    # Without the PETSc rules, which need an OpenFOAM installation
    sed 's/^ifdef PETSC_DIR/ifdef NO_SUCH_VARIABLE/' "${OPTIONS}" \
        > "${WORK_DIR}/case/options"

    FLAG="$(SOLIDS4FOAM_ROOT="${REPO}" make -s -C "${WORK_DIR}/case" show 2>&1)"
    [[ "${FLAG}" == "-DOPENFOAM_COM" ]] \
        || check "${NAME}: with the root" "-DOPENFOAM_COM" "${FLAG}"

    if MESSAGE="$(make -s -C "${WORK_DIR}/case" show 2>&1)" \
        || [[ "${MESSAGE}" != *"set SOLIDS4FOAM_ROOT"* ]]
    then
        check "${NAME}: without the root" "a clear error" "${MESSAGE}"
    fi
done < <(find "${REPO}/tutorials" -path '*/Make/options' \
    -not -path '*/regressionTests/*' -not -path '*/verification/work/*' \
    -exec grep -l "SOLIDS4FOAM_ROOT" {} +)

if [[ ${N_OPTIONS} -eq 0 ]]
then
    check "tutorial Make/options" "some" "none"
fi
echo "${N_OPTIONS} tutorial Make/options checked"

if [[ ${N_FAIL} -ne 0 ]]
then
    echo "${N_FAIL} failed"
    exit 1
fi
echo "All tests passed"
