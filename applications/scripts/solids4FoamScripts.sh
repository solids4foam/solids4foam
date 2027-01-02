#!/bin/bash
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# Library
#     solids4Foam bash functions for converting a case to the appropriate
#     OpenFOAM format
#
#     The script broadly follows the style given at
#     https://google.github.io/styleguide/shellguide.html as well as the OpenFOAM
#     coding style at https://openfoam.org/dev/coding-style-guide
#     The script is checked with https://www.shellcheck.net
#
# Authors
#     Philip Cardiff, UCD
#
# License
#     This file is part of solids4foam.
#
#     solids4foam is free software: you can redistribute it and/or modify it
#     under the terms of the GNU General Public License as published by the
#     Free Software Foundation, either version 3 of the License, or (at your
#     option) any later version.
#
#     solids4foam is distributed in the hope that it will be useful, but
#     WITHOUT ANY WARRANTY; without even the implied warranty of
#     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
#     General Public License for more details.
#
#     You should have received a copy of the GNU General Public License
#     along with solids4foam.  If not, see <http://www.gnu.org/licenses/>.
#
# Partly based on
#     bin/tools/RunFunctions
#     of OpenFOAM-v2012 (runApplication, runParallel and
#     getNumberOfProcessors), whose header says:
#         Copyright (C) 2011-2016 OpenFOAM Foundation
#         Copyright (C) 2015-2020 OpenCFD Ltd.
#     It is distributed under the GNU General Public License, version 3 or
#     (at your option) any later version.
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#

# On macOS, ensure OpenFOAM libraries remain discoverable for child processes.
# The ":-" defaults keep sourcing safe under "set -u" when no OpenFOAM
# environment is loaded, and empty entries are not added to the path.
case "$(uname -s)" in
Darwin)
    for LIB_DIR in "${FOAM_USER_LIBBIN:-}" "${FOAM_LIBBIN:-}"
    do
        if [[ -n ${LIB_DIR} ]]
        then
            export DYLD_LIBRARY_PATH="${LIB_DIR}${DYLD_LIBRARY_PATH:+:${DYLD_LIBRARY_PATH}}"
        fi
    done
    unset LIB_DIR
    ;;
esac

# Command used for GNU sed specific operations, e.g. in-place editing with
# "-i" and no backup suffix. It is resolved lazily by
# solids4Foam::requireGnuSed, but initialised here so that referencing it can
# never fail under "set -u".
SOLIDS4FOAM_SED="${SOLIDS4FOAM_SED:-}"
export SOLIDS4FOAM_SED

# Scotch 7 maps the graph with one thread per core by default, which does not
# give a repeatable decomposition: the processor of each cell, and hence the
# parallel results, can change from run to run. Use one thread unless
# SCOTCH_PTHREAD_NUMBER is already set.
export SCOTCH_PTHREAD_NUMBER="${SCOTCH_PTHREAD_NUMBER:-1}"

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# exportSourceRoot
#     Exports SOLIDS4FOAM_ROOT, the root of the solids4foam source tree, for a
#     case outside of a source tree: the Make/options of the libraries inside
#     tutorial cases need it to build. Nothing is changed if SOLIDS4FOAM_ROOT is
#     already set, or if the current directory is inside a source tree, where
#     the Make/options find the root of that tree. applications/scripts/Allwmake
#     writes the root in the installed copy of this script. It runs when this
#     script is sourced, e.g. by an Allrun. An interactive shell is left as it
#     is, so that the variable does not affect later builds in that shell.
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::exportSourceRoot()
{
    if [[ -n "${SOLIDS4FOAM_ROOT:-}" || $- == *i* ]]
    then
        return 0
    fi

    local ROOT=@SOLIDS4FOAM_ROOT@
    local DIR="${PWD}"

    while [[ -n "${DIR}" ]]
    do
        if [[ -f "${DIR}/etc/wmake-options" \
           && -d "${DIR}/src/solids4FoamModels" ]]
        then
            return 0
        fi
        DIR="${DIR%/*}"
    done

    if [[ -f "${ROOT}/etc/wmake-options" ]]
    then
        export SOLIDS4FOAM_ROOT="${ROOT}"
    fi

    return 0
}

solids4Foam::exportSourceRoot

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# Case format
#
#     Tutorial cases are stored in the OpenFOAM.com (ESI) format. At run time,
#     solids4Foam::convertCaseFormat converts a case to the format required by
#     the loaded OpenFOAM flavour; solids4Foam::restoreCaseFormat converts it
#     back to the stored format.
#
#     Files that cannot be converted with a text substitution are stored twice,
#     with the unsuffixed name always holding the OpenFOAM.com version, e.g.
#     system/functions and system/functions.foamextend. During conversion the
#     unsuffixed file is backed up with a .openfoam suffix and the flavour
#     specific file is copied into its place; restoring moves the backup back.
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# foamFlavour
#     Echoes the loaded OpenFOAM flavour: foamextend, com or org
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::foamFlavour()
{
    if [[ ${WM_PROJECT} == "foam" ]]
    then
        echo "foamextend"
    elif [[ ${WM_PROJECT_VERSION} == *"v"* ]]
    then
        echo "com"
    else
        echo "org"
    fi
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# createPatchOptions
#     Echoes the option that makes createPatch change the mesh only, for use as
#     createPatch $(solids4Foam::createPatchOptions) -overwrite
#     From OpenFOAM.com v2612, createPatch also reads and writes the fields in
#     the time directory. It then fails if they have no entries for the patches
#     it is about to remove. In the other variants, it does not change them, and
#     it does not have the option.
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::createPatchOptions()
{
    if [[ $(solids4Foam::foamFlavour) == "com" && ${FOAM_API:-0} -ge 2612 ]]
    then
        echo "-no-fields"
    fi
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# blockMeshDictDir
#     Echoes the directory blockMesh reads blockMeshDict from, for the loaded
#     OpenFOAM flavour. Intended for cases that generate their blockMeshDict,
#     e.g. with m4.
# Arguments:
#     1: optional region name
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::blockMeshDictDir()
{
    local REGION="${1:-}"

    if [[ $(solids4Foam::foamFlavour) == "foamextend" ]]
    then
        if [[ -n ${REGION} ]]
        then
            echo "constant/${REGION}/polyMesh"
        else
            echo "constant/polyMesh"
        fi
    else
        if [[ -n ${REGION} ]]
        then
            echo "system/${REGION}"
        else
            echo "system"
        fi
    fi
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# requireGnuSed
#     Resolves the GNU sed command once and stores it in SOLIDS4FOAM_SED, which
#     every function requiring GNU sed then uses.
#
#     GNU sed exposed as "sed" is preferred, as is the case on Linux and on
#     macOS when the Homebrew gnubin directory is first in the PATH; otherwise
#     the Homebrew "gsed" command is used. Exits with a clear message if neither
#     provides GNU sed.
#
#     The resolution is cached, so the function is cheap to call at the start of
#     every function that needs GNU sed.
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::requireGnuSed()
{
    # Return immediately if GNU sed has already been resolved
    if [[ -n "${SOLIDS4FOAM_SED:-}" ]]
    then
        return 0
    fi

    local CANDIDATE

    for CANDIDATE in sed gsed
    do
        if command -v "${CANDIDATE}" > /dev/null 2>&1 &&
            "${CANDIDATE}" --version 2>/dev/null | grep -q "GNU sed"
        then
            SOLIDS4FOAM_SED="${CANDIDATE}"
            export SOLIDS4FOAM_SED
            echo "GNU sed detected: using '${SOLIDS4FOAM_SED}'"
            return 0
        fi
    done

    echo "Error: This script requires GNU sed, which was not found as 'sed'"
    echo "or 'gsed'. On macOS, install it with 'brew install gnu-sed' and"
    echo "either use the resulting 'gsed' command or place the GNU versions"
    echo "first in the PATH, e.g. by adding"
    echo "    export PATH=\"\$(brew --prefix gnu-sed)/libexec/gnubin:\$PATH\""
    echo "to your shell profile."
    exit 1
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# fieldDirs
#     Echoes the initial field directories present in a case, e.g. 0 and 0.orig
# Arguments:
#     1: CASE_DIR
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::fieldDirs()
{
    local CASE_DIR="$1"
    local DIR

    for DIR in "${CASE_DIR}"/0 "${CASE_DIR}"/0.orig "${CASE_DIR}"/0.org
    do
        if [[ -d ${DIR} ]]
        then
            echo "${DIR}"
        fi
    done
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# convertCaseFormat
#     Converts a case from the stored OpenFOAM.com format to the format required
#     by the loaded OpenFOAM flavour. No changes are applied when OpenFOAM.com
#     is loaded.
# Arguments:
#     1: CASE_DIR
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::convertCaseFormat()
{
    echo "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
    echo "| solids4Foam::convertCaseFormat start                                |"
    echo "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
    echo

    # Check number of input parameters is correct
    if [[ $# -ne 1 ]]
    then
        solids4Foam::err "convertCaseFormat: incorrect number of parameters"
    fi

    # Give sensible names to the argument
    local CASE_DIR="$1"

    case "$(solids4Foam::foamFlavour)" in
    com)
        echo "OpenFOAM.com loaded: cases are stored in this format"
        echo "No changes made"; echo
        ;;
    org)
        solids4Foam::requireGnuSed
        solids4Foam::applyOpenFOAMOrgTweaks "${CASE_DIR}"
        ;;
    foamextend)
        solids4Foam::requireGnuSed
        solids4Foam::applyFoamExtendTweaks "${CASE_DIR}"
        ;;
    esac

    echo
    echo "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
    echo "| solids4Foam::convertCaseFormat end                                  |"
    echo "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
    echo
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# restoreCaseFormat
#     Restores a case to the stored OpenFOAM.com format, regardless of which
#     OpenFOAM flavour is loaded. The operation is idempotent.
# Arguments:
#     1: CASE_DIR
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::restoreCaseFormat()
{
    echo "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
    echo "| solids4Foam::restoreCaseFormat start                                |"
    echo "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
    echo

    # Check number of input parameters is correct
    if [[ $# -ne 1 ]]
    then
        solids4Foam::err "restoreCaseFormat: incorrect number of parameters"
    fi

    # Give sensible names to the argument
    local CASE_DIR="$1"

    solids4Foam::requireGnuSed

    solids4Foam::undoFoamExtendTweaks "${CASE_DIR}"
    solids4Foam::undoOpenFOAMOrgTweaks "${CASE_DIR}"

    echo
    echo "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
    echo "| solids4Foam::restoreCaseFormat end                                  |"
    echo "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
    echo
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# convertCaseFormatFoamExtend
#     Deprecated: retained so that existing user case scripts keep working.
#     Use solids4Foam::restoreCaseFormat instead.
# Arguments:
#     1: CASE_DIR
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::convertCaseFormatFoamExtend()
{
    echo "Note: solids4Foam::convertCaseFormatFoamExtend is deprecated as cases"
    echo "      are now stored in the OpenFOAM.com format; please use"
    echo "      solids4Foam::restoreCaseFormat instead"
    echo

    solids4Foam::restoreCaseFormat "$@"
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# applyFoamExtendTweaks
#     Converts a case from the stored OpenFOAM.com format to the foam extend
#     format
# Arguments:
#     1: CASE_DIR
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::applyFoamExtendTweaks()
{
    local CASE_DIR="$1"
    local FILE
    local DIR

    # Ensure GNU sed is available and resolved into SOLIDS4FOAM_SED
    solids4Foam::requireGnuSed

    # 1. symmetry in OpenFOAM becomes symmetryPlane in foam extend
    #    Patches are given as "symmetry;" in field files, boundary files and
    #    createPatchDict, and as "symmetry <patchName>" in blockMeshDict

    while IFS= read -r -d '' FILE
    do
        if grep -qE "symmetry;|^[[:space:]]*symmetry[[:space:]]" "${FILE}"
        then
            echo "Changing symmetry to symmetryPlane in ${FILE}"
            "${SOLIDS4FOAM_SED}" -i 's|symmetry;|symmetryPlane;|g' "${FILE}"
            "${SOLIDS4FOAM_SED}" -i -E 's|^([[:space:]]*)symmetry([[:space:]]+)|\1symmetryPlane\2|' \
                "${FILE}"
        fi
    done < <(find "${CASE_DIR}" \( -name 'blockMeshDict*' -o -name boundary \
        -o -name createPatchDict \) -print0)

    while IFS= read -r DIR
    do
        while IFS= read -r -d '' FILE
        do
            if grep -q "symmetry;" "${FILE}"
            then
                echo "Changing symmetry to symmetryPlane in ${FILE}"
                "${SOLIDS4FOAM_SED}" -i 's|symmetry;|symmetryPlane;|g' "${FILE}"
            fi
        done < <(find "${DIR}" -type f -print0)
    done < <(solids4Foam::fieldDirs "${CASE_DIR}")

    # 2. foam extend reads the blockMeshDict from constant/polyMesh
    for DIR in "" solid fluid
    do
        if [[ -z ${DIR} ]]
        then
            local SRC="${CASE_DIR}/system/blockMeshDict"
            local DST="${CASE_DIR}/constant/polyMesh"
        else
            local SRC="${CASE_DIR}/system/${DIR}/blockMeshDict"
            local DST="${CASE_DIR}/constant/${DIR}/polyMesh"
        fi

        # Note: -f is false for a dangling symlink, so -L is also checked, as
        # a case may link its blockMeshDict to a variant file
        if [[ -f ${SRC} || -L ${SRC} ]]
        then
            echo "Moving ${SRC} to ${DST}"
            mkdir -p "${DST}"
            \mv "${SRC}" "${DST}"
        fi
    done

    # 2b. Use the foam extend functions file, if present
    if [[ -f "${CASE_DIR}"/system/functions.foamextend ]]
    then
        echo "Replacing system/functions with system/functions.foamextend"
        \cp "${CASE_DIR}"/system/functions \
            "${CASE_DIR}"/system/functions.openfoam
        \cp -f "${CASE_DIR}"/system/functions.foamextend \
            "${CASE_DIR}"/system/functions
    fi

    # 3. Rename turbulence model
    if [[ -n $(find "${CASE_DIR}" -name turbulenceProperties) ]]
    then
        echo "Changing RAS to RASModel in turbulenceProperties"
        find "${CASE_DIR}" -name turbulenceProperties \
            -exec "${SOLIDS4FOAM_SED}" -i "s/RAS;/RASModel;/g" {} +
    fi

    # 4. Use the foam extend boundaryData, if present
    if [[ -d "${CASE_DIR}"/constant/boundaryData.foamextend ]]
    then
        echo "Moving constant/boundaryData to constant/boundaryData.openfoam"
        \mv "${CASE_DIR}"/constant/boundaryData \
            "${CASE_DIR}"/constant/boundaryData.openfoam

        echo "Moving constant/boundaryData.foamextend to constant/boundaryData"
        \mv "${CASE_DIR}"/constant/boundaryData.foamextend \
            "${CASE_DIR}"/constant/boundaryData
    fi

    # 6. foam extend uses timeVaryingUniformFixedValue instead of
    #    uniformFixedValue
    if [[ -n $(find "${CASE_DIR}" -name p) ]]
    then
        echo "Changing uniformFixedValue to timeVaryingUniformFixedValue in p"
        # --follow-symlinks edits the target of a linked p, such as a case's
        # p -> p.<variant>, instead of replacing the link with a copy
        find "${CASE_DIR}" -name p \
            -exec "${SOLIDS4FOAM_SED}" --follow-symlinks -i "s|^\([[:space:]]*\)type\(.*\)uniformFixedValue;|\1//type\2uniformFixedValue;|g" {} +
        find "${CASE_DIR}" -name p \
            -exec "${SOLIDS4FOAM_SED}" --follow-symlinks -i "s|^\([[:space:]]*\)//type\(.*\)timeVaryingUniformFixedValue;|\1type\2timeVaryingUniformFixedValue;|g" {} +
    fi

    # 7. Use the foam extend changeDictionaryDict, if present
    if [[ -f "${CASE_DIR}/system/changeDictionaryDict.foamextend" ]]
    then
        echo "Moving system/changeDictionaryDict to system/changeDictionaryDict.openfoam"
        \mv "${CASE_DIR}/system/changeDictionaryDict" \
            "${CASE_DIR}/system/changeDictionaryDict.openfoam"
        echo "Moving system/changeDictionaryDict.foamextend to system/changeDictionaryDict"
        \mv "${CASE_DIR}/system/changeDictionaryDict.foamextend" \
            "${CASE_DIR}/system/changeDictionaryDict"
    fi

    # 8. Use the foam extend createPatchDict, if present
    if [[ -f "${CASE_DIR}/system/createPatchDict.foamextend" ]]
    then
        echo "Moving system/createPatchDict to system/createPatchDict.openfoam"
        \mv "${CASE_DIR}/system/createPatchDict" \
            "${CASE_DIR}/system/createPatchDict.openfoam"
        echo "Moving system/createPatchDict.foamextend to system/createPatchDict"
        \mv "${CASE_DIR}/system/createPatchDict.foamextend" \
            "${CASE_DIR}/system/createPatchDict"
    fi

    # 9. foam extend writes forces.dat rather than force.dat
    solids4Foam::useForcesDat "${CASE_DIR}"

    # 10. foam extend samples to postProcessing/sets
    # 11. foam extend writes surfaces to postProcessing/surfaces
    for FILE in $(find "${CASE_DIR}" -name plot.gnuplot)
    do
        echo "Updating ${FILE}"
        "${SOLIDS4FOAM_SED}" -i "s@postProcessing/sample/@postProcessing/sets/@g" "${FILE}"
        "${SOLIDS4FOAM_SED}" -i "s@postProcessing/sample.surfaces/@postProcessing/surfaces/@g" "${FILE}"
    done

    # 12. foam extend uses basePoint and normalVector in mirrorMeshDict
    for FILE in "${CASE_DIR}"/system/mirrorMeshDict \
        "${CASE_DIR}"/system/solid/mirrorMeshDict
    do
        if [[ -f ${FILE} ]]
        then
            echo "foam extend specific: replacing 'point' and 'normal' with"
            echo "'basePoint' and 'normalVector' in ${FILE}"
            "${SOLIDS4FOAM_SED}" -i -E 's/^([[:space:]]*)point([[:space:]])/\1basePoint\2/g' "${FILE}"
            "${SOLIDS4FOAM_SED}" -i -E 's/^([[:space:]]*)normal([[:space:]])/\1normalVector\2/g' "${FILE}"
        fi
    done

    # 13. pointCellsLeastSquares does not exist in foam extend: a user case that
    #     still uses it runs with leastSquaresS4f, the same scheme as on
    #     OpenFOAM. This is not reversed by undoFoamExtendTweaks, as the
    #     tutorials use leastSquaresS4f on every version
    for FILE in "${CASE_DIR}"/system/fvSchemes* \
        "${CASE_DIR}"/system/solid/fvSchemes*
    do
        if [[ -f ${FILE} ]] && grep -q "pointCellsLeastSquares" "${FILE}"
        then
            echo "foam extend specific: replacing 'pointCellsLeastSquares' with"
            echo "'leastSquaresS4f' in ${FILE}"
            "${SOLIDS4FOAM_SED}" -i "s/ pointCellsLeastSquares;/ leastSquaresS4f;/g" \
                "${FILE}"
        fi
    done
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# undoFoamExtendTweaks
#     Reverses applyFoamExtendTweaks, i.e. converts a case to the stored
#     OpenFOAM.com format. The operation is idempotent and is applied regardless
#     of which OpenFOAM flavour is loaded.
# Arguments:
#     1: CASE_DIR
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::undoFoamExtendTweaks()
{
    local CASE_DIR="$1"
    local FILE
    local DIR

    # Ensure GNU sed is available and resolved into SOLIDS4FOAM_SED
    solids4Foam::requireGnuSed

    # 1. symmetryPlane in foam extend becomes symmetry in OpenFOAM
    while IFS= read -r -d '' FILE
    do
        if grep -q "symmetryPlane" "${FILE}"
        then
            echo "Changing symmetryPlane to symmetry in ${FILE}"
            "${SOLIDS4FOAM_SED}" -i 's|symmetryPlane|symmetry|g' "${FILE}"
        fi
    done < <(find "${CASE_DIR}" \( -name 'blockMeshDict*' -o -name boundary \
        -o -name createPatchDict \) -print0)

    while IFS= read -r DIR
    do
        while IFS= read -r -d '' FILE
        do
            if grep -q "symmetryPlane;" "${FILE}"
            then
                echo "Changing symmetryPlane to symmetry in ${FILE}"
                "${SOLIDS4FOAM_SED}" -i 's|symmetryPlane;|symmetry;|g' "${FILE}"
            fi
        done < <(find "${DIR}" -type f -print0)
    done < <(solids4Foam::fieldDirs "${CASE_DIR}")

    # 2. OpenFOAM reads the blockMeshDict from system
    for DIR in "" solid fluid
    do
        if [[ -z ${DIR} ]]
        then
            local SRC="${CASE_DIR}/constant/polyMesh/blockMeshDict"
            local DST="${CASE_DIR}/system"
        else
            local SRC="${CASE_DIR}/constant/${DIR}/polyMesh/blockMeshDict"
            local DST="${CASE_DIR}/system/${DIR}"
        fi

        # Note: -f is false for a dangling symlink, so -L is also checked, as
        # a case may link its blockMeshDict to a variant file
        if [[ -f ${SRC} || -L ${SRC} ]]
        then
            mkdir -p "${DST}"

            if [[ -f "${DST}/blockMeshDict" || -L "${DST}/blockMeshDict" ]]
            then
                echo "Removing generated ${SRC}; ${DST}/blockMeshDict exists"
                \rm "${SRC}"
            else
                echo "Moving ${SRC} to ${DST}"
                \mv "${SRC}" "${DST}"
            fi

            # Remove the polyMesh directory if the conversion created it
            rmdir "$(dirname "${SRC}")" 2>/dev/null || true
        fi
    done

    # 2b. Restore the OpenFOAM functions file, if it was replaced
    if [[ -f "${CASE_DIR}"/system/functions.openfoam ]]
    then
        echo "Restoring system/functions from system/functions.openfoam"
        \mv -f "${CASE_DIR}"/system/functions.openfoam \
            "${CASE_DIR}"/system/functions
    fi

    # 3. Rename turbulence model
    if [[ -n $(find "${CASE_DIR}" -name turbulenceProperties) ]]
    then
        echo "Changing RASModel to RAS in turbulenceProperties"
        find "${CASE_DIR}" -name turbulenceProperties \
            -exec "${SOLIDS4FOAM_SED}" -i "s/RASModel;/RAS;/g" {} +
    fi

    # 4. Restore the OpenFOAM boundaryData, if it was replaced
    if [[ -d "${CASE_DIR}"/constant/boundaryData.openfoam ]]
    then
        echo "Moving constant/boundaryData to constant/boundaryData.foamextend"
        \rm -rf "${CASE_DIR}"/constant/boundaryData.foamextend
        \mv "${CASE_DIR}"/constant/boundaryData \
            "${CASE_DIR}"/constant/boundaryData.foamextend

        echo "Moving constant/boundaryData.openfoam to constant/boundaryData"
        \mv "${CASE_DIR}"/constant/boundaryData.openfoam \
            "${CASE_DIR}"/constant/boundaryData
    fi

    # 6. OpenFOAM uses uniformFixedValue instead of timeVaryingUniformFixedValue
    if [[ -n $(find "${CASE_DIR}" -name p) ]]
    then
        echo "Changing timeVaryingUniformFixedValue to uniformFixedValue in p"
        find "${CASE_DIR}" -name p \
            -exec "${SOLIDS4FOAM_SED}" --follow-symlinks -i "s|^\([[:space:]]*\)//type\(.*\)uniformFixedValue;|\1type\2uniformFixedValue;|g" {} +
        find "${CASE_DIR}" -name p \
            -exec "${SOLIDS4FOAM_SED}" --follow-symlinks -i "s|^\([[:space:]]*\)type\(.*\)timeVaryingUniformFixedValue;|\1//type\2timeVaryingUniformFixedValue;|g" {} +
    fi

    # 7. Restore the OpenFOAM changeDictionaryDict, if it was replaced
    if [[ -f "${CASE_DIR}/system/changeDictionaryDict.openfoam" ]]
    then
        echo "Moving system/changeDictionaryDict to system/changeDictionaryDict.foamextend"
        \mv "${CASE_DIR}/system/changeDictionaryDict" \
            "${CASE_DIR}/system/changeDictionaryDict.foamextend"
        echo "Moving system/changeDictionaryDict.openfoam to system/changeDictionaryDict"
        \mv "${CASE_DIR}/system/changeDictionaryDict.openfoam" \
            "${CASE_DIR}/system/changeDictionaryDict"
    fi

    # 8. Restore the OpenFOAM createPatchDict, if it was replaced
    if [[ -f "${CASE_DIR}/system/createPatchDict.openfoam" ]]
    then
        echo "Moving system/createPatchDict to system/createPatchDict.foamextend"
        \mv "${CASE_DIR}/system/createPatchDict" \
            "${CASE_DIR}/system/createPatchDict.foamextend"
        echo "Moving system/createPatchDict.openfoam to system/createPatchDict"
        \mv "${CASE_DIR}/system/createPatchDict.openfoam" \
            "${CASE_DIR}/system/createPatchDict"
    fi

    # 9. OpenFOAM.com writes force.dat rather than forces.dat
    solids4Foam::useForceDat "${CASE_DIR}"

    # 10. OpenFOAM samples to postProcessing/sample
    # 11. OpenFOAM writes surfaces to postProcessing/sample.surfaces
    for FILE in $(find "${CASE_DIR}" -name plot.gnuplot)
    do
        echo "Updating ${FILE}"
        "${SOLIDS4FOAM_SED}" -i "s@postProcessing/sets/@postProcessing/sample/@g" "${FILE}"
        "${SOLIDS4FOAM_SED}" -i "s@postProcessing/surfaces/@postProcessing/sample.surfaces/@g" "${FILE}"
    done

    # 12. OpenFOAM uses point and normal in mirrorMeshDict
    for FILE in "${CASE_DIR}"/system/mirrorMeshDict \
        "${CASE_DIR}"/system/solid/mirrorMeshDict
    do
        if [[ -f ${FILE} ]]
        then
            echo "OpenFOAM specific: replacing 'basePoint' and 'normalVector'"
            echo "with 'point' and 'normal' in ${FILE}"
            "${SOLIDS4FOAM_SED}" -i -E 's/\bbasePoint\b/point/g' "${FILE}"
            "${SOLIDS4FOAM_SED}" -i -E 's/\bnormalVector\b/normal/g' "${FILE}"
        fi
    done
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# applyOpenFOAMOrgTweaks
#     Converts a case from the stored OpenFOAM.com format to the OpenFOAM.org
#     format
# Arguments:
#     1: CASE_DIR
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::applyOpenFOAMOrgTweaks()
{
    local CASE_DIR="$1"

    # Ensure GNU sed is available and resolved into SOLIDS4FOAM_SED
    solids4Foam::requireGnuSed

    # 5. OpenFOAM.org renamed the uniform and face sampledSet types
    if [[ -f "${CASE_DIR}"/system/sample ]]
    then
        echo "OpenFOAM.org specific: replacing 'uniform' with 'lineUniform' in"
        echo "system/sample"
        "${SOLIDS4FOAM_SED}" -i "s/type.*uniform;/type lineUniform;/g" "${CASE_DIR}"/system/sample

        echo "OpenFOAM.org specific: replacing 'face' with 'lineFace' in"
        echo "system/sample"
        "${SOLIDS4FOAM_SED}" -i "s/type.*face;/type lineFace;/g" "${CASE_DIR}"/system/sample
    fi

    # 9. OpenFOAM.org writes forces.dat rather than force.dat
    solids4Foam::useForcesDat "${CASE_DIR}"

    # 13. OpenFOAM.org reads the PIMPLE outer-corrector convergence controls
    #     from outerCorrectorResidualControl: its residualControl, with a
    #     single tolerance per field, is the criterion for ending the run.
    #     Only a residualControl with the OpenFOAM.com sub-dictionaries
    #     (tolerance and relTol) is renamed, so a case may still give the
    #     OpenFOAM.org form. Symlinked fvSolution files are edited in place
    #     so the links are kept
    local FILE
    for FILE in "${CASE_DIR}"/system/fvSolution "${CASE_DIR}"/system/*/fvSolution
    do
        if [[ -f ${FILE} ]] \
        && awk '
            /^PIMPLE/ { inPimple = 1; next }
            inPimple && /^}/ { inPimple = 0 }
            inPimple && /^[[:space:]]*residualControl([[:space:]]|$)/ \
            {
                inControl = 1; depth = 0; next
            }
            inControl \
            {
                nOpen = gsub(/\{/, "{"); nClose = gsub(/\}/, "}")
                if (depth == 1 && nOpen > 0) { found = 1 }
                depth += nOpen - nClose
                if (depth <= 0 && nClose > 0) { inControl = 0 }
            }
            END { exit !found }
        ' "${FILE}"
        then
            echo "OpenFOAM.org specific: replacing 'residualControl' with"
            echo "'outerCorrectorResidualControl' in the PIMPLE dictionary of"
            echo "${FILE}"
            "${SOLIDS4FOAM_SED}" -i --follow-symlinks -E \
                '/^PIMPLE\b/,/^}/ s/^([[:space:]]*)residualControl\b/\1outerCorrectorResidualControl/' \
                "${FILE}"
        fi
    done
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# undoOpenFOAMOrgTweaks
#     Reverses applyOpenFOAMOrgTweaks. The operation is idempotent and is
#     applied regardless of which OpenFOAM flavour is loaded.
# Arguments:
#     1: CASE_DIR
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::undoOpenFOAMOrgTweaks()
{
    local CASE_DIR="$1"

    # Ensure GNU sed is available and resolved into SOLIDS4FOAM_SED
    solids4Foam::requireGnuSed

    # 5. OpenFOAM.org renamed the uniform and face sampledSet types
    if [[ -f "${CASE_DIR}"/system/sample ]]
    then
        echo "Replacing 'lineUniform' with 'uniform' in system/sample"
        "${SOLIDS4FOAM_SED}" -i "s/type.*lineUniform;/type uniform;/g" "${CASE_DIR}"/system/sample

        echo "Replacing 'lineFace' with 'face' in system/sample"
        "${SOLIDS4FOAM_SED}" -i "s/type.*lineFace;/type face;/g" "${CASE_DIR}"/system/sample
    fi

    # 9. OpenFOAM.com writes force.dat rather than forces.dat
    solids4Foam::useForceDat "${CASE_DIR}"

    # 13. OpenFOAM.com reads the PIMPLE outer-corrector convergence controls
    #     from residualControl
    local FILE
    for FILE in "${CASE_DIR}"/system/fvSolution "${CASE_DIR}"/system/*/fvSolution
    do
        if [[ -f ${FILE} ]] \
        && grep -qE '^[[:space:]]*outerCorrectorResidualControl\b' "${FILE}"
        then
            echo "Replacing 'outerCorrectorResidualControl' with"
            echo "'residualControl' in ${FILE}"
            "${SOLIDS4FOAM_SED}" -i --follow-symlinks -E \
                's/^([[:space:]]*)outerCorrectorResidualControl\b/\1residualControl/' \
                "${FILE}"
        fi
    done
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# useForcesDat, useForceDat
#     Set the forces functionObject output expected by the gnuplot scripts.
#
#     OpenFOAM.com writes force.dat, with the total force in columns 2 to 4,
#     followed by the pressure and viscous contributions, so the total force is
#     plotted directly as ($2) and ($3).
#
#     foam extend and OpenFOAM.org write forces.dat, with only the pressure and
#     viscous contributions, followed by the moments, so the total force is
#     plotted as their sum, ($2+$5) and ($3+$6).
# Arguments:
#     1: CASE_DIR
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::useForcesDat()
{
    local CASE_DIR="$1"
    local FILE

    # Ensure GNU sed is available and resolved into SOLIDS4FOAM_SED
    solids4Foam::requireGnuSed

    # Convert the OpenFOAM.com filename and total-force columns to the
    # foam-extend/OpenFOAM.org filename and pressure-plus-viscous columns
    for FILE in $(find "${CASE_DIR}" -name force.gnuplot)
    do
        echo "Changing force.dat to forces.dat in ${FILE}"
        "${SOLIDS4FOAM_SED}" -i "s|force\.dat|forces.dat|g" "${FILE}"

        echo "Summing the pressure and viscous forces in ${FILE}"
        "${SOLIDS4FOAM_SED}" -i 's|(\$2)|($2+$5)|g' "${FILE}"
        "${SOLIDS4FOAM_SED}" -i 's|(\$3)|($3+$6)|g' "${FILE}"
    done
}

function solids4Foam::useForceDat()
{
    local CASE_DIR="$1"
    local FILE

    # Ensure GNU sed is available and resolved into SOLIDS4FOAM_SED
    solids4Foam::requireGnuSed

    # Reverse useForcesDat: restore the OpenFOAM.com filename and total-force
    # columns from the foam-extend/OpenFOAM.org form
    for FILE in $(find "${CASE_DIR}" -name force.gnuplot)
    do
        echo "Changing forces.dat to force.dat in ${FILE}"
        "${SOLIDS4FOAM_SED}" -i "s|forces\.dat|force.dat|g" "${FILE}"

        echo "Using the total force in ${FILE}"
        "${SOLIDS4FOAM_SED}" -i 's|(\$2+\$5)|($2)|g' "${FILE}"
        "${SOLIDS4FOAM_SED}" -i 's|(\$3+\$6)|($3)|g' "${FILE}"
    done
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# selectCaseVariant
#     Selects a variant of a case, e.g. a monolithic FSI setup stored alongside
#     the default partitioned setup. Every file named <file>.<VARIANT> in the
#     initial field, constant and system directories is linked to <file>. A
#     <file> or link that is replaced is kept as <file>.default, and the links
#     made are recorded so that restoreCaseVariant can undo them.
# Arguments:
#     1: CASE_DIR
#     2: VARIANT
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::selectCaseVariant()
{
    # Check number of input parameters is correct
    if [[ $# -ne 2 ]]
    then
        solids4Foam::err "selectCaseVariant: incorrect number of parameters"
    fi

    local CASE_DIR="$1"
    local VARIANT="$2"
    local RECORD="${CASE_DIR}/.solids4FoamCaseVariant"
    local FILE
    local BASE
    local DIR
    local KEPT

    # Start from the stored case
    solids4Foam::restoreCaseVariant "${CASE_DIR}"

    while IFS= read -r DIR
    do
        while IFS= read -r -d '' FILE
        do
            BASE="${FILE%."${VARIANT}"}"

            # A <file>.default left by an interrupted selection holds the
            # original file, so it is never overwritten: <file> may then only
            # be missing, or a link to the variant or to <file>.default
            if [[ -e ${BASE}.default || -L ${BASE}.default ]]
            then
                if [[ -e ${BASE} || -L ${BASE} ]] \
                && [[ "$(readlink "${BASE}")" != "${FILE##*/}" ]] \
                && [[ "$(readlink "${BASE}")" != "${BASE##*/}.default" ]]
                then
                    solids4Foam::err "$(printf '%s ' \
                        "selectCaseVariant: both ${BASE} and" \
                        "${BASE}.default exist: keep the original as" \
                        "${BASE} and remove the other")"
                fi
            fi

            # Record the path relative to the case, so that the case can be
            # restored from any directory, or after it has been copied, the
            # link target, and whether an original is kept as
            # <file>.default. It is recorded before the case is changed, so
            # that restoreCaseVariant can undo an interrupted selection
            KEPT=0
            if [[ -e ${BASE}.default || -L ${BASE}.default \
               || -e ${BASE} || -L ${BASE} ]]
            then
                KEPT=1
            fi
            printf '%s\t%s\t%s\n' \
                "${BASE#"${CASE_DIR}"/}" "${FILE##*/}" "${KEPT}" \
                >> "${RECORD}"

            # Keep the file or link being replaced
            if [[ -e ${BASE}.default || -L ${BASE}.default ]]
            then
                rm -f "${BASE}"
            elif [[ -e ${BASE} || -L ${BASE} ]]
            then
                \mv "${BASE}" "${BASE}.default"
            fi

            echo "Using ${FILE##*/} for ${BASE#"${CASE_DIR}"/}"
            ln -nsf "${FILE##*/}" "${BASE}"
        done < <(find "${DIR}" -name "*.${VARIANT}" -print0)
    done < <(
        solids4Foam::fieldDirs "${CASE_DIR}"
        echo "${CASE_DIR}/constant"
        echo "${CASE_DIR}/system"
    )
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# restoreCaseVariant
#     Undoes selectCaseVariant: removes the links it made and restores the
#     files it replaced. The operation is idempotent.
# Arguments:
#     1: CASE_DIR
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::restoreCaseVariant()
{
    # Check number of input parameters is correct
    if [[ $# -ne 1 ]]
    then
        solids4Foam::err "restoreCaseVariant: incorrect number of parameters"
    fi

    local CASE_DIR="$1"
    local RECORD="${CASE_DIR}/.solids4FoamCaseVariant"
    local BASE
    local TARGET
    local KEPT
    local LINK

    if [[ ! -f ${RECORD} ]]
    then
        return 0
    fi

    while IFS=$'\t' read -r BASE TARGET KEPT
    do
        BASE="${CASE_DIR}/${BASE}"

        # An original that is not kept as <file>.default is in place: the
        # selection was interrupted before it was moved, or an interrupted
        # restoration has already put it back
        if [[ ${KEPT} == 1 && ! -e ${BASE}.default && ! -L ${BASE}.default ]]
        then
            continue
        fi

        # Remove the link made by selectCaseVariant, or a link to the kept
        # original
        if [[ -L ${BASE} ]]
        then
            LINK="$(readlink "${BASE}")"

            if [[ -z ${TARGET} || ${LINK} == "${TARGET}" \
               || ${LINK} == "${BASE##*/}.default" ]]
            then
                rm -f "${BASE}"
            fi
        fi

        # Never overwrite a file: it is not a link made by selectCaseVariant
        if [[ -e "${BASE}.default" || -L "${BASE}.default" ]]
        then
            if [[ -e ${BASE} || -L ${BASE} ]]
            then
                solids4Foam::err "$(printf '%s ' \
                    "restoreCaseVariant: both ${BASE} and" \
                    "${BASE}.default exist: keep the original as" \
                    "${BASE} and remove the other")"
            fi

            \mv "${BASE}.default" "${BASE}"
        fi
    done < "${RECORD}"

    rm -f "${RECORD}"
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# restoreCaseVariantInCopy
#     Restores the stored case in a copy of a case in which a variant may be
#     selected. A copy made with "<case>"/* misses the hidden record of the
#     variant, so the copy would hold the variant links and the kept
#     <file>.default originals with nothing to undo them. The record is copied,
#     if there is one, and the variant is undone in the copy, before a script
#     edits the copy's dictionaries: editing a variant link in place would
#     replace it with a regular file that restoreCaseVariant refuses to
#     overwrite.
# Arguments:
#     1: SOURCE_CASE_DIR
#     2: TARGET_CASE_DIR
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::restoreCaseVariantInCopy()
{
    # Check number of input parameters is correct
    if [[ $# -ne 2 ]]
    then
        solids4Foam::err \
            "restoreCaseVariantInCopy: incorrect number of parameters"
    fi

    if [[ -f "$1/.solids4FoamCaseVariant" ]]
    then
        \cp -a "$1/.solids4FoamCaseVariant" "$2/"
        solids4Foam::restoreCaseVariant "$2"
    fi
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# Print error message to stderr
# Arguments:
#     1. error message
#     2. optional: log file that will be copied to errorCommandLog.txt
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::err()
{
    echo; echo "ERROR: see error.txt"

    # Error message
    errMsg="[$(date +'%Y-%m-%dT%H:%M:%S%z')]: $*"

    # Print to stderr
    echo "${errMsg}" >&2

    # Print error to error.txt file
    echo "${errMsg}" > error.txt

    # Copy log file to errorCommandLog.txt file
    if [[ $# -gt 1 ]]
    then
        \cp -f "${2}" errorCommandLog.txt
        echo "       see errorCommandLog.txt"
    fi

    echo

    # Stop with error
    exit 1
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# caseOnlyRunsWithFoamExtend
#     Exit if OpenFOAM version is not foam-extend
# Arguments:
#     None
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::caseOnlyRunsWithFoamExtend()
{
    if [[ $WM_PROJECT != "foam" ]]
    then
        echo; echo "This case currently only runs in foam-extend"; echo
        exit 0
    fi
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# caseOnlyRunsWithOpenFOAM
#     Exit if OpenFOAM version is foam-extend
# Arguments:
#     None
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::caseDoesNotRunWithFoamExtend()
{
    if [[ $WM_PROJECT == "foam" ]]
    then
        echo; echo "This case currently does not run with foam-extend"; echo
        exit 0
    fi
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# caseDoesNotRunWithOpenFOAMOrg
#     Exit if OpenFOAM version is OpenFOAM.org
# Arguments:
#     None
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::caseDoesNotRunWithOpenFOAMOrg()
{
    if [[ $WM_PROJECT == "OpenFOAM" ]]
    then
        if [[ $WM_PROJECT_VERSION != v* ]]
        then
            echo; echo "This case currently does not run with OpenFOAM.org"; echo
            exit 0
        fi
    fi
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# requirePetscOrExitSilently
#     Exit cleanly (exit 0) if PETSc is not available, i.e. PETSC_DIR is unset.
#     Used by tutorials whose (selected) solution approach requires PETSc. This
#     function is intentionally unaware of case-specific approach names: the
#     caller decides whether the current approach needs PETSc before calling it.
# Arguments:
#     None
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::requirePetscOrExitSilently()
{
    if [[ -z "${PETSC_DIR:-}" ]]
    then
        echo
        echo "Skipping this case as PETSc is not installed"
        echo "If you would like to run this case, solids4foam should be rebuilt with PETSc"
        echo "(set the PETSC_DIR variable and rebuild solids4foam)"
        echo
        exit 0
    fi
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# petscHasHypre
#     Return success if PETSc is available (PETSC_DIR is set) and built with
#     hypre, which cases using the hypre (BoomerAMG) preconditioner need, and
#     failure otherwise. hypre is detected from PETSC_HAVE_HYPRE in
#     petscconf.h, under $PETSC_DIR/$PETSC_ARCH (an in-place build) or
#     $PETSC_DIR (an installed build). If petscconf.h is not found, a warning
#     is printed and hypre is assumed to be available, so that PETSc reports
#     a missing hypre itself. Regression scripts use it to skip the arms that
#     need hypre
# Arguments:
#     None
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::petscHasHypre()
{
    if [[ -z "${PETSC_DIR:-}" ]]
    then
        return 1
    fi

    local conf=""
    local dir
    for dir in "${PETSC_DIR}/${PETSC_ARCH:-}" "${PETSC_DIR}"
    do
        if [[ -f "${dir}/include/petscconf.h" ]]
        then
            conf="${dir}/include/petscconf.h"
            break
        fi
    done

    if [[ -z "${conf}" ]]
    then
        echo "Warning: petscconf.h not found under PETSC_DIR, so hypre is"
        echo "assumed to be available"
        return 0
    fi

    grep -Eq "^#define PETSC_HAVE_HYPRE 1" "${conf}"
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# requirePetscWithHypreOrExitSilently
#     Exit cleanly (exit 0) if PETSc is not available, as
#     requirePetscOrExitSilently does, or if it was built without hypre (see
#     petscHasHypre), which cases using the hypre (BoomerAMG) preconditioner
#     need
# Arguments:
#     None
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::requirePetscWithHypreOrExitSilently()
{
    solids4Foam::requirePetscOrExitSilently

    if ! solids4Foam::petscHasHypre
    then
        echo
        echo "Skipping this case as PETSc is not built with hypre"
        echo "If you would like to run this case, rebuild PETSc with hypre"
        echo "(e.g. configure it with --download-hypre)"
        echo
        exit 0
    fi
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# downloadFile
#     Download a file once, e.g. a tutorial's mesh archive from the solids4foam
#     website, and check its SHA-256 sum. A file already present with the right
#     sum is kept, so a case can also be run offline by placing the file there
#     first. Uses curl or wget, and sha256sum or shasum; exits cleanly (exit 0)
#     with the usual skip message if none of either is available, and returns
#     1 if the download fails or the sum does not match.
# Arguments:
#     1: URL
#     2: FILE, the local path
#     3: SHA256, the expected SHA-256 sum
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::downloadFile()
{
    local URL=$1
    local FILE=$2
    local SHA256=$3
    local TMP_FILE="${FILE}.$$"
    local sumCmd

    if command -v sha256sum > /dev/null 2>&1
    then
        sumCmd="sha256sum"
    elif command -v shasum > /dev/null 2>&1
    then
        sumCmd="shasum -a 256"
    else
        echo
        echo "sha256sum: command not found, which is required for this case"
        echo
        exit 0
    fi

    if [[ -f "${FILE}" ]] \
    && [[ "$(${sumCmd} "${FILE}" | cut -d' ' -f1)" == "${SHA256}" ]]
    then
        return 0
    fi

    # Download to a temporary file, as cases that run at the same time may
    # share FILE
    mkdir -p "$(dirname "${FILE}")"
    echo "Downloading ${URL}"
    if command -v curl > /dev/null 2>&1
    then
        curl -fsSL -o "${TMP_FILE}" "${URL}" || { rm -f "${TMP_FILE}"; return 1; }
    elif command -v wget > /dev/null 2>&1
    then
        wget -q -O "${TMP_FILE}" "${URL}" || { rm -f "${TMP_FILE}"; return 1; }
    else
        echo
        echo "curl: command not found, which is required for this case"
        echo
        exit 0
    fi

    if [[ "$(${sumCmd} "${TMP_FILE}" | cut -d' ' -f1)" != "${SHA256}" ]]
    then
        echo "${FILE}: SHA-256 sum does not match, download rejected"
        rm -f "${TMP_FILE}"
        return 1
    fi

    mv -f "${TMP_FILE}" "${FILE}"
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# skipReason
#     Print the first declared skip message in the output of a tutorial's
#     Allrun, i.e. why the tutorial does not run in the current environment:
#     it does not support the current OpenFOAM flavour, or a required
#     dependency (PETSc, or a command such as cartesianMesh) is unavailable.
#     Return 1 if there is none. A new message must match one of these patterns.
# Arguments:
#     1: LOG_FILE (default: the standard input)
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::skipReason()
{
    grep -m 1 -E "This case currently only runs in foam-extend|This case currently does not run with foam-extend|This case currently does not run with OpenFOAM.org|Skipping this case as it does not currently (working|run) with OpenFOAM.org|OpenFOAM-v[0-9]+ or a newer version is required|Skipping this case as PETSc is not installed|Skipping this case as PETSc is not built with hypre|command not found, which is required for this case|Gmsh is required to run this case" "${1:--}"
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# regressionCaseSkipped
#     Return success when an Allrun log contains a known case-skip message.
#     Regression scripts use this to exit cleanly when a tutorial is not
#     intended to run in the current OpenFOAM flavour, or when a required
#     dependency (PETSc, or a command such as cartesianMesh) is unavailable.
# Arguments:
#     1: LOG_FILE
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::regressionCaseSkipped()
{
    local LOG_FILE=$1

    if [[ ! -f "${LOG_FILE}" ]]
    then
        return 1
    fi

    solids4Foam::skipReason "${LOG_FILE}" > /dev/null
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# requireTestApp
#     Check that a test application a regression script runs is in PATH.
#     Returns 0 if it is. If it is not, a local build may simply not have
#     built it, so it prints SKIP and returns 1. In CI, where Allwmake always
#     builds the test applications, a missing one means the check it serves
#     would pass without running, so it prints FAIL and returns 2
# Arguments:
#     1: APPLICATION
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::requireTestApp()
{
    local APPLICATION=$1

    if command -v "${APPLICATION}" > /dev/null 2>&1
    then
        return 0
    fi

    if [[ "${CI:-}" == "true" || "${GITHUB_ACTIONS:-}" == "true" ]]
    then
        echo "FAIL: ${APPLICATION} not found in PATH, which a CI run must"
        echo "      not skip: it is built by Allwmake"
        return 2
    fi

    echo "SKIP: ${APPLICATION} not found in PATH"
    return 1
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# latestTime
#     Print the latest time directory of a case other than 0, or nothing if the
#     case has none, as foamListTimes -latestTime does. foam-extend has no
#     foamListTimes. Always succeeds, so it is safe under set -eo pipefail
# Arguments:
#     1: CASE_DIR
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::latestTime()
{
    local CASE_DIR=$1
    local dir name latest

    # As foamListTimes reads them: directories that are not hidden and whose
    # names read as numbers, negative ones included. The latest is taken
    # first and dropped if it is 0, so a case whose latest time is 0 has none
    latest=$(
        for dir in "${CASE_DIR}"/*
        do
            [[ -d "${dir}" ]] || continue
            name="${dir##*/}"
            [[ "${name}" =~ ^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?$ ]] \
                || continue
            echo "${name}"
        done \
            | sort -g \
            | tail -n 1 \
            || true
    )

    if [[ -n "${latest}" ]] && awk "BEGIN {exit !(${latest} + 0 != 0)}"
    then
        echo "${latest}"
    fi

    return 0
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# internalFieldValues
#     Print every component of a field file's internal values, one per line, in
#     the order written. Reads the uniform, nonuniform and N{value} forms. The
#     boundary values and the header are not read. Returns 1, with a message
#     on stderr, when the file has no internalField or it holds no values
# Arguments:
#     1: FIELD_FILE
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::internalFieldValues()
{
    local FIELD_FILE=$1

    awk -v file="${FIELD_FILE}" '
        { text = text " " $0 }
        END {
            i = index(text, "internalField")
            if (i == 0) {
                print "no internalField in " file > "/dev/stderr"
                exit 1
            }

            # Everything up to the semicolon that closes the entry: a list
            # body holds none
            body = substr(text, i + length("internalField"))
            body = substr(body, 1, index(body, ";") - 1)

            # The keyword, the list type and, for a nonuniform list, the count
            # in front of it
            if (sub(/^[ \t]*nonuniform/, "", body)) {
                sub(/^[ \t]*List<[^>]*>/, "", body)
                sub(/^[ \t]*[0-9]+/, "", body)
            } else {
                sub(/^[ \t]*uniform/, "", body)
            }

            gsub(/[(){}]/, " ", body)
            n = split(body, values, " ")
            if (n == 0) {
                print "empty internalField in " file > "/dev/stderr"
                exit 1
            }
            for (k = 1; k <= n; k++) {
                print values[k]
            }
        }
    ' "${FIELD_FILE}"
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# internalFieldNorms
#     Print the largest magnitude of any component of a field file's internal
#     values, and the mean magnitude, as "max<TAB>mean". Returns 1 when the
#     values cannot be read
# Arguments:
#     1: FIELD_FILE
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::internalFieldNorms()
{
    local FIELD_FILE=$1
    local VALUES

    VALUES=$(solids4Foam::internalFieldValues "${FIELD_FILE}") || return 1

    awk '
        { v = ($1 < 0 ? -$1 : $1); if (v > max) max = v; sum += v; n++ }
        END { printf "%.15g\t%.15g\n", max, sum/n }
    ' <<< "${VALUES}"
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# checkFieldNorms
#     Compare a field file's internal values with a reference, through the
#     norms of internalFieldNorms. Both differences are bounded by the largest
#     pointwise difference, so a field that agrees with the reference to TOL
#     times its largest value passes, and one that does not is caught by at
#     least one of the two in all but contrived cases. Prints PASS or FAIL and
#     returns 0 or 1
# Arguments:
#     1: LABEL
#     2: FIELD_FILE
#     3: REF_MAX
#     4: REF_MEAN
#     5: TOL, relative to REF_MAX
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::checkFieldNorms()
{
    local LABEL=$1
    local FIELD_FILE=$2
    local REF_MAX=$3
    local REF_MEAN=$4
    local TOL=$5
    local NORMS FIELD_MAX FIELD_MEAN

    if [[ ! -f "${FIELD_FILE}" ]] \
        || ! NORMS=$(solids4Foam::internalFieldNorms "${FIELD_FILE}")
    then
        echo "FAIL: ${LABEL}: no field to compare with the reference"
        return 1
    fi

    read -r FIELD_MAX FIELD_MEAN <<< "${NORMS}"

    if awk "BEGIN {
            a = ${FIELD_MAX} - ${REF_MAX}; if (a < 0) a = -a
            b = ${FIELD_MEAN} - ${REF_MEAN}; if (b < 0) b = -b
            exit !(${FIELD_MAX} > 0 && a <= ${TOL}*${REF_MAX} \
                && b <= ${TOL}*${REF_MAX})
        }"
    then
        printf "PASS: %s matches the reference: max %.15g (%.15g), mean %.15g (%.15g)\n" \
            "${LABEL}" "${FIELD_MAX}" "${REF_MAX}" "${FIELD_MEAN}" "${REF_MEAN}"
        return 0
    fi

    printf "FAIL: %s differs from the reference: max %.15g (%.15g), mean %.15g (%.15g), tolerance %s\n" \
        "${LABEL}" "${FIELD_MAX}" "${REF_MAX}" "${FIELD_MEAN}" "${REF_MEAN}" "${TOL}"
    return 1
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# checkFieldExtreme
#     Compare the smallest or the largest value over all the components of a
#     field file's internal values, with its sign, with a reference.
#     checkFieldNorms takes magnitudes, so it does not notice a field whose
#     sign is reversed; this does. Prints PASS or FAIL and returns 0 or 1
# Arguments:
#     1: LABEL
#     2: FIELD_FILE
#     3: min or max
#     4: REF, which must not be zero
#     5: TOL, relative to the magnitude of REF
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::checkFieldExtreme()
{
    local LABEL=$1
    local FIELD_FILE=$2
    local EXTREME=$3
    local REF=$4
    local TOL=$5
    local VALUES VALUE

    if [[ "${EXTREME}" != "min" && "${EXTREME}" != "max" ]] \
        || ! VALUES=$(solids4Foam::internalFieldValues "${FIELD_FILE}")
    then
        echo "FAIL: ${LABEL}: no signed ${EXTREME} to check"
        return 1
    fi

    # Nothing is printed if a value is not a finite number
    VALUE=$(awk -v extreme="${EXTREME}" '
        $1 !~ /^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?$/ {bad = 1}
        NR == 1 || (extreme == "min" ? $1 + 0 < v : $1 + 0 > v) {v = $1 + 0}
        END {if (!bad && NR > 0) printf "%.15g\n", v}
    ' <<< "${VALUES}")

    if [[ -n "${VALUE}" ]] && awk -v v="${VALUE}" -v r="${REF}" \
        -v tol="${TOL}" 'BEGIN {exit !((v - r)^2 <= (tol*r)^2 && r != 0)}'
    then
        echo "PASS: ${LABEL}: signed ${EXTREME} ${VALUE} (${REF})"
        return 0
    fi

    echo "FAIL: ${LABEL}: signed ${EXTREME} ${VALUE:-not finite} (${REF})," \
        "tolerance ${TOL}"
    return 1
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# setDictEntry
#     Set the value of the first "KEY value;" entry of a dictionary file,
#     keeping its indentation, whatever spaces or tabs separate the key from
#     the value. When there is no such entry and AFTER_KEY is given, the entry
#     is added after the first AFTER_KEY entry, at the same indentation. Only
#     entries on one line are matched. Returns 1, with a message, when there
#     is nothing to set or add, so a failed edit is never silent
# Arguments:
#     1: FILE
#     2: KEY
#     3: VALUE
#     4: AFTER_KEY (optional)
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::setDictEntry()
{
    local FILE=$1
    local KEY=$2
    local VALUE=$3
    local AFTER_KEY=${4:-}
    local TMP

    if [[ ! -f "${FILE}" ]]
    then
        echo "setDictEntry: no file ${FILE}"
        return 1
    fi

    # Edit the file in place, through a symbolic link if it is one
    TMP=$(mktemp) || return 1

    if ! awk -v key="${KEY}" -v value="${VALUE}" -v after="${AFTER_KEY}" '
        # The first word of an entry on one line, or "" if the line is not one
        function entryKey(line,    rest, w)
        {
            rest = line
            sub(/^[ \t]*/, "", rest)
            if (index(rest, ";") == 0) return ""
            split(rest, w, /[ \t;]+/)
            return w[1]
        }
        function indent(line)
        {
            match(line, /^[ \t]*/)
            return substr(line, 1, RLENGTH)
        }
        {
            lines[NR] = $0
        }
        END {
            set = 0
            for (i = 1; i <= NR && !set; i++) {
                if (entryKey(lines[i]) == key) {
                    lines[i] = indent(lines[i]) key " " value ";"
                    set = i
                }
            }
            for (i = 1; i <= NR && !set && after != ""; i++) {
                if (entryKey(lines[i]) == after) {
                    lines[i] = lines[i] "\n" indent(lines[i]) key " " value ";"
                    set = i
                }
            }
            for (i = 1; i <= NR; i++) {
                print lines[i]
            }
            exit !set
        }
    ' "${FILE}" > "${TMP}"
    then
        rm -f "${TMP}"
        echo "setDictEntry: could not set ${KEY} in ${FILE}"
        return 1
    fi

    cat "${TMP}" > "${FILE}" && rm -f "${TMP}"
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# solverTimes
#     Print the time of every step a solver log reports, one per line, in the
#     order run
# Arguments:
#     1: LOG_FILE
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::solverTimes()
{
    awk '$1 == "Time" && $2 == "=" && NF == 3 {print $3}' "$1"
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# firstSnesNorm
#     Print the initial PETSc SNES residual norm of the step at the given time
#     in a solver log, or nothing if there is none
# Arguments:
#     1: LOG_FILE
#     2: TIME
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::firstSnesNorm()
{
    awk -v t="$2" '
        $1 == "Time" && $2 == "=" && NF == 3 {
            d = $3 - t
            found = (d*d <= 1e-18*(1 + t*t))
        }
        found && /SNES Function norm/ {print $NF; exit}
    ' "$1"
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# restartCase
#     Copy a case that has run to its end time and continue the copy from an
#     earlier written time: the later times, the solver log and the
#     postProcessing output are removed, startFrom is set to latestTime, and
#     the solver is run, in parallel if NPROCS is given, the result then being
#     reconstructed. Checks that the time continued from is the latest left.
#     The case must have been run with "restart yes". Prints a FAIL message and
#     returns 1 on failure
# Arguments:
#     1: FULL_CASE_DIR
#     2: RESTART_CASE_DIR
#     3: RESTART_TIME
#     4: NPROCS (optional)
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::restartCase()
{
    local FULL=$1
    local REST=$2
    local RESTART_TIME=$3
    local NPROCS=${4:-}
    local dir name latest

    rm -rf "${REST}" && cp -a "${FULL}" "${REST}" || return 1
    rm -rf "${REST}/postProcessing" "${REST}"/log.solids4Foam* \
        "${REST}"/log.reconstructPar* || return 1

    # The times after the restart time, in the case and in every processor
    # directory
    for dir in "${REST}"/* "${REST}"/processor*/*
    do
        [[ -d "${dir}" ]] || continue
        name="${dir##*/}"
        [[ "${name}" =~ ^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?$ ]] \
            || continue
        if awk "BEGIN {exit !(${name} > ${RESTART_TIME} + 1e-9)}"
        then
            rm -rf "${dir}" || return 1
        fi
    done

    if [[ -n "${NPROCS}" ]]
    then
        latest=$(solids4Foam::latestTime "${REST}/processor0")
    else
        latest=$(solids4Foam::latestTime "${REST}")
    fi

    if [[ -z "${latest}" ]] \
        || ! awk "BEGIN {d = ${latest} - ${RESTART_TIME}; exit !(d*d < 1e-18)}"
    then
        echo "FAIL: restart: the latest time left is '${latest}', not" \
            "${RESTART_TIME}"
        return 1
    fi

    if ! solids4Foam::setDictEntry "${REST}/system/controlDict" \
        startFrom latestTime
    then
        echo "FAIL: restart: could not set startFrom"
        return 1
    fi

    if [[ -n "${NPROCS}" ]]
    then
        (
            cd "${REST}" || exit 1
            set +u
            solids4Foam::runParallel -o -n "${NPROCS}" solids4Foam \
                > /dev/null || exit 1
            grep -q "^End" log.solids4Foam || exit 1
            solids4Foam::runApplication -o reconstructPar > /dev/null
        )
    else
        ( cd "${REST}" && solids4Foam > log.solids4Foam 2>&1 )
    fi || {
        echo "FAIL: restart: the restarted run failed (see ${REST})"
        return 1
    }

    return 0
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# compareFieldFiles
#     Compare the internal values of two files of the same field, component by
#     component: the largest difference must be at most TOL times the largest
#     magnitude of the first, which must not be zero. Every value must be a
#     finite number. Prints PASS or FAIL and returns 0 or 1
# Arguments:
#     1: LABEL
#     2: FIELD_FILE_A
#     3: FIELD_FILE_B
#     4: TOL
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::compareFieldFiles()
{
    local LABEL=$1
    local A=$2
    local B=$3
    local TOL=$4
    local VA VB RESULT

    if [[ ! -f "${A}" || ! -f "${B}" ]] \
        || ! VA=$(solids4Foam::internalFieldValues "${A}") \
        || ! VB=$(solids4Foam::internalFieldValues "${B}")
    then
        echo "FAIL: ${LABEL}: a field file is missing or unreadable"
        return 1
    fi

    # Prints "max|a| max|a - b|", or nothing if the lengths differ or a value
    # is not a finite number (nan, inf or empty)
    RESULT=$(
        paste <(echo "${VA}") <(echo "${VB}") \
            | awk -F '\t' '
                function isNumber(v)
                {
                    return v ~ /^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?$/
                }
                NF != 2 || !isNumber($1) || !isNumber($2) {bad = 1}
                {
                    a = ($1 < 0 ? -$1 : $1); if (a > m) m = a
                    d = $1 - $2; if (d < 0) d = -d; if (d > e) e = d
                }
                END {if (!bad && NR > 0) printf "%.6g %.6g\n", m, e}
            '
    )

    if [[ -z "${RESULT}" ]]
    then
        echo "FAIL: ${LABEL}: the fields differ in size or hold a value" \
            "that is not a finite number"
        return 1
    fi

    local MAX ERR
    IFS=" " read -r MAX ERR <<< "${RESULT}"

    if awk "BEGIN {exit !(${MAX} > 0 && ${ERR} <= ${TOL}*${MAX})}"
    then
        echo "PASS: ${LABEL}: largest difference ${ERR}, largest value ${MAX}"
        return 0
    fi

    echo "FAIL: ${LABEL}: largest difference ${ERR}, largest value ${MAX}," \
        "tolerance ${TOL} relative"
    return 1
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# checkSnesRestart
#     Check a PETSc SNES run continued by restartCase against the run it was
#     copied from:
#     - the continued run resumes at FIRST_STEP and runs no step at or before
#       RESTART_TIME;
#     - the initial SNES residual of its first step matches that of the
#       uninterrupted run to NORM_TOL relative. The SNES solution vector is
#       seeded from the fields read at the restart time, so the two differ
#       only through the precision they were written with, whereas a vector
#       left at zero gives a residual of the size of the whole solution;
#     - each named field at END_TIME matches to FIELD_TOL relative.
#     Prints PASS or FAIL for each and returns the number of failures
# Arguments:
#     1: LABEL
#     2: FULL_CASE_DIR
#     3: RESTART_CASE_DIR
#     4: RESTART_TIME
#     5: FIRST_STEP
#     6: END_TIME
#     7: NORM_TOL
#     8: FIELD_TOL
#     9...: FIELDS
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::checkSnesRestart()
{
    local LABEL=$1
    local FULL=$2
    local REST=$3
    local RESTART_TIME=$4
    local FIRST_STEP=$5
    local END_TIME=$6
    local NORM_TOL=$7
    local FIELD_TOL=$8
    shift 8
    local FIELD a b times first nFailed=0
    local FULL_LOG="${FULL}/log.solids4Foam"
    local REST_LOG="${REST}/log.solids4Foam"
    local RE='^[0-9]+(\.[0-9]*)?([eE][-+]?[0-9]+)?$'

    if [[ ! -f "${FULL_LOG}" || ! -f "${REST_LOG}" ]]
    then
        echo "FAIL: ${LABEL}: the solver logs are missing"
        return 1
    fi

    times=$(solids4Foam::solverTimes "${REST_LOG}")
    first=$(head -n 1 <<< "${times}")

    if [[ -z "${first}" ]]
    then
        echo "FAIL: ${LABEL}: the restarted run ran no step"
        nFailed=$((nFailed + 1))
    elif ! awk -v a="${first}" -v b="${FIRST_STEP}" \
        'BEGIN {exit !((a - b)^2 <= 1e-18*(1 + b*b))}'
    then
        echo "FAIL: ${LABEL}: the restarted run began at ${first}, not" \
            "${FIRST_STEP}"
        nFailed=$((nFailed + 1))
    elif awk -v t="${RESTART_TIME}" '$1 <= t + 1e-9 {found = 1}
        END {exit !found}' <<< "${times}"
    then
        echo "FAIL: ${LABEL}: the restarted run repeated a step at or" \
            "before ${RESTART_TIME}"
        nFailed=$((nFailed + 1))
    else
        echo "PASS: ${LABEL}: resumed at ${first}, after ${RESTART_TIME}"
    fi

    a=$(solids4Foam::firstSnesNorm "${FULL_LOG}" "${FIRST_STEP}")
    b=$(solids4Foam::firstSnesNorm "${REST_LOG}" "${FIRST_STEP}")

    # The pattern rejects empty values, nan and inf
    if [[ ! "${a}" =~ ${RE} || ! "${b}" =~ ${RE} ]]
    then
        echo "FAIL: ${LABEL}: no valid initial SNES residual: '${b}' vs" \
            "'${a}'"
        nFailed=$((nFailed + 1))
    elif awk -v a="${a}" -v b="${b}" -v tol="${NORM_TOL}" \
        'BEGIN {exit !(a > 0 && (a - b)^2 <= (tol*a)^2)}'
    then
        echo "PASS: ${LABEL}: initial SNES residual ${b} vs ${a}"
    else
        echo "FAIL: ${LABEL}: initial SNES residual ${b} vs ${a}"
        nFailed=$((nFailed + 1))
    fi

    for FIELD in "$@"
    do
        solids4Foam::compareFieldFiles "${LABEL}: ${FIELD} at ${END_TIME}" \
            "${FULL}/${END_TIME}/${FIELD}" "${REST}/${END_TIME}/${FIELD}" \
            "${FIELD_TOL}" || nFailed=$((nFailed + 1))
    done

    return "${nFailed}"
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# removeEmptyDirs
#     Remove the time directories of the case, and of its processor
#     directories, that hold none of the fields U, T, D, DD, pointD and
#     pointDD, compressed or not. Running FSI cases with preCICE can leave such
#     directories
# Arguments:
#     None
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::removeEmptyDirs()
{
    local root="" timeDir="" field="" hasResults=""
    local isTime='^[0-9]+([.][0-9]+)?(e[-+]?[0-9]+)?$'

    echo "Removing time directories without results"

    for root in . processor[0-9]*
    do
        for timeDir in "${root}"/[0-9]*
        do
            if [[ -d "${timeDir}" && "${timeDir##*/}" =~ ${isTime} ]]
            then
                hasResults=false
                for field in U T D DD pointD pointDD
                do
                    if [[ -e "${timeDir}/${field}" \
                       || -e "${timeDir}/${field}.gz" ]]
                    then
                        hasResults=true
                    fi
                done

                if [[ "${hasResults}" == false ]]
                then
                    rm -rfv "${timeDir}"
                fi
            fi
        done
    done
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# recordFailedRun
#     If S4F_FAILED_RUNS is set, append a line to the file that it names, for a
#     program that ended with a non-zero exit code: "<kind> <code> <log file>".
#     The kind is "fatal" for a FOAM FATAL error, "end" for a crash after the
#     program had printed End, and "run" otherwise. A test may delete its logs,
#     so a check of all the exit codes cannot rely on them
# Arguments:
#     $1 exit code
#     $2 log file, in the current directory
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::recordFailedRun()
{
    local kind=run

    [ -n "${S4F_FAILED_RUNS:-}" ] || return 0

    if grep -q "FOAM FATAL" "$2"
    then
        kind=fatal
    elif grep -Eq "^[[:space:]]*End[[:space:]]*$" "$2"
    then
        kind=end
    fi

    echo "$kind $1 $PWD/$2" >> "${S4F_FAILED_RUNS}"
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# runApplication
#     runApplication that works that same irrespective of the OpenFOAM version
#     Copied from OpenFOAM-v2012
# Arguments:
#     None
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::runApplication()
{
    local appName="" appRun="" logFile="" logMode="" appArgs=""

    # Parse options until executable is encountered
    while [ "$#" -gt 0 ] && [ -z "$appRun" ]
    do
        case "$1" in
            -a | -append)
                logMode=append
                ;;
            -o | -overwrite)
                logMode=overwrite
                ;;
            -s | -suffix)
                logFile=".$2"
                shift
                ;;
            -decomposeParDict)
                appArgs="$appArgs $1 $2"
                shift
                ;;
            '')
                ;;
            *)
                appRun="$1"
                ;;
        esac
        shift
    done

    appName="${appRun##*/}"
    logFile="log.$appName$logFile"

    if [ -f "$logFile" ] && [ -z "$logMode" ]
    then
        echo "$appName already run on $PWD:" \
             "remove log file '$logFile' to re-run"
    else
        echo "Running $appRun on $PWD"
        local rc=0
        if [ "$logMode" = append ]
        then
            $appRun $appArgs "$@" >> $logFile 2>&1 || rc=$?
        else
            $appRun $appArgs "$@" > $logFile 2>&1 || rc=$?
        fi

        if [ "$rc" -ne 0 ]
        then
            solids4Foam::recordFailedRun "$rc" "$logFile"
            # Keep the ERROR marker that existing scripts grep for
            echo "ERROR" >> $logFile
            echo "Error: $appName failed with exit code $rc;" \
                 "see $PWD/$logFile" 1>&2
            return "$rc"
        fi
    fi
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# subsetMesh
#     Replaces the mesh of the case in the current directory with the cells of a
#     cell set. "subsetMesh -overwrite" does this on OpenFOAM; on foam-extend
#     it writes the new mesh to constant/setSubset and leaves
#     constant/polyMesh as it is, so the new mesh is then moved into place.
#     Returns a non-zero status on failure.
# Arguments:
#     1: Name of the cell set to keep
#     2: Name of the patch for the exposed faces
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::subsetMesh()
{
    solids4Foam::runApplication subsetMesh -overwrite "$1" -patch "$2" \
        || return 1

    if [[ "$(solids4Foam::foamFlavour)" == "foamextend" ]]
    then
        if [[ ! -f constant/setSubset/polyMesh/points ]]
        then
            echo "subsetMesh did not write constant/setSubset/polyMesh"
            return 1
        fi
        \rm -rf constant/polyMesh || return 1
        \mv constant/setSubset/polyMesh constant/polyMesh || return 1
        \rm -rf constant/setSubset system/setSubset 0/setSubset
    fi
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# getNumberOfProcessors
#      Extract 'numberOfSubdomains' from system/decomposeParDict
#      (or alternative location). Copied from OpenFOAM-v2012 and adapted to
#      work with all versions.
# Arguments:
#     1:decomposeParDict location
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::getNumberOfProcessors()
{
    local dict="${1:-system/decomposeParDict}"

    numberOfSubdomains=$(grep -i numberOfSubdomains "$dict" | awk '{print $2}' | sed 's/;//g')

    if [ "$#" -eq 1 ]
    then
        echo "$numberOfSubdomains"
    else
        echo "Error getting 'numberOfSubdomains' from '$dict'" 1>&2
        echo 1      # Fallback is 1 proc (serial)
        return 1
    fi
}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
# runParallel
#     runParallel that works that same irrespective of the OpenFOAM version
#     Copied from OpenFOAM-v2012
# Arguments:
#     None
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
function solids4Foam::runParallel()
{
    local appName="" appRun="" logFile="" logMode="" nProcs=""

    # Any additional parsed arguments (eg, decomposeParDict)
    local appArgs="-parallel"

    local mpirun="mpirun"
    if [ "${FOAM_MPI:-}" = msmpi ]
    then
        mpirun="mpiexec"
    fi

    # Parse options until executable is encountered
    while [ "$#" -gt 0 ] && [ -z "$appRun" ]
    do
        case "$1" in
            -a | -append)
                logMode=append
                ;;
            -o | -overwrite)
                logMode=overwrite
                ;;
            -s | -suffix)
                logFile=".$2"
                shift
                ;;
            -n | -np)
                nProcs="$2"
                shift
                ;;
            -decomposeParDict)
                appArgs="$appArgs $1 $2"
                nProcs=$(solids4Foam::getNumberOfProcessor "$2")
                shift
                ;;
            '')
                ;;
            *)
                appRun="$1"
                ;;
        esac
        shift
    done

    [ -n "$nProcs" ] || nProcs=$(solids4Foam::getNumberOfProcessors "system/decomposeParDict")

    appName="${appRun##*/}"
    logFile="log.$appName$logFile"

    if [ -f "$logFile" ] && [ -z "$logMode" ]
    then
        echo "$appName already run on $PWD:" \
             "remove log file '$logFile' to re-run"
    else
        echo "Running $appRun ($nProcs processes) on $PWD "
        local rc=0
        # Options '-n' and '-np' are synonymous, but msmpi only supports '-n'
        if [ "$logMode" = append ]
        then
        (
            $mpirun -n $nProcs $appRun $appArgs "$@" </dev/null >> $logFile 2>&1
        ) || rc=$?
        else
        (
            $mpirun -n $nProcs $appRun $appArgs "$@" </dev/null > $logFile 2>&1
        ) || rc=$?
        fi

        if [ "$rc" -ne 0 ]
        then
            solids4Foam::recordFailedRun "$rc" "$logFile"
            # The marker that runApplication writes too: the log of mpirun
            # may not say that the run failed, e.g. if there are not enough
            # slots and the program never starts
            echo "ERROR" >> $logFile
            echo "Error: $appName failed with exit code $rc;" \
                 "see $PWD/$logFile" 1>&2
            return "$rc"
        fi
    fi
}
