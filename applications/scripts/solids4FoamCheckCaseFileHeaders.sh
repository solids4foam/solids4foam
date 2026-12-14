#!/bin/bash
#------------------------------------------------------------------------------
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
# Script
#     solids4FoamCheckCaseFileHeaders.sh
#
# Description
#     Checks that every tracked file with the solids4foam case file banner
#     gives the current solids4foam version in its "| Version:" line. The
#     current version is solids4foamVersion in
#     solids4FoamUpdateCaseFileHeader.sh, which is updated for each release.
#     Exits with 1, listing the files, if any file has another version.
#
#     With -f, the Version line of each such file is rewritten instead, and
#     nothing else in the file changes. At a release, update
#     solids4foamVersion and run the script with -f.
#
# Usage
#     solids4FoamCheckCaseFileHeaders.sh [-f]
#
#------------------------------------------------------------------------------
set -euo pipefail

usage()
{
    echo "Usage: ${0##*/} [-f]"
    echo "  -f  rewrite the Version line of the files with another version"
    exit 1
}

fix=0
while getopts ":fh" opt
do
    case "${opt}" in
        f) fix=1 ;;
        *) usage ;;
    esac
done
shift $((OPTIND - 1))
[[ $# -eq 0 ]] || usage

repoRoot="$(git rev-parse --show-toplevel)"
cd "${repoRoot}"

updateScript="applications/scripts/solids4FoamUpdateCaseFileHeader.sh"
version="$(sed -n 's/^solids4foamVersion=//p' "${updateScript}")"
if [[ -z "${version}" ]]
then
    echo "No solids4foamVersion in ${updateScript}" >&2
    exit 2
fi

# The banner line that marks a solids4foam case file, as a basic regular
# expression anchored at the start of the line, so that the line quoted in
# this script does not count, and the Version line expected in the file: the
# version is padded so that the line ends in column 79, as the other lines of
# the banner do
banner="^| solids4foam: solid mechanics and fluid-solid interaction simulations"
expected="$(printf '| Version:     %-63s|' "${version}")"

echo "Expected case file header version: ${version}"

nChecked=0
nWrong=0
tmpFile="$(mktemp)"
trap 'rm -f "${tmpFile}"' EXIT

# Tracked files with the banner. The update script itself writes the banner
# from a template, so it is not a case file
while IFS= read -r -d '' file
do
    [[ "${file}" == "${updateScript}" ]] && continue
    nChecked=$((nChecked + 1))

    if ! grep -q '^| Version:' "${file}"
    then
        echo "No Version line: ${file}"
        nWrong=$((nWrong + 1))
        continue
    fi

    # Every Version line must be the expected one
    if grep '^| Version:' "${file}" | grep -qvxF -- "${expected}"
    then
        nWrong=$((nWrong + 1))
        if [[ "${fix}" -eq 1 ]]
        then
            # Only the Version line changes: perl, unlike awk, keeps a missing
            # final newline. The file is written through, so that its mode
            # is kept
            EXPECTED="${expected}" \
                perl -pe 's/^\| Version:.*/$ENV{EXPECTED}/' \
                "${file}" > "${tmpFile}"
            cat "${tmpFile}" > "${file}"
            echo "Updated: ${file}"
        else
            echo "Wrong version: ${file}:" \
                "$(grep -m1 '^| Version:' "${file}" | tr -s ' ')"
        fi
    fi
done < <(git grep -lz -G -e "${banner}" -- .)

echo "${nChecked} case files checked, ${nWrong} with another version"

if [[ "${nWrong}" -gt 0 && "${fix}" -eq 0 ]]
then
    echo "Run ${0##*/} -f to set the version to ${version}," \
        "or set solids4foamVersion in ${updateScript}"
    exit 1
fi
