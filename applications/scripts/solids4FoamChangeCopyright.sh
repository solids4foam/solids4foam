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
#     solids4FoamChangeCopyright
#
# Based on
#     bin/foamChangeCopyright
#     of foam-extend-4.1, which has no header. foam-extend is distributed
#     under the GNU General Public License, version 3 or (at your option) any
#     later version.
#     It was modified for solids4foam.
#
# Description
#     Updates the header of .H and .C files: a header with the OpenFOAM or
#     foam-extend banner is replaced by the solids4foam one, and white space at
#     the ends of lines is removed.
#
#     A copyright notice is never removed. If the header that would be replaced
#     holds one, the script changes nothing and exits with 2. The file is then
#     probably based on code from elsewhere: see "Code from other projects" in
#     CONTRIBUTING.md.
#
#     Exit codes: 0 if the file needed no change, 1 if it was changed or for
#     wrong usage, 2 if it must be changed by hand.
#
#     To run the script on multiple files, use the following command:
#
#     $ find . \( -name "*.C" -o -name "*.H" \) | xargs -n 1 "./solids4FoamChangeCopyright.sh"
#
#------------------------------------------------------------------------------

# Check if the correct number of arguments are provided
if [[ $# -ne 1 ]]; then
    echo "Usage: $0 <file>"
    echo "Wrong number of arguments, expected 1 found $#"
    exit 1
fi

# Check if the file exists and can be read
if [[ ! -f "$1" || ! -r "$1" ]]; then
    echo "File not found or not readable: $1"
    exit 1
fi

# The new version of the file
new_file=$(mktemp) || exit 1
trap 'rm -f "$new_file"' EXIT

# The pattern does not go beyond the end of the comment with the banner
perl -0777 -p -e '
s{(([#% ]*) *)(  =========(?:(?!\*/).)*?\n)\n(?:(?!\*/).)*?\n[#%]*\n(?:(?!\*/).)*?\n[#%]*\n(?:(?!\*/).)*?\n[#%]*\n}{$1License
$1    This file is part of solids4foam.
$2
$1    solids4foam is free software: you can redistribute it and/or modify it
$1    under the terms of the GNU General Public License as published by the
$1    Free Software Foundation, either version 3 of the License, or (at your
$1    option) any later version.
$2
$1    solids4foam is distributed in the hope that it will be useful, but
$1    WITHOUT ANY WARRANTY; without even the implied warranty of
$1    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
$1    General Public License for more details.
$2
$1    You should have received a copy of the GNU General Public License
$1    along with solids4foam.  If not, see <http://www.gnu.org/licenses/>.
$2
}s;
s/[ \t]+$//mg;
' "$1" > "$new_file" || exit 1

# Print the number of lines that hold a copyright notice in the file $1. grep
# returns 1 when it finds none
count_notices() {
    LC_ALL=C grep -a -i -c -E 'copyright|©|\(c\)' "$1" || true
}

# Both files are counted in full, as only the header can lose lines
if [ "$(count_notices "$new_file")" -lt "$(count_notices "$1")" ]; then
    echo "The header of $1 holds a copyright notice, which must be kept."
    echo "The file has not been changed. Write the solids4foam header by hand"
    echo "and quote the notice in it: see \"Code from other projects\" in"
    echo "CONTRIBUTING.md"
    exit 2
fi

# Compare original and modified file
if cmp -s "$1" "$new_file"; then
    echo "File header matches the expected header."
    exit 0
else
    cat "$new_file" > "$1" || exit 1
    echo "File header does not match the expected header"
    echo "The header has been updated!"
    exit 1
fi
