#!/usr/bin/env bash
# Checks of the high-order Jacobian with two materials on the layeredPipe
# case, beyond the arms of regressionTest.sh: with highOrderJacobian true the
# solve must reach the solution of the matrix-free solve, within the
# Krylov iteration bound and against the analytical solution
#
# Run from this directory: ./testInterfaceOptions.sh
# Needs OpenFOAM.com with PETSc, as the high-order arms of regressionTest.sh
set -uo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ROOT="${SCRIPT_DIR}/interfaceOptionTests"
SOLIDS4FOAM_SCRIPTS="${SCRIPT_DIR}/../../../../applications/scripts/solids4FoamScripts.sh"
[[ -f "${SOLIDS4FOAM_SCRIPTS}" ]] && source "${SOLIDS4FOAM_SCRIPTS}"

# Same bounds and analytical solution as regressionTest.sh
D_ERR_MAX=1e-4
# The high-order Jacobian must converge to the solution of the matrix-free
# solve, to the solver tolerance
JACOBIAN_REL_MAX=1e-7
KSP_MAX=200
R1=0.05; R2=0.07; R3=0.1
E1=20e9; E2=200e9; NU1=0.35; NU2=0.3; PLOAD=1e5

LOG="log.solids4Foam"
failures=0

if [[ -z "${PETSC_DIR:-}" ]]; then
    echo "SKIP: PETSc is not installed"; exit 0
fi

# A copy of the high-order variant of the case, with movingLeastSquares in
# place of its kExactLeastSquares
make_case() {
    local dir="$1" item
    rm -rf "${dir}"; mkdir -p "${dir}"
    for item in "${SCRIPT_DIR}"/*; do
        case "$(basename "${item}")" in
            regressionTests|interfaceOptionTests|testInterfaceOptions.sh)
                continue ;;
        esac
        cp -a "${item}" "${dir}/"
    done
    cp "${dir}/constant/solidProperties.highOrder" \
        "${dir}/constant/solidProperties"
    cp "${dir}/system/fvSchemes.highOrder" "${dir}/system/fvSchemes"
    cp "${dir}/system/fvSolution.highOrder" "${dir}/system/fvSolution"
    sed -i "s/type kExactLeastSquares;/type movingLeastSquares;/" \
        "${dir}/constant/solidProperties"
    sed -i "s/^writePrecision .*/writePrecision  15;/" \
        "${dir}/system/controlDict"
}

set_jacobian() { sed -i "s/highOrderJacobian false;/highOrderJacobian true;/" "$1/constant/solidProperties"; }

run_case() {
    local dir="$1"
    ( cd "${dir}" && ./Allclean > /dev/null 2>&1 ) || true
    ( cd "${dir}" && ./Allrun > log.Allrun 2>&1 ) || true
}

displacement_err() {
    local dir="$1" t d c
    ( cd "${dir}" && postProcess -func writeCellCentres -latestTime \
        > log.writeCellCentres 2>&1 ) || true
    t="$(solids4Foam::latestTime "${dir}")"
    d=$(solids4Foam::internalFieldValues "${dir}/${t}/D") || return 1
    c=$(solids4Foam::internalFieldValues "${dir}/${t}/C") || return 1
    paste <(echo "${d}") <(echo "${c}") | awk \
        -v r1="${R1}" -v r2="${R2}" -v r3="${R3}" \
        -v e1="${E1}" -v e2="${E2}" -v nu1="${NU1}" -v nu2="${NU2}" \
        -v p="${PLOAD}" '
    function abs(x) { return x < 0 ? -x : x }
    BEGIN {
        pint = (2*r1*r1*p/(e1*(r2*r2-r1*r1))) / (((1.0/e2)*(((r3*r3+r2*r2)/(r3*r3-r2*r2))+nu2)) + ((1.0/e1)*(((r2*r2+r1*r1)/(r2*r2-r1*r1))-nu1)))
        a1 = (r1*r1*p - r2*r2*pint)/(r2*r2 - r1*r1)
        b1 = -(pint - p)*r1*r1*r2*r2/(r2*r2 - r1*r1)
        a2 = r2*r2*pint/(r3*r3 - r2*r2)
        b2 = pint*r2*r2*r3*r3/(r3*r3 - r2*r2)
    }
    {
        k = (NR - 1) % 3; dv[k] = $1; cv[k] = $2
        if (k < 2) next
        r = sqrt(cv[0]*cv[0] + cv[1]*cv[1])
        if (r < r2) u = r/e1*((1 - nu1)*a1 + (1 + nu1)*b1/(r*r))
        else        u = r/e2*((1 - nu2)*a2 + (1 + nu2)*b2/(r*r))
        ex = dv[0] - u*cv[0]/r; ey = dv[1] - u*cv[1]/r
        e = sqrt(ex*ex + ey*ey)
        if (e > maxErr) maxErr = e
        if (abs(u) > maxU) maxU = abs(u)
    }
    END { printf "%.6g\n", maxErr/maxU }'
}

# Run an arm that should solve, and report completion, Krylov and Newton
# iterations and the displacement error
check_solve() {
    local name="$1" dir="$2" bound="${3:-${D_ERR_MAX}}" nKsp nSnes err
    run_case "${dir}"

    if ! grep -q "^End" "${dir}/${LOG}" 2>/dev/null; then
        echo "FAIL: ${name}: did not run to completion (see ${dir}/${LOG})"
        grep -m3 -A6 "FOAM FATAL" "${dir}/${LOG}" 2>/dev/null | sed 's/^/      /'
        failures=$((failures + 1)); return
    fi

    nKsp=$(awk '/Linear solve converged/ {n += $NF} END {print n + 0}' "${dir}/${LOG}")
    nSnes=$(grep -c "SNES Function norm" "${dir}/${LOG}" || true)

    if grep -q "Linear solve did not converge" "${dir}/${LOG}"; then
        echo "FAIL: ${name}: a linear solve did not converge"
        failures=$((failures + 1))
    elif [[ "${nKsp}" -gt 0 && "${nKsp}" -le "${KSP_MAX}" ]]; then
        echo "PASS: ${name}: ${nKsp} Krylov iterations, ${nSnes} SNES function norms logged"
    else
        echo "FAIL: ${name}: ${nKsp} Krylov iterations (at most ${KSP_MAX})"
        failures=$((failures + 1))
    fi

    err="$(displacement_err "${dir}")" || err=""
    if [[ -z "${err}" ]]; then
        echo "FAIL: ${name}: could not compute the displacement error"
        failures=$((failures + 1))
    elif awk "BEGIN {exit !(${err} < ${bound})}"; then
        printf "PASS: %s: max displacement error = %.4g\n" "${name}" "${err}"
    else
        printf "FAIL: %s: max displacement error = %.4g (bound %s)\n" "${name}" "${err}" "${bound}"
        failures=$((failures + 1))
    fi
}

echo "============================================================"
echo "layeredPipe: the high-order Jacobian with two materials"
echo "============================================================"

# Relative difference of the final D of two cases
d_rel_diff() {
    local t a b
    t="$(solids4Foam::latestTime "$1")"
    a=$(solids4Foam::internalFieldValues "$1/${t}/D") || return 1
    b=$(solids4Foam::internalFieldValues "$2/${t}/D") || return 1
    paste <(echo "${a}") <(echo "${b}") | awk '
        function abs(x) { return x < 0 ? -x : x }
        { d = abs($1 - $2); if (d > m) m = d; if (abs($1) > s) s = abs($1) }
        END { printf "%.6g\n", m/s }'
}

check_same() {
    local name="$1" rel
    rel="$(d_rel_diff "$2" "$3")" || rel=""
    if [[ -z "${rel}" ]]; then
        echo "FAIL: ${name}: could not compare"; failures=$((failures + 1))
    elif awk "BEGIN {exit !(${rel} < ${JACOBIAN_REL_MAX})}"; then
        printf "PASS: %s: differs by %.4g\n" "${name}" "${rel}"
    else
        printf "FAIL: %s: differs by %.4g (at most %s)\n" "${name}" "${rel}" "${JACOBIAN_REL_MAX}"
        failures=$((failures + 1))
    fi
}

# The matrix-free reference solve
d="${ROOT}/matrixFree"
make_case "${d}"
check_solve "matrixFree" "${d}"

# The high-order Jacobian: the same solution as the matrix-free solve
d="${ROOT}/highOrderJacobian"
make_case "${d}"; set_jacobian "${d}"
check_solve "highOrderJacobian" "${d}"
check_same "highOrderJacobian vs matrix-free" "${ROOT}/matrixFree" "${d}"

echo
if (( failures == 0 )); then
    echo "All high-order Jacobian tests PASSED"
else
    echo "High-order Jacobian tests FAILED (${failures} checks)"
fi
echo "Cases kept in ${ROOT}"
exit $(( failures > 0 ))
