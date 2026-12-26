#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
CASE_DIR="${REGRESSION_ROOT}/main"
SOLIDS4FOAM_SCRIPTS="${SCRIPT_DIR}/../../../applications/scripts/solids4FoamScripts.sh"

if [[ -f "${SOLIDS4FOAM_SCRIPTS}" ]]; then
    source "${SOLIDS4FOAM_SCRIPTS}"
fi

# GNU sed, for the in-place edits below
solids4Foam::requireGnuSed

# ============================================================
# decayingTaylorGreenVortex regression test
# Checks the final velocity error norms written by the case.
# ============================================================

L1_MAX=3e-4
L2_MAX=3.5e-4
LINF_MAX=1.1e-3

ALLRUN_LOGFILE="log.Allrun"

echo "============================================================"
echo "decayingTaylorGreenVortex regression test"
echo "Velocity error norms must satisfy:"
echo "  L1 <= ${L1_MAX}"
echo "  L2 <= ${L2_MAX}"
echo "  LInf <= ${LINF_MAX}"
echo "============================================================"
echo

prepare_case() {
    local case_dir="$1"
    local item base_item

    rm -rf "${case_dir}"
    mkdir -p "${case_dir}"

    for item in "${SCRIPT_DIR}"/*; do
        base_item=$(basename "${item}")
        if [[ "${base_item}" == "regressionTests" ]]; then
            continue
        fi
        cp -a "${item}" "${case_dir}/"
    done
}

CHECK_ONLY=false

for arg in "$@"; do
    case "$arg" in
        --check-only|--no-run)
            CHECK_ONLY=true
            ;;
        *)
            ;;
    esac
done

if [ "$CHECK_ONLY" = false ]; then
    prepare_case "${CASE_DIR}"
    ( cd "${CASE_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
    ( cd "${CASE_DIR}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 )
else
    echo "Running in check-only mode: skipping Allclean and Allrun"
fi

if solids4Foam::regressionCaseSkipped "${CASE_DIR}/${ALLRUN_LOGFILE}"; then
    echo "Skipping regression checks because the tutorial skipped in this environment"
    exit 0
fi

log_file="${CASE_DIR}/log.solids4Foam"
if [[ ! -f "${log_file}" ]]; then
    echo "FAIL: Could not find solver log"
    exit 1
fi

norms=$(awk '
    /Velocity errors norms:/ {found=1; next}
    found && /mean L1 =/ {l1=$4; next}
    found && /mean L2 =/ {l2=$4; next}
    found && /LInf =/ {linf=$3; found=0}
    END {print l1, l2, linf}
' "${log_file}")

IFS=' ' read -r l1 l2 linf <<< "${norms}"

if [[ -z "${l1:-}" || -z "${l2:-}" || -z "${linf:-}" ]]; then
    echo "FAIL: Could not extract velocity error norms"
    exit 1
fi

failures=0

if awk "BEGIN {exit !(${l1} <= ${L1_MAX})}"; then
    printf "PASS: L1 = %.6g\n" "${l1}"
else
    printf "FAIL: L1 = %.6g\n" "${l1}"
    failures=$((failures + 1))
fi

if awk "BEGIN {exit !(${l2} <= ${L2_MAX})}"; then
    printf "PASS: L2 = %.6g\n" "${l2}"
else
    printf "FAIL: L2 = %.6g\n" "${l2}"
    failures=$((failures + 1))
fi

if awk "BEGIN {exit !(${linf} <= ${LINF_MAX})}"; then
    printf "PASS: LInf = %.6g\n" "${linf}"
else
    printf "FAIL: LInf = %.6g\n" "${linf}"
    failures=$((failures + 1))
fi

# Check the order of accuracy and the time-level handling of the BDF ddt
# scheme on the mesh of the case. Test-fvcDdt uses its own fields and
# schemes, so it does not read or change the solver results.
test_log="${CASE_DIR}/log.Test-fvcDdt"
if [ "$CHECK_ONLY" = false ]; then
    ( cd "${CASE_DIR}" && Test-fvcDdt > log.Test-fvcDdt 2>&1 ) || true
fi

if grep -q '^Test-fvcDdt: SKIPPED' "${test_log}" 2>/dev/null; then
    echo "SKIP: Test-fvcDdt, the BDF ddt scheme is not built here"
elif grep -q '^Test-fvcDdt: PASSED' "${test_log}" 2>/dev/null; then
    echo "PASS: Test-fvcDdt, BDF ddt order of accuracy and time levels"
else
    echo "FAIL: Test-fvcDdt; see ${test_log}"
    grep '^FAIL' "${test_log}" 2>/dev/null || true
    failures=$((failures + 1))
fi

# Check the high-order residual of newtonIcoFluid (the taylorGreenVortexSource
# fvOption and highOrderCoeffs) with the steady forced studies of the
# verification, polynomialOrder 3 on 20 and 40 cells per side. The Stokes study
# has convection no and the Navier-Stokes study the central convective flux.
# The L2 errors of the cell averages must be within HO_RELTOL of the references
HO_RELTOL=0.01

check_relative() {
    local name="$1" value="$2" reference="$3"
    if [[ -n "${value}" ]] && awk "BEGIN {
        d = (${value} - ${reference})/${reference}
        exit !(d <= ${HO_RELTOL} && d >= -${HO_RELTOL})
    }"; then
        printf "PASS: %s = %.6g (reference %.6g)\n" \
            "${name}" "${value}" "${reference}"
    else
        printf "FAIL: %s = %s (reference %.6g)\n" \
            "${name}" "${value:-missing}" "${reference}"
        failures=$((failures + 1))
    fi
}

# Arguments: the name in the messages, the Allverify study ("stokes" or
# "navierStokes"), the log file name, then one "level U_L2 p_L2" reference
# per mesh level
check_high_order() {
    local name="$1" study="$2" log="${CASE_DIR}/$3"
    local csv="${CASE_DIR}/verification/postProcessing/${study}_errors.csv"
    shift 3

    if [ "$CHECK_ONLY" = false ] && command -v python3 > /dev/null 2>&1; then
        rm -f "${csv}"
        (
            cd "${CASE_DIR}" \
         && ./verification/Allverify "${study}" --studies steady \
                --configs k3 --levels 3 4 > "${log}" 2>&1
        ) || true
    fi

    if ! command -v python3 > /dev/null 2>&1; then
        echo "SKIP: high-order ${name} check, python3 is not available"
        return
    fi

    if ! grep -q '^Overall result: PASSED' "${log}" 2>/dev/null \
      || [[ ! -f "${csv}" ]]; then
        echo "FAIL: high-order ${name} study; see ${log}"
        failures=$((failures + 1))
        return
    fi

    local reference level u_ref p_ref u p
    for reference in "$@"; do
        IFS=' ' read -r level u_ref p_ref <<< "${reference}"
        IFS=' ' read -r u p <<< "$(awk -F, -v level="${level}" '
            {sub(/\r$/, "")}
            NR == 1 {for (i = 1; i <= NF; i++) col[$i] = i; next}
            $col["config"] == "k3" && $col["level"] == level {
                print $col["U_L2"], $col["p_L2"]
            }
        ' "${csv}")"
        check_relative "high-order ${name} level ${level} U L2" "${u:-}" \
            "${u_ref}"
        check_relative "high-order ${name} level ${level} p L2" "${p:-}" \
            "${p_ref}"
    done
}

check_high_order "Stokes" stokes log.highOrderStokes \
    "3 4.22309e-05 6.94981e-05" \
    "4 1.82078e-06 4.15630e-06"

check_high_order "Navier-Stokes" navierStokes log.highOrderNavierStokes \
    "3 4.02878e-05 6.26473e-05" \
    "4 1.78743e-06 3.55526e-06"

# Check that the physics preconditioner of newtonIcoFluid (pc_type physics)
# leaves the convection term out with 'convection no': 10 time steps of the
# Stokes equations on the static mesh, at a Courant number of about 3,
# take 124 Krylov iterations with OpenFOAM-v2512. They take over 250 if the
# preconditioner includes the convection term, which the residual does not
PHYSICS_KRYLOV_MAX=180
physics_dir="${REGRESSION_ROOT}/stokesPhysics"
physics_log="${physics_dir}/log.solids4Foam"

if [ "$CHECK_ONLY" = false ]; then
    prepare_case "${physics_dir}"
    (
        cd "${physics_dir}"
        ./Allclean > /dev/null 2>&1 || true
        ln -nsf dynamicMeshDict.static constant/dynamicMeshDict
        "${SOLIDS4FOAM_SED}" -i \
            "s/^\([[:space:]]*\)predictor no;/&\n\1convection no;/" \
            constant/fluidProperties
        "${SOLIDS4FOAM_SED}" -i "/^nu /s/ 0\.1;/ 0.01;/" \
            constant/transportProperties
        "${SOLIDS4FOAM_SED}" -i -e "s/^deltaT .*/deltaT 0.1;/" \
            -e "s/^endTime .*/endTime 1;/" system/controlDict
        "${SOLIDS4FOAM_SED}" -i \
            -e "/^ddtSchemes/,/^}/ s/^{/{\n    ddt(dU) backward;/" \
            -e "/^gradSchemes/,/^}/ s/^{/{\n    grad(dU) leastSquares;\n    grad(dp) leastSquares;/" \
            system/fvSchemes
        "${SOLIDS4FOAM_SED}" -i \
            -e "s/ksp_type lgmres;/ksp_type fgmres;/" \
            -e "s/ksp_rtol .*/ksp_rtol \"1e-6\";/" \
            -e "s/ pc_type fieldsplit;/ pc_type physics; pc_physics_type model;/" \
            -e "/^solvers/,/^{/ s/^{/{\n    dU { solver PBiCGStab; preconditioner DILU; tolerance 0; relTol 1e-3; }\n    dp { solver PCG; preconditioner DIC; tolerance 0; relTol 1e-3; }/" \
            system/fvSolution
        ./Allrun > "${ALLRUN_LOGFILE}" 2>&1
    ) || true
fi

if ! grep -q "^End" "${physics_log}" 2> /dev/null \
    || ! grep -q "convection *no;" "${physics_dir}/constant/fluidProperties" \
    || ! grep -q "^nu .* 0\.01;" "${physics_dir}/constant/transportProperties" \
    || ! grep -q "pc_type physics;" "${physics_dir}/system/fvSolution"
then
    echo "FAIL: physics preconditioner: the Stokes case did not run;" \
        "see ${physics_dir}/${ALLRUN_LOGFILE}"
    failures=$((failures + 1))
else
    krylov=$(awk '/Linear solve converged/ {n += $NF; s++}
        END {print (s >= 10 ? n : "")}' "${physics_log}")
    if [[ -n "${krylov}" ]] && (( krylov <= PHYSICS_KRYLOV_MAX )); then
        echo "PASS: physics preconditioner: ${krylov} Krylov iterations"
    else
        echo "FAIL: physics preconditioner: '${krylov}' Krylov iterations," \
            "more than ${PHYSICS_KRYLOV_MAX}"
        failures=$((failures + 1))
    fi
    if [ "$CHECK_ONLY" = false ]; then
        ( cd "${physics_dir}" && ./Allclean > /dev/null 2>&1 ) || true
    fi
fi

if [ "$CHECK_ONLY" = false ]; then
    ( cd "${CASE_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
fi

echo
if (( failures == 0 )); then
    echo "============================================================"
    echo "Regression test PASSED"
    echo "============================================================"
    exit 0
else
    echo "============================================================"
    echo "Regression test FAILED (${failures} checks)"
    echo "============================================================"
    exit 1
fi
