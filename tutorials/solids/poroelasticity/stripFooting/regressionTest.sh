#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
CASE_DIR="${REGRESSION_ROOT}/main"
SOLIDS4FOAM_SCRIPTS="${SCRIPT_DIR}/../../../../applications/scripts/solids4FoamScripts.sh"

if [[ -f "${SOLIDS4FOAM_SCRIPTS}" ]]; then
    source "${SOLIDS4FOAM_SCRIPTS}"
fi

# GNU sed, for the in-place edits below
solids4Foam::requireGnuSed

# ============================================================
# stripFooting regression test
#
# Bearing capacity of a strip footing, poroMechanicalLaw over
# linearElasticMohrCoulombPlastic. The bands below are wide
# enough to be about the physics rather than about round-off:
# the case must reach failure, so the strain has to be well
# into the plastic range, and the excess pore pressure has to
# be of the right order.
# ============================================================

EPS_MIN=0.012
EPS_MAX=0.021
P_MIN=5.0e4
P_MAX=9.0e4

# The final D, as the max and mean component magnitude of the field written
# to fourteen figures, per fork. This is the case that exercises the
# Mohr-Coulomb return mapping and the history it carries, over thirty-eight
# steps, underneath the poro composite. The framework first reproduced the D
# field of the removed legacy mechanicalModel (mcl-stage8-coverage, c3a92b3d)
# exactly, in every one of those figures. The values were then re-recorded
# when poroLinearGeometry started to impose the boundary traction on the
# complete face traction, stabilisation included (#578): the stabilisation
# flux is replaced by the prescribed load on the solidTraction patches, and
# its shear part is removed on the symmetry and fixedDisplacementZeroShear
# patches, which moved D by about 1e-4 relative (1.5e-3 on foam-extend), and
# again when the gradient scheme for D changed from pointCellsLeastSquares to
# leastSquaresS4f on every fork (#572), which moved the max by 2.9e-3 on
# OpenFOAM and 4.8e-3 on foam-extend. The forks still differ by 2.8%, so the
# gradient scheme is not the cause of that difference. These are recorded
# numbers, though, and another compiler, CPU or MPI build moves an
# iterative solution by round-off at the solver tolerance: CI measures up to
# 3e-8 relative against values recorded on macOS. The tolerance, 1e-6 of the
# largest value, allows for that, and is ten times below the 1e-5 that a
# 0.001% change in a material constant makes. The foam-extend values are from
# CI. There the outer loop meets rTol in the first 28 steps, after 178 to 226
# correctors, while on OpenFOAM every step runs to nCorrectors
case "$(solids4Foam::foamFlavour)" in
    com)
        REF_D_MAX=0.045770922675108
        REF_D_MEAN=0.00580922152343056
        ;;
    org)
        REF_D_MAX=0.045770922675108
        REF_D_MEAN=0.00580922152343057
        ;;
    foamextend)
        REF_D_MAX=0.047041394250644
        REF_D_MEAN=0.00602768186877551
        ;;
esac
REF_D_REL_TOL=1e-6

SOLVER_LOGFILE="log.solids4Foam"
ALLRUN_LOGFILE="log.Allrun"

echo "============================================================"
echo "stripFooting regression test"
echo "Max epsilonEq in [${EPS_MIN}, ${EPS_MAX}]"
echo "Max |p|       in [${P_MIN}, ${P_MAX}]"
echo "Plus the comparison with the reference"
echo "============================================================"
echo

prepare_case() {
    local dir="$1"

    rm -rf "${dir}"
    mkdir -p "${dir}"

    local item base_item
    for item in "${SCRIPT_DIR}"/*; do
        base_item=$(basename "${item}")
        if [[ "${base_item}" == "regressionTests" ]]; then
            continue
        fi
        cp -a "${item}" "${dir}/"
    done

    # Enough digits that a comparison is about the solution rather than about
    # the last figure written
    if grep -q "^writePrecision" "${dir}/system/controlDict"; then
        "${SOLIDS4FOAM_SED}" -i 's|^writePrecision.*|writePrecision  14;|' \
            "${dir}/system/controlDict"
    else
        echo "writePrecision  14;" >> "${dir}/system/controlDict"
    fi
}

max_abs_field() {
    # Largest magnitude of any component of a field's internal values
    awk '
        function abs(x) { return x < 0 ? -x : x }
        /^internalField/ { inField = 1 }
        inField && /^\(/ { inList = 1; next }
        inList && /^\)/ { inList = 0 }
        inList {
            gsub(/[()]/, "")
            for (i = 1; i <= NF; i++)
            {
                v = abs($i); if (v > m) m = v
            }
        }
        END { printf "%.10g\n", m }
    ' "$1"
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
    ( cd "${CASE_DIR}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 )
else
    echo "Running in check-only mode: skipping Allrun"
fi

if solids4Foam::regressionCaseSkipped "${CASE_DIR}/${ALLRUN_LOGFILE}"; then
    echo "Skipping regression checks because the tutorial skipped here"
    exit 0
fi

# The case against the removed legacy model
check_against_reference() {
    if ! grep -q "Selecting mechanical constitutive law" \
        "${CASE_DIR}/${SOLVER_LOGFILE}"
    then
        echo "FAIL: the case constructed no mechanical constitutive law"
        return 1
    fi

    local t end_time
    t=$(solids4Foam::latestTime "${CASE_DIR}")
    end_time=$(sed -n 's/^endTime[[:space:]]*\([^;]*\);.*/\1/p' \
        "${CASE_DIR}/system/controlDict")

    if [[ -z "${t}" || -z "${end_time}" ]] \
        || ! awk "BEGIN {exit !((${t} - ${end_time})^2 <= 1e-20)}"
    then
        echo "FAIL: the case stopped at '${t}', not at the end time '${end_time}'"
        return 1
    fi

    solids4Foam::checkFieldNorms "D at t = ${t}" "${CASE_DIR}/${t}/D" \
        "${REF_D_MAX}" "${REF_D_MEAN}" "${REF_D_REL_TOL}"
}

epsilon=$(grep "Max epsilonEq" "${CASE_DIR}/${SOLVER_LOGFILE}" 2>/dev/null \
    | tail -n 1 | awk '{print $NF}' || true)

latest=$(solids4Foam::latestTime "${CASE_DIR}")

if [[ -z "${epsilon}" || -z "${latest}" ]]; then
    echo "FAIL: could not extract the regression quantities"
    exit 1
fi

pressure=$(max_abs_field "${CASE_DIR}/${latest}/porePressure")

failures=0

if awk "BEGIN {exit !(${epsilon} >= ${EPS_MIN} && ${epsilon} <= ${EPS_MAX})}"
then
    printf "PASS: Max epsilonEq = %.6g\n" "${epsilon}"
else
    printf "FAIL: Max epsilonEq = %.6g\n" "${epsilon}"
    failures=$((failures + 1))
fi

if awk "BEGIN {exit !(${pressure} >= ${P_MIN} && ${pressure} <= ${P_MAX})}"
then
    printf "PASS: Max |p| = %.6g\n" "${pressure}"
else
    printf "FAIL: Max |p| = %.6g\n" "${pressure}"
    failures=$((failures + 1))
fi

if ! check_against_reference; then
    failures=$((failures + 1))
fi

# Restart, through a composite law
#
# This is the only case where restarting exercises a law that owns history AND
# hands a child state to a sub-law that owns its own. poroMechanicalLaw keeps
# the effective stress; the Mohr-Coulomb law beneath it keeps the stress
# variation its trial stress is built on. A restart that walked only the top
# level would restore the first and quietly lose the second, and the run would
# continue and be wrong rather than stop.
#
# The third check is what makes the other two mean something: deleting the
# CHILD's file alone has to stop the run. Without it this would only show that
# two runs agree, not that they agree because the child's history came back
run_restart_test() {
    local d="${REGRESSION_ROOT}/restart"
    local g="${REGRESSION_ROOT}/restartMissingChild"

    prepare_case "${d}"
    "${SOLIDS4FOAM_SED}" -i \
        's|^\( *\)nCorrectors|\1restart yes;\n\1nCorrectors|' \
        "${d}/constant/solidProperties"
    "${SOLIDS4FOAM_SED}" -i 's/^writePrecision.*/writePrecision  14;/' "${d}/system/controlDict"
    "${SOLIDS4FOAM_SED}" -i 's/^endTime         0.38;/endTime         0.2;/' "${d}/system/controlDict"

    ( cd "${d}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 ) || {
        echo "FAIL: restart: the first leg did not run"
        return 1
    }

    # The child's history must actually be on disk, under a name that says
    # which sub-law owns it
    if ! ls "${d}"/0.2/*IntegrationPointTopology_effectiveStressMechanicalLaw_deltaSigma > /dev/null 2>&1
    then
        echo "FAIL: restart: the sub-law's history was not written"
        return 1
    fi
    echo "PASS: restart: the sub-law's history is written under its own name"

    # Negative control, on the child specifically
    rm -rf "${g}"; cp -a "${d}" "${g}"
    rm -f "${g}"/0.2/*IntegrationPointTopology_effectiveStressMechanicalLaw_*
    "${SOLIDS4FOAM_SED}" -i \
        's/^startFrom       startTime;/startFrom       latestTime;/; s/^endTime         0.2;/endTime         0.38;/' \
        "${g}/system/controlDict"

    if ( cd "${g}" && solids4Foam > log.solids4Foam 2>&1 ); then
        echo "FAIL: restart: continued without the sub-law's history"
        return 1
    fi

    if grep -q "effectiveStressMechanicalLaw.*is not there" \
        "${g}/log.solids4Foam"
    then
        echo "PASS: restart: refuses when the sub-law's history is missing"
    else
        echo "FAIL: restart: stopped, but not for the missing child history"
        return 1
    fi

    # The restart itself
    "${SOLIDS4FOAM_SED}" -i \
        's/^startFrom       startTime;/startFrom       latestTime;/; s/^endTime         0.2;/endTime         0.38;/' \
        "${d}/system/controlDict"
    mv "${d}/${SOLVER_LOGFILE}" "${d}/log.solids4Foam.firstLeg"

    if ! ( cd "${d}" && solids4Foam > "${SOLVER_LOGFILE}" 2>&1 ); then
        echo "FAIL: restart: the continued run did not finish"
        grep -m1 "FOAM FATAL" -A4 "${d}/${SOLVER_LOGFILE}" || true
        return 1
    fi

    local eps
    eps=$(grep "Max epsilonEq" "${d}/${SOLVER_LOGFILE}" | tail -n 1 \
        | awk '{print $NF}')

    if [[ -z "${eps}" || -z "${epsilon}" ]]; then
        echo "SKIP: restart: could not extract the comparison quantities"
        return 0
    fi

    # The tolerance is about round-off, not about the restored state. No step
    # of this case converges: each stops at nCorrectors with a relative
    # residual near 3e-4. The restarted run follows the continuous one to
    # 1e-14 in D for fourteen steps, and then the two part abruptly within the
    # unconverged iterations of a single step, to 1e-6 in D, which moves the
    # final Max epsilonEq by about 2e-6. The previous assembly also left the
    # restarted D 2e-7 from the continuous one after its first step
    if awk "BEGIN {exit !(($epsilon - $eps)^2 <= (1e-5*$epsilon)^2)}"; then
        printf "PASS: restart through the composite reproduces the run (%.8g vs %.8g)\n" \
            "$epsilon" "$eps"
    else
        printf "FAIL: restart through the composite differs (%.8g vs %.8g)\n" \
            "$epsilon" "$eps"
        return 1
    fi

    return 0
}

if [ "$CHECK_ONLY" = false ] && ! run_restart_test; then
    failures=$((failures + 1))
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
