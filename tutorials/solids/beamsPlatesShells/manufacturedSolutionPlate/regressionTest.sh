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

# ============================================================
# manufacturedSolutionPlate regression test
# Checks the largest transverse deflection of the default hex mesh against
# the value recorded from the segregated solver, written to the finite area
# field w. The exact largest deflection of the manufactured solution is
# 0.05 m on the free edge and 0.0494 m at the cell centres of the 50 x 50
# mesh nearest to it, where the solver gives 0.0498 m.
# ============================================================

# Band of 1% either side of the recorded value
W_MIN=4.93e-2
W_MAX=5.03e-2

# The value recorded on OpenFOAM.com v2606, written to eight figures. The
# segregated solver converges to a relative residual of 1e-8, so a round-off
# difference on another machine moves the last figures only
REF_MAX_W=0.049839989
REF_REL_TOL=1e-4

ALLRUN_LOGFILE="log.Allrun"

echo "============================================================"
echo "manufacturedSolutionPlate regression test"
echo "Max |w| over the cells in [${W_MIN}, ${W_MAX}]"
echo "============================================================"
echo

prepare_case() {
    local d="$1"
    rm -rf "${d}"
    mkdir -p "${d}"

    for item in "${SCRIPT_DIR}"/*; do
        base_item=$(basename "${item}")
        if [[ "${base_item}" == "regressionTests" || "${base_item}" == "verification" ]]; then
            continue
        fi
        cp -a "${item}" "${d}/"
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

field_file="${CASE_DIR}/1/finite-area/w"
if [[ ! -f "${field_file}" ]]; then
    echo "FAIL: Could not find the finite area field w"
    exit 1
fi

# The largest magnitude in the nonuniform internalField list
max_w=$(awk '
    BEGIN {infield=0; inlist=0; max=""}
    /^internalField/ {infield=1; next}
    infield && /^\($/ {inlist=1; next}
    infield && inlist && /^\)$/ {exit}
    infield && inlist && $1 ~ /^-?[0-9.]+([eE][-+]?[0-9]+)?$/ {
        v = ($1 < 0) ? -$1 : $1
        if (max == "" || v > max) {
            max = v
        }
    }
    END {print max}
' "${field_file}")

if [[ -z "${max_w}" ]]; then
    echo "FAIL: Could not extract max |w| from ${field_file}"
    exit 1
fi

failures=0

if awk "BEGIN {exit !(${max_w} >= ${W_MIN} && ${max_w} <= ${W_MAX})}"; then
    printf "PASS: Max |w| = %.6g\n" "${max_w}"
else
    printf "FAIL: Max |w| = %.6g\n" "${max_w}"
    failures=$((failures + 1))
fi

if awk "BEGIN {d = ${max_w} - ${REF_MAX_W}; if (d < 0) d = -d;
               exit !(d <= ${REF_REL_TOL} * ${REF_MAX_W})}"
then
    printf "PASS: Max w matches the reference (%.8g vs %.8g)\n" \
        "${max_w}" "${REF_MAX_W}"
else
    printf "FAIL: Max w differs from the reference (%.8g vs %.8g)\n" \
        "${max_w}" "${REF_MAX_W}"
    failures=$((failures + 1))
fi

solver_log=$(find "${CASE_DIR}" -name 'log.solids4Foam' | tail -n 1)

if [[ -n "${solver_log}" ]] \
    && grep -q "Converged - M and w tolerances met" "${solver_log}" \
    && ! grep -q "Maximum iterations reached\|Diverged" "${solver_log}"
then
    echo "PASS: the correctors converged"
else
    echo "FAIL: the solver log shows no converged correctors"
    failures=$((failures + 1))
fi

if [ "$CHECK_ONLY" = false ]; then
    ( cd "${CASE_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
fi

# ============================================================
# Block-coupled solver
# Two coarse 25 x 25 cases with "coupled yes;" on the skewHex mesh: one with
# the default free edge condition of the coupled solver and one with
# "strongFreeEdgeMoment no;", the condition of the segregated solver, which
# exercises the deferred non-orthogonal correction of the clamped and free
# edges. The references are recorded from the coupled solver on OpenFOAM.com
# v2606. The condition of the segregated solver does not converge on this
# mesh: its recorded value is about 10% above the exact one, and the test
# checks only that it does not change.
# The coupled solver requires solids4foam compiled with PETSc.
# ============================================================

COUPLED_REL_TOL=1e-4
REF_COUPLED=0.049024
REF_EXTRAPOLATED=0.054285169

# Largest magnitude in the nonuniform internalField list of a field file
field_max() {
    awk '
        BEGIN {infield=0; inlist=0; max=""}
        /^internalField/ {infield=1; next}
        infield && /^\($/ {inlist=1; next}
        infield && inlist && /^\)$/ {exit}
        infield && inlist && $1 ~ /^-?[0-9.]+([eE][-+]?[0-9]+)?$/ {
            v = ($1 < 0) ? -$1 : $1
            if (max == "" || v > max) {
                max = v
            }
        }
        END {print max}
    ' "$1"
}

# Apply a sed expression to a file, portably
edit_file() {
    sed -e "$2" "$1" > "$1.tmp" && mv "$1.tmp" "$1"
}

# Set a switch of the solver dictionary to yes
set_switch() {
    edit_file "$1/constant/solidProperties" \
        "s/^\([[:space:]]*$2[[:space:]]*\)no;/\1yes;/"
}

# Select the extrapolated edge displacement on the free edges, which is the
# condition of the segregated solver, instead of the default condition of the
# coupled solver
use_extrapolated_edge() {
    edit_file "$1/constant/solidProperties" \
        's|^\([[:space:]]*\)// \(strongFreeEdgeMoment[[:space:]]*no;\)|\1\2|'
}

# Copy of the tutorial on the coarse mesh with the coupled solver
prepare_coupled_case() {
    local d="$1"

    prepare_case "${d}"
    ( cd "${d}" && ./Allclean > /dev/null 2>&1 ) || true
    set_switch "${d}" coupled
    edit_file "${d}/system/blockMeshDict" 's/(50 50 1)/(25 25 1)/'
}

# Compare the largest deflection with a reference
check_coupled_value() {
    local label="$1"
    local field_file="$2"
    local ref="$3"
    local value=""

    if [[ -f "${field_file}" ]]; then
        value=$(field_max "${field_file}")
    fi

    if [[ -n "${value}" ]] && awk "BEGIN {d = ${value} - ${ref};
        if (d < 0) d = -d; exit !(d <= ${COUPLED_REL_TOL} * ${ref})}"
    then
        printf "PASS: %s: max |w| matches the reference (%.8g vs %.8g)\n" \
            "${label}" "${value}" "${ref}"
    else
        printf "FAIL: %s: max |w| differs from the reference (%s vs %.8g)\n" \
            "${label}" "${value:-none}" "${ref}"
        failures=$((failures + 1))
    fi
}

# The coupled solver must have met its tolerances; with stopOnError no a run
# also completes when it reaches nCorrectors or diverges
check_coupled_converged() {
    local label="$1"
    local solver_log="$2/log.solids4Foam"

    if [[ -f "${solver_log}" ]] \
        && grep -q "Converged - M and w tolerances met" "${solver_log}" \
        && ! grep -q "Maximum iterations reached\|Diverged" "${solver_log}"
    then
        echo "PASS: ${label}: the coupled iterations converged"
    else
        echo "FAIL: ${label}: the coupled iterations did not converge"
        failures=$((failures + 1))
    fi
}

echo
if [[ -z "${PETSC_DIR:-}" ]]; then
    echo "Skipping the coupled solver checks as PETSc is not installed"
else
    COUPLED_DIR="${REGRESSION_ROOT}/coupled"
    EXTRAPOLATED_DIR="${REGRESSION_ROOT}/coupledExtrapolated"

    if [ "$CHECK_ONLY" = false ]; then
        prepare_coupled_case "${COUPLED_DIR}"
        ( cd "${COUPLED_DIR}" \
            && ./Allrun skewHex > "${ALLRUN_LOGFILE}" 2>&1 ) || true
        prepare_coupled_case "${EXTRAPOLATED_DIR}"
        use_extrapolated_edge "${EXTRAPOLATED_DIR}"
        ( cd "${EXTRAPOLATED_DIR}" \
            && ./Allrun skewHex > "${ALLRUN_LOGFILE}" 2>&1 ) || true
    fi

    check_coupled_value "coupled, skewHex" \
        "${COUPLED_DIR}/1/finite-area/w" "${REF_COUPLED}"
    check_coupled_value "coupled, skewHex, extrapolated edge" \
        "${EXTRAPOLATED_DIR}/1/finite-area/w" "${REF_EXTRAPOLATED}"

    check_coupled_converged "coupled, skewHex" "${COUPLED_DIR}"
    check_coupled_converged "coupled, skewHex, extrapolated edge" \
        "${EXTRAPOLATED_DIR}"

    if [ "$CHECK_ONLY" = false ]; then
        ( cd "${COUPLED_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
        ( cd "${EXTRAPOLATED_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
    fi
fi

echo
if (( failures == 0 )); then
    echo "============================================================"
    if [[ -z "${PETSC_DIR:-}" ]]; then
        echo "Regression test PASSED (coupled solver checks skipped)"
    else
        echo "Regression test PASSED"
    fi
    echo "============================================================"
    exit 0
else
    echo "============================================================"
    echo "Regression test FAILED (${failures} checks)"
    echo "============================================================"
    exit 1
fi
