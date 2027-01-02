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
# annularPlate regression test
# Checks the transverse deflection on the free outer edge of the default
# clampedInner configuration, written to the finite area field w.
# ============================================================

# The 16 x 152 mesh overpredicts the exact free-edge deflection of 7.503e-6 m
# by about 0.7%; the band allows a 1% drift either side of the recorded value
WF_MIN=7.48e-6
WF_MAX=7.63e-6

# The value recorded on OpenFOAM.com v2606, written to eight figures. The
# segregated solver converges to a relative residual of 1e-8, so a round-off
# difference on another machine moves the last figures only
REF_MAX_W=7.5544528e-06
REF_REL_TOL=1e-4

PATCH="outer"
ALLRUN_LOGFILE="log.Allrun"

echo "============================================================"
echo "annularPlate regression test"
echo "Max w on patch ${PATCH} in [${WF_MIN}, ${WF_MAX}]"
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

# The largest value in the nonuniform value list of the patch
max_w=$(awk -v patch="${PATCH}" '
    BEGIN {inpatch=0; inlist=0; max=""}
    $1 == patch {inpatch=1; next}
    inpatch && /^[[:space:]]*}/ {inpatch=0; inlist=0; next}
    inpatch && /^\($/ {inlist=1; next}
    inpatch && /^\)$/ {inlist=0; next}
    inpatch && inlist && $1 ~ /^-?[0-9.]+([eE][-+]?[0-9]+)?$/ {
        if (max == "" || $1 > max) {
            max = $1
        }
    }
    END {print max}
' "${field_file}")

if [[ -z "${max_w}" ]]; then
    echo "FAIL: Could not extract max w on patch ${PATCH}"
    exit 1
fi

failures=0

if awk "BEGIN {exit !(${max_w} >= ${WF_MIN} && ${max_w} <= ${WF_MAX})}"; then
    printf "PASS: Max w on patch %s = %.6g\n" "${PATCH}" "${max_w}"
else
    printf "FAIL: Max w on patch %s = %.6g\n" "${PATCH}" "${max_w}"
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
# Two coarse 8 x 76 cases with "coupled yes;" and the load p = p0 cos(phi)
# of the clampedInnerCosineLoad configuration: one with the default free
# edge condition of the coupled solver and one with
# "strongFreeEdgeMoment no;", the condition of the segregated solver. They
# exercise the curvature terms of the free edge and the utility that writes
# the load.
# The references are recorded from the coupled solver on OpenFOAM.com v2606.
# The coupled solver requires solids4foam compiled with PETSc.
# ============================================================

COUPLED_REL_TOL=1e-4
REF_COUPLED=7.4474033e-06
REF_EXTRAPOLATED=7.5010385e-06

# Largest value in the nonuniform value list of the patch in a field file
patch_max() {
    awk -v patch="${PATCH}" '
        BEGIN {inpatch=0; inlist=0; max=""}
        $1 == patch {inpatch=1; next}
        inpatch && /^[[:space:]]*}/ {inpatch=0; inlist=0; next}
        inpatch && /^\($/ {inlist=1; next}
        inpatch && /^\)$/ {inlist=0; next}
        inpatch && inlist && $1 ~ /^-?[0-9.]+([eE][-+]?[0-9]+)?$/ {
            if (max == "" || $1 > max) {
                max = $1
            }
        }
        END {print max}
    ' "$1"
}

# Apply a sed expression to a file, portably
edit_file() {
    sed -e "$2" "$1" > "$1.tmp" && mv "$1.tmp" "$1"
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
    edit_file "${d}/constant/solidProperties" \
        's/^\([[:space:]]*coupled[[:space:]]*\)no;/\1yes;/'
    edit_file "${d}/system/blockMeshDict" 's/(16 38 1)/(8 19 1)/'
}

# Compare the largest deflection on the patch with a reference
check_coupled_value() {
    local label="$1"
    local field_file="$2"
    local ref="$3"
    local value=""

    if [[ -f "${field_file}" ]]; then
        value=$(patch_max "${field_file}")
    fi

    if [[ -n "${value}" ]] && awk "BEGIN {d = ${value} - ${ref};
        if (d < 0) d = -d; exit !(d <= ${COUPLED_REL_TOL} * ${ref})}"
    then
        printf "PASS: %s: max w matches the reference (%.8g vs %.8g)\n" \
            "${label}" "${value}" "${ref}"
    else
        printf "FAIL: %s: max w differs from the reference (%s vs %.8g)\n" \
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
            && ./Allrun clampedInnerCosineLoad > "${ALLRUN_LOGFILE}" 2>&1 ) \
            || true
        prepare_coupled_case "${EXTRAPOLATED_DIR}"
        use_extrapolated_edge "${EXTRAPOLATED_DIR}"
        ( cd "${EXTRAPOLATED_DIR}" \
            && ./Allrun clampedInnerCosineLoad > "${ALLRUN_LOGFILE}" 2>&1 ) \
            || true
    fi

    check_coupled_value "coupled, cosine load" \
        "${COUPLED_DIR}/1/finite-area/w" "${REF_COUPLED}"
    check_coupled_value "coupled, cosine load, extrapolated edge" \
        "${EXTRAPOLATED_DIR}/1/finite-area/w" "${REF_EXTRAPOLATED}"

    check_coupled_converged "coupled, cosine load" "${COUPLED_DIR}"
    check_coupled_converged "coupled, cosine load, extrapolated edge" \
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
