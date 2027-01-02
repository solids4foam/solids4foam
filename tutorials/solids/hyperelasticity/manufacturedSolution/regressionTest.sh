#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

# Regression test for the manufacturedSolution tutorial: runs the default
# coarse case in the steady and dynamic modes with the segregated and PETSc
# SNES approaches and checks the final displacement and stress L2 errors
# against the manufactured solution (tolerances from OpenFOAM.com v2412).
# Dynamic case use default time scheme - backward.

STEADY_DISP_TOL=1.5e-3
STEADY_STRESS_TOL=1.8e4

DYNAMIC_DISP_TOL=2.0e-3
DYNAMIC_STRESS_TOL=1.9e4

# The three high-order reconstructions (cubic) share the same tolerances
STEADY_HIGH_ORDER_DISP_TOL=8e-5
STEADY_HIGH_ORDER_STRESS_TOL=1e3

# The dynamic high-order cases start from the exact history, and their
# inertia term is the cell average of the reconstructed acceleration. Their
# largest errors, movingLeastSquares on OpenFOAM.org 9 and foam-extend 4.1,
# are 2.10e-4 m and 965 Pa. With the acceleration at the cell centres they
# would be about 3.2e-4 m, above the tolerance
DYNAMIC_HIGH_ORDER_DISP_TOL=2.5e-4
DYNAMIC_HIGH_ORDER_STRESS_TOL=1.1e3

# Mixed displacement-pressure approach, nearly incompressible, dynamic mode: a
# four times smaller time step changes the stress L2 error by at most this
# fraction. With timeStepIndependentPressureStabilisation the change is 0.033
# on OpenFOAM.com v2512, OpenFOAM.org 9 and foam-extend 4.1. Without it, the
# change is 0.27
PRESSURE_DT_TOL=0.1

# The stress L2 errors [Pa] for the two time steps [s], from OpenFOAM.com
# v2512, and their relative tolerance. OpenFOAM.org 9 and foam-extend 4.1
# differ from them by less than 0.03%. The errors rise by at least 11% if the
# pressure stabilisation is halved and by at least 24% if it is doubled
PRESSURE_DELTA_T=(0.0025 0.000625)
PRESSURE_STRESS_REF=(37760 38990)
PRESSURE_STRESS_REL_TOL=0.05

APPROACHES=(
    segregated
    petscSnes
    highOrder-movingLeastSquares
    highOrder-kExactLeastSquares
    highOrder-pointLeastSquares
)
MODES=(steady dynamic)

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

export DYLD_LIBRARY_PATH="${DYLD_LIBRARY_PATH:-}"
: "${FOAM_LD_LIBRARY_PATH:=}"
source solids4FoamScripts.sh

CHECK_ONLY=false
for arg in "$@"; do
    case "$arg" in
        --check-only|--no-run) CHECK_ONLY=true ;;
    esac
done

check_log_message()
{
    local message="$1"

    if ! grep -Fq "$message" "$SOLVER_LOG"; then
        echo "FAIL: expected '$message' in $SOLVER_LOG"
        return 1
    fi
}

extract_norm()
{
    local marker="$1"
    local column="$2"
    grep -A2 "$marker" "$SOLVER_LOG" | tail -n 1 | awk -v col="$column" '{print $col}'
}

check_tolerance()
{
    local label="$1"
    local value="$2"
    local tolerance="$3"

    if [[ ! "$value" =~ ^[0-9]+([.][0-9]*)?([eE][-+]?[0-9]+)?$ ]]; then
        echo "FAIL: $label has missing or invalid value '$value'"
        return 1
    fi

    # Errors must be positive: zero indicates a degenerate comparison
    if awk "BEGIN {exit !($value > 0 && $value <= $tolerance)}"; then
        printf 'PASS: %s = %.8g\n' "$label" "$value"
    else
        printf 'FAIL: %s = %.8g, expected in (0, %g]\n' \
            "$label" "$value" "$tolerance"
        return 1
    fi
}

# Copy the tutorial, without results, to a new directory
copy_case()
{
    local case_dir="$1"

    rm -rf "$case_dir"
    mkdir -p "$case_dir"
    for item in "$SCRIPT_DIR"/*; do
        name=$(basename "$item")
        case "$name" in
            regressionTests|verification|docs|postProcessing|processor*|log.*|[1-9]*) continue ;;
        esac
        cp -a "$item" "$case_dir/"
    done
    rm -rf "$case_dir/src/lnInclude" "$case_dir/constant/polyMesh"
}

# Replace the value of a top-level dictionary entry, which must be there once
set_entry()
{
    local file="$1"
    local key="$2"
    local value="$3"

    sed -i.bak "s/^$key[[:space:]].*;/$key $value;/" "$file"
    if [[ "$(grep -cFx "$key $value;" "$file")" != 1 ]]; then
        echo "FAIL: could not set $key to $value in $file"
        return 1
    fi
}

failures=0
for mode in "${MODES[@]}"; do
    for approach in "${APPROACHES[@]}"; do
        if [[ "$approach" != "segregated" && -z "${PETSC_DIR:-}" ]]; then
            echo "SKIP: $approach requires PETSc"
            continue
        fi

        CASE_DIR="$SCRIPT_DIR/regressionTests/$mode-$approach"

        if [[ "$CHECK_ONLY" == false ]]; then
            copy_case "$CASE_DIR"
            (cd "$CASE_DIR" && ./Allclean > /dev/null 2>&1 \
                && ./Allrun "$mode" "$approach" > log.Allrun 2>&1)
        fi

        SOLVER_LOG="$CASE_DIR/log.solids4Foam"
        if [[ ! -f "$SOLVER_LOG" ]] || ! grep -q '^End' "$SOLVER_LOG"; then
            echo "FAIL: missing or incomplete solver log: $SOLVER_LOG"
            failures=$((failures + 1))
            continue
        fi
        if grep -q 'DIVERGED_' "$SOLVER_LOG"; then
            echo "FAIL: $mode $approach did not converge"
            failures=$((failures + 1))
            continue
        fi

        displacement_l2=$(extract_norm "Writing DDifference field" 3)
        stress_l2=$(extract_norm "Writing sigmaDifference field" 3)

        echo
        echo "Checking $mode ($approach)"
        if [[ "$approach" == highOrder-* ]]; then
            check_log_message 'Using volume-averaged manufactured body force' || failures=$((failures + 1))
            if [[ "$approach" == "highOrder-kExactLeastSquares" ]]; then
                check_log_message 'Using cell-average analytical displacement' || failures=$((failures + 1))
            fi
            if [[ "$mode" == "steady" ]]; then
                disp_tol="$STEADY_HIGH_ORDER_DISP_TOL"
                stress_tol="$STEADY_HIGH_ORDER_STRESS_TOL"
            else
                disp_tol="$DYNAMIC_HIGH_ORDER_DISP_TOL"
                stress_tol="$DYNAMIC_HIGH_ORDER_STRESS_TOL"
            fi
        elif [[ "$mode" == "steady" ]]; then
            disp_tol="$STEADY_DISP_TOL"
            stress_tol="$STEADY_STRESS_TOL"
        else
            disp_tol="$DYNAMIC_DISP_TOL"
            stress_tol="$DYNAMIC_STRESS_TOL"
        fi
        check_tolerance "displacement L2" "$displacement_l2" "$disp_tol" || failures=$((failures + 1))
        check_tolerance "stress L2" "$stress_l2" "$stress_tol" || failures=$((failures + 1))
    done
done

# The pressure stabilisation of the mixed approach must not depend on the time
# step (timeStepIndependentPressureStabilisation)
if [[ -z "${PETSC_DIR:-}" ]]; then
    echo "SKIP: petscSnesPressure requires PETSc"
else
    echo
    echo "Checking dynamic (petscSnesPressure) with two time steps"
    pressure_stress=()
    for i in 0 1; do
        delta_t="${PRESSURE_DELTA_T[$i]}"
        CASE_DIR="$SCRIPT_DIR/regressionTests/dynamic-petscSnesPressure-$delta_t"
        if [[ "$CHECK_ONLY" == false ]]; then
            copy_case "$CASE_DIR"
            properties="$CASE_DIR/constant/neoHookeanManufacturedSolutionProperties.dynamic"
            # Nearly incompressible, at small strain. A case without these
            # entries would test something else
            if ! set_entry "$properties" nu 0.49 \
                || ! set_entry "$properties" a "(0.004 0.003 0.002)" \
                || ! set_entry "$CASE_DIR/system/controlDict.dynamic" \
                    deltaT "$delta_t"
            then
                failures=$((failures + 1))
                continue
            fi
            (cd "$CASE_DIR" && ./Allclean > /dev/null 2>&1 \
                && ./Allrun dynamic petscSnesPressure > log.Allrun 2>&1) || true
        fi

        SOLVER_LOG="$CASE_DIR/log.solids4Foam"
        if [[ ! -f "$SOLVER_LOG" ]] || ! grep -q '^End' "$SOLVER_LOG" \
            || grep -q 'DIVERGED_' "$SOLVER_LOG"; then
            echo "FAIL: incomplete or unconverged solver log: $SOLVER_LOG"
            failures=$((failures + 1))
            continue
        fi

        stress_l2=$(extract_norm "Writing sigmaDifference field" 3)
        pressure_stress+=("$stress_l2")
        if awk -v v="$stress_l2" -v ref="${PRESSURE_STRESS_REF[$i]}" \
            -v tol="$PRESSURE_STRESS_REL_TOL" 'BEGIN {
                d = (v > ref ? v - ref : ref - v)/ref
                exit !(v + 0 > 0 && d <= tol)
            }'; then
            verdict=PASS
        else
            verdict=FAIL
            failures=$((failures + 1))
        fi
        echo "$verdict: deltaT = $delta_t: stress L2 = $stress_l2, expected" \
            "${PRESSURE_STRESS_REF[$i]} within a fraction $PRESSURE_STRESS_REL_TOL"
    done

    if ((${#pressure_stress[@]} == 2)); then
        # Two valid errors, whose relative difference is within the tolerance
        if awk -v a="${pressure_stress[0]}" -v b="${pressure_stress[1]}" \
            -v tol="$PRESSURE_DT_TOL" 'BEGIN {
                if (!(a + 0 > 0 && b + 0 > 0)) exit 1
                change = (b > a ? b - a : a - b)/a
                printf "change with the time step: %.3g, at most %g\n", \
                    change, tol
                exit !(change <= tol)
            }'; then
            echo "PASS: the stress error does not depend on the time step"
        else
            echo "FAIL: the stress error depends on the time step, or is invalid"
            failures=$((failures + 1))
        fi
    fi
fi

if ((failures)); then
    echo "Regression test FAILED ($failures checks)"
    exit 1
fi

echo "Regression test PASSED"
