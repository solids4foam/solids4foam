#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

# Usage: ./regressionTest.sh [--check-only]
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
CASE_DIR="$SCRIPT_DIR/regressionTests/main"
CHECK_ONLY=false
for arg in "$@"; do
    case "$arg" in
        --check-only|--no-run) CHECK_ONLY=true ;;
        *) echo "Unknown option $arg"; exit 1 ;;
    esac
done

source solids4FoamScripts.sh

# A skip where the application is not built, and a failure in CI, where it
# always is
solids4Foam::requireTestApp Test-stabilisationFourierCheck \
    || exit $(( $? - 1 ))

if [[ "$CHECK_ONLY" == false ]]; then
    rm -rf "$CASE_DIR"
    mkdir -p "$CASE_DIR"
    for item in "$SCRIPT_DIR"/*; do
        name=$(basename "$item")
        case "$name" in
            regressionTests|postProcessing|log.*) continue ;;
        esac
        cp -a "$item" "$CASE_DIR/"
    done
    (cd "$CASE_DIR" && ./Allrun > log.Allrun 2>&1) || true
fi

if solids4Foam::regressionCaseSkipped "$CASE_DIR/log.Allrun"; then
    echo "SKIP: Test-stabilisationFourierCheck is not supported in this OpenFOAM flavour"
    exit 0
fi

failures=0
SOLVER_LOG="$CASE_DIR/log.Test-stabilisationFourierCheck.N16"
# The application compares every measured eigenvalue with its analytical
# symbol, and the equivalent operator pairs with each other, and counts the
# failures. The number of checks is that of the models, modes and pairs in the
# dictionary, so that a shortened list does not pass unnoticed: 7 models and
# 3 pairs on 8 modes in 2-D, and on 9 modes in 3-D
N_CHECKS=80
N_CHECKS_3D=90
nPassed=$(grep -c ' PASS$' "$SOLVER_LOG" 2>/dev/null || true)
if [[ -f "$SOLVER_LOG" ]] && grep -q '^Failures: 0$' "$SOLVER_LOG" \
&& grep -q '^End' "$SOLVER_LOG" && [[ "$nPassed" == "$N_CHECKS" ]]; then
    echo "PASS: $nPassed eigenvalue and pair checks, 0 failures"
else
    echo "FAIL: Test-stabilisationFourierCheck did not complete $N_CHECKS" \
        "checks with 0 failures (${nPassed:-0} passed)"
    failures=$((failures + 1))
fi
# Every model of the dictionary is checked, m = 0, 1 and 2 of
# generalisedEvenOrderLaplacian included, on every mode
for model in laplacian JST gen0 gen1 gen2 diffStencil RhieChow; do
    nModel=$(grep -c "^$model (.* PASS\$" "$SOLVER_LOG" 2>/dev/null || true)
    if [[ "$nModel" != 8 ]]; then
        echo "FAIL: $model passed ${nModel:-0} of 8 eigenvalue checks"
        failures=$((failures + 1))
    fi
done
# Field output: every pressure mode and model response is written, and every
# mode is an eigenmode of every model
LOG_FIELDS="$CASE_DIR/log.Test-stabilisationFourierCheck.fields"
missing=""
for field in fourierP_lowX fourierP_nyquist \
    fourierS_laplacian_lowX fourierS_laplacian_nyquist \
    fourierS_gen1_lowX fourierS_gen1_nyquist; do
    if ! grep -q '^internalField' "$CASE_DIR/0/$field" 2>/dev/null; then
        missing="$missing $field"
    fi
done
if [[ -f "$LOG_FIELDS" ]] && grep -q '^Failures: 0$' "$LOG_FIELDS" \
&& grep -q '^End' "$LOG_FIELDS" && [[ -z "$missing" ]]; then
    echo "PASS: field output: 2 modes and 2 models written, all eigenmodes"
else
    echo "FAIL: field output (missing fields:${missing:- none})"
    failures=$((failures + 1))
fi
# The fields are written on the 2-D mesh, which must still be the case's mesh
nFieldValues=$(
    awk '/^internalField/ {found = 1; if ($NF ~ /^[0-9]+$/) {print $NF; exit}
                           next}
         found && /^[0-9]+$/ {print; exit}' \
        "$CASE_DIR/0/fourierP_lowX" 2>/dev/null || true
)
nCells=$(sed -n 's/.*nCells: *\([0-9]*\).*/\1/p' \
    "$CASE_DIR/constant/polyMesh/owner" 2>/dev/null | head -1)
if [[ -n "$nCells" && "$nFieldValues" == "$nCells" ]]; then
    echo "PASS: the written fields match the case mesh ($nCells cells)"
else
    echo "FAIL: written fields of '$nFieldValues' values on a mesh of '$nCells' cells"
    failures=$((failures + 1))
fi
# The 3-D level: three active directions
LOG_3D="$CASE_DIR/level3D/log.Test-stabilisationFourierCheck.3D"
nPassed=$(grep -c ' PASS$' "$LOG_3D" 2>/dev/null || true)
if [[ -f "$LOG_3D" ]] && grep -q '^Failures: 0$' "$LOG_3D" \
&& grep -q '^End' "$LOG_3D" && [[ "$nPassed" == "$N_CHECKS_3D" ]]; then
    echo "PASS: 3-D level: $nPassed eigenvalue and pair checks, 0 failures"
else
    echo "FAIL: the 3-D level did not complete $N_CHECKS_3D checks with 0" \
        "failures (${nPassed:-0} passed)"
    failures=$((failures + 1))
fi
if grep -q '^PASS rejection: rejectNegativePower$' "$CASE_DIR/log.Allrun" \
&& ! grep -q '^FAIL rejection' "$CASE_DIR/log.Allrun"; then
    echo "PASS: a negative laplacianPower is rejected with its message"
else
    echo "FAIL: a negative laplacianPower was not rejected with its message"
    failures=$((failures + 1))
fi
# A renamed, reversed pair differing in the last bit fails as it must
if grep -q '^PASS bitwise pair' "$CASE_DIR/log.Allrun"; then
    echo "PASS: a renamed, reversed pair must agree bitwise"
else
    echo "FAIL: the bitwise requirement of a renamed, reversed pair"
    failures=$((failures + 1))
fi

if ((failures)); then
    echo "Regression test FAILED ($failures checks)"
    exit 1
fi
echo "Regression test PASSED"
