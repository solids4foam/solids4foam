#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

# Usage: ./regressionTest.sh [--check-only]
# Runs the petscPressureQuasiStatic (mixed displacement-pressure) approach on
# the 80 x 8 x 8 mesh and checks the deformed z of the material point
# (10, 0.5, 1) mm. On foam-extend, where that approach does not run, the
# default coupled approach runs one time step, as the smoke test would, and
# must complete

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
CASE_DIR="$SCRIPT_DIR/regressionTests/petscPressureQuasiStatic"
COUPLED_DIR="$SCRIPT_DIR/regressionTests/coupled"
SOLIDS4FOAM_SCRIPTS="$SCRIPT_DIR/../../../../../applications/scripts/solids4FoamScripts.sh"

# 4.0377 mm on OpenFOAM.com (v2512 Linux), with PETSc, within the 4.025-4.189
# mm of the solutions reported by Land et al. (2015). The band is +-0.2 %
# about this value, as for the mixed arm of problem2, to allow for other
# forks, PETSc and compiler versions
TIP_Z_MIN=4.029
TIP_Z_MAX=4.046

CHECK_ONLY=false
for arg in "$@"; do
    case "$arg" in
        --check-only|--no-run) CHECK_ONLY=true ;;
        *) echo "Unknown option $arg"; exit 1 ;;
    esac
done

if [[ -f "$SOLIDS4FOAM_SCRIPTS" ]]; then
    source "$SOLIDS4FOAM_SCRIPTS"
else
    source solids4FoamScripts.sh
fi

# Copy the case, without the results of an earlier run, into the directory $1
copy_case() {
    local dest="$1" item name

    rm -rf "$dest"
    mkdir -p "$dest"
    for item in "$SCRIPT_DIR"/*; do
        name=$(basename "$item")
        case "$name" in
            regressionTests|postProcessing|log.*|[0-9]*) continue ;;
        esac
        cp -a "$item" "$dest/"
    done
    cp -a "$SCRIPT_DIR/0.orig" "$SCRIPT_DIR/0.orig.petscPressureQuasiStatic" \
        "$dest/"
}

failures=0

# The coupled approach (foam-extend only), for one time step
if [[ "$CHECK_ONLY" == false ]]; then
    copy_case "$COUPLED_DIR"
    solids4Foam::setDictEntry "$COUPLED_DIR/system/controlDict.coupled" \
        endTime 0.0001
    solids4Foam::setDictEntry "$COUPLED_DIR/system/controlDict.coupled" \
        writeInterval 1
    (cd "$COUPLED_DIR" && ./Allrun > log.Allrun 2>&1) || true
fi

if [[ "$CHECK_ONLY" == true && ! -f "$COUPLED_DIR/log.Allrun" ]]; then
    echo "SKIP: coupled has no earlier run to check"
elif solids4Foam::regressionCaseSkipped "$COUPLED_DIR/log.Allrun"; then
    echo "SKIP: coupled (runs on foam-extend only)"
elif [[ -f "$COUPLED_DIR/log.solids4Foam" ]] \
    && grep -q '^End' "$COUPLED_DIR/log.solids4Foam"; then
    echo "PASS: coupled ran one time step"
else
    echo "FAIL: coupled did not complete one time step"
    failures=$((failures + 1))
fi

if [[ "$CHECK_ONLY" == false ]]; then
    copy_case "$CASE_DIR"
    (cd "$CASE_DIR" && ./Allrun petscPressureQuasiStatic > log.Allrun 2>&1) \
        || true
fi

SOLVER_LOG="$CASE_DIR/log.solids4Foam"
if [[ "$CHECK_ONLY" == true && ! -f "$CASE_DIR/log.Allrun" ]]; then
    echo "SKIP: petscPressureQuasiStatic has no earlier run to check"
elif solids4Foam::regressionCaseSkipped "$CASE_DIR/log.Allrun"; then
    echo "SKIP: petscPressureQuasiStatic is not supported in this environment"
elif [[ ! -f "$SOLVER_LOG" ]] || ! grep -q '^End' "$SOLVER_LOG" \
|| ! grep -q 'Nonlinear solve converged' "$SOLVER_LOG" \
|| grep -q 'Linear solve did not converge' "$SOLVER_LOG"; then
    echo "FAIL: petscPressureQuasiStatic did not converge cleanly"
    failures=$((failures + 1))
else
    tipZ=$(awk '/^Deformed tip z/ {print $5}' "$CASE_DIR/log.Allrun")
    if [[ -n "$tipZ" ]] \
    && awk "BEGIN {exit !($tipZ >= $TIP_Z_MIN && $tipZ <= $TIP_Z_MAX)}"; then
        echo "PASS: deformed tip z = $tipZ mm"
    else
        echo "FAIL: deformed tip z = '$tipZ' mm, expected in [$TIP_Z_MIN, $TIP_Z_MAX]"
        failures=$((failures + 1))
    fi
fi

if ((failures)); then
    echo "Regression test FAILED ($failures checks); the cases are kept in"\
        "$SCRIPT_DIR/regressionTests"
    exit 1
fi

# Clean the copied cases; they are kept above when a check fails
if [[ "$CHECK_ONLY" == false ]]; then
    for dir in "$COUPLED_DIR" "$CASE_DIR"; do
        (cd "$dir" && ./Allclean > /dev/null 2>&1) || true
    done
fi
echo "Regression test PASSED"
