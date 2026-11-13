#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

# Usage: ./regressionTest.sh [--check-only]
# Runs the petscSnesPressure (mixed displacement-pressure) approach on its
# default 40 x 4 x 4 mesh and checks the deformed z of the material point
# (10, 0.5, 1) mm. The coupled approach runs on foam-extend only and is not
# checked here

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
CASE_DIR="$SCRIPT_DIR/regressionTests/petscSnesPressure"

# 3.7043 mm on 40 x 4 x 4 cells (OpenFOAM.com v2312, PETSc 3.22, macOS). The
# mesh is coarse: 80 x 8 x 8 gives 4.038 mm, within the 4.025-4.189 mm of the
# solutions reported by Land et al. (2015). The band is +-1 %
TIP_Z_MIN=3.667
TIP_Z_MAX=3.741

CHECK_ONLY=false
for arg in "$@"; do
    case "$arg" in
        --check-only|--no-run) CHECK_ONLY=true ;;
        *) echo "Unknown option $arg"; exit 1 ;;
    esac
done

source solids4FoamScripts.sh

if [[ "$CHECK_ONLY" == false ]]; then
    rm -rf "$CASE_DIR"
    mkdir -p "$CASE_DIR"
    for item in "$SCRIPT_DIR"/*; do
        name=$(basename "$item")
        case "$name" in
            regressionTests|postProcessing|log.*|[0-9]*) continue ;;
        esac
        cp -a "$item" "$CASE_DIR/"
    done
    cp -a "$SCRIPT_DIR/0.orig" "$SCRIPT_DIR/0.orig.petscSnesPressure" "$CASE_DIR/"
    (cd "$CASE_DIR" && ./Allrun petscSnesPressure > log.Allrun 2>&1) || true
fi

if solids4Foam::regressionCaseSkipped "$CASE_DIR/log.Allrun"; then
    echo "SKIP: petscSnesPressure is not supported in this environment"
    exit 0
fi

failures=0
SOLVER_LOG="$CASE_DIR/log.solids4Foam"
if [[ ! -f "$SOLVER_LOG" ]] || ! grep -q '^End' "$SOLVER_LOG" \
|| ! grep -q 'Nonlinear solve converged' "$SOLVER_LOG" \
|| grep -q 'Linear solve did not converge' "$SOLVER_LOG"; then
    echo "FAIL: petscSnesPressure did not converge cleanly"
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
    echo "Regression test FAILED ($failures checks)"
    exit 1
fi
echo "Regression test PASSED"
