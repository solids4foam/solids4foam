#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

# L2 error tolerances for the coarse hex and tet meshes (OpenFOAM.com v2412).
HEX_DISP_TOL=8e-8
HEX_STRESS_TOL=6e5

TET_DISP_TOL=1.5e-7
TET_STRESS_TOL=9e5

HIGH_ORDER_DISP_TOL=7e-9
HIGH_ORDER_STRESS_TOL=7e4

# Mixed displacement-pressure approach (petscSnesPressure), coarse hex mesh.
# Measured on the 5^3 hex mesh (OpenFOAM.com v2412, PETSc 3.22, Linux):
# displacement 7.94e-8 m, stress 5.26e5 Pa, pressure 2.34e5 Pa (cell RMS).
# The tolerances are 26%, 25% and 24% above these values, close to the 27-43%
# margins of the displacement-only tolerances above, for platform and
# OpenFOAM-variant differences; a tighter solve changes these errors by less
# than 1e-6 relative. One mesh refinement reduces each error by a factor of
# 2.7-4, so a regression of that size is detected
MIXED_HEX_DISP_TOL=1.0e-7
MIXED_HEX_STRESS_TOL=6.6e5
MIXED_HEX_PRESSURE_TOL=2.9e5

APPROACHES=(
    segregated
    petscSnes
    petscSnesPressure
    highOrder-movingLeastSquares
    highOrder-kExactLeastSquares
    highOrder-pointLeastSquares
)

MESHES=(hex tet)

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

export DYLD_LIBRARY_PATH="${DYLD_LIBRARY_PATH:-}"
: "${FOAM_LD_LIBRARY_PATH:=}"
source solids4FoamScripts.sh

# Usage: ./regressionTest.sh [--check-only] [--mesh hex|tet] [approach ...]
# With approach names, only those approaches are run and checked
CHECK_ONLY=false
SELECTED=()
args=("$@")
for ((i = 0; i < ${#args[@]}; i++)); do
    case "${args[i]}" in
        --check-only|--no-run) CHECK_ONLY=true ;;
        --mesh)
            i=$((i + 1))
            case "${args[i]:-}" in
                hex|tet) MESHES=("${args[i]}") ;;
                *) echo "--mesh needs hex or tet"; exit 1 ;;
            esac
            ;;
        -*) echo "Unknown option ${args[i]}"; exit 1 ;;
        *) SELECTED+=("${args[i]}") ;;
    esac
done
if ((${#SELECTED[@]})); then
    for approach in "${SELECTED[@]}"; do
        known=false
        for candidate in "${APPROACHES[@]}"; do
            [[ "$candidate" == "$approach" ]] && known=true
        done
        if [[ "$known" == false ]]; then
            echo "Unknown approach $approach"
            exit 1
        fi
    done
    APPROACHES=("${SELECTED[@]}")
fi

extract_norm()
{
    local marker="$1"
    local column="$2"
    { grep -A2 "$marker" "$SOLVER_LOG" || true; } | tail -n 1 | awk -v col="$column" '{print $col}'
}

check_log_message()
{
    local message="$1"

    if ! grep -Fq "$message" "$SOLVER_LOG"; then
        echo "FAIL: expected '$message' in $SOLVER_LOG"
        return 1
    fi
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

# Pass if two numbers agree to a relative tolerance
agree()
{
    [[ -n "$1" && -n "$2" ]] \
    && awk "BEGIN {d = ($1) - ($2); if (d < 0) d = -d;
                   m = ($2); if (m < 0) m = -m;
                   exit !(d <= $3*m)}"
}

failures=0
for mesh in "${MESHES[@]}"; do
    if [[ "$mesh" == "tet" ]] && ! command -v gmsh >/dev/null 2>&1; then
        echo "SKIP: tet mesh requires Gmsh"
        continue
    fi

    for approach in "${APPROACHES[@]}"; do
        if [[ "$approach" != "segregated" && -z "${PETSC_DIR:-}" ]]; then
            echo "SKIP: $approach requires PETSc"
            continue
        fi
        if [[ "$approach" == "petscSnesPressure" ]] \
        && ! solids4Foam::petscHasHypre; then
            echo "SKIP: $approach requires PETSc built with hypre"
            continue
        fi
        if [[ "$approach" == "petscSnesPressure" && "$mesh" != "hex" ]]; then
            echo "SKIP: $approach tolerances are calibrated for the hex mesh only"
            continue
        fi

        CASE_DIR="$SCRIPT_DIR/regressionTests/$approach-$mesh"

        if [[ "$CHECK_ONLY" == false ]]; then
            rm -rf "$CASE_DIR"
            mkdir -p "$CASE_DIR"
            for item in "$SCRIPT_DIR"/*; do
                name=$(basename "$item")
                case "$name" in
                    regressionTests|verification|postProcessing|processor*|log.*|[1-9]*) continue ;;
                esac
                cp -a "$item" "$CASE_DIR/"
            done
            rm -rf "$CASE_DIR/constant/polyMesh"
            (cd "$CASE_DIR" && ./Allrun "$approach" "$mesh" > log.Allrun 2>&1)
        fi

        SOLVER_LOG="$CASE_DIR/log.solids4Foam"
        if [[ ! -f "$SOLVER_LOG" ]] || ! grep -q '^End' "$SOLVER_LOG"; then
            echo "FAIL: missing or incomplete solver log: $SOLVER_LOG"
            failures=$((failures + 1))
            continue
        fi
        if [[ "$approach" == "petscSnesPressure" ]]; then
            # A failed linear solve ends the Newton solve unless
            # snes_max_linear_solve_fail allows it; the nonlinear outcome
            # decides
            if grep -q 'Nonlinear solve did not converge' "$SOLVER_LOG" \
            || ! grep -q 'Nonlinear solve converged' "$SOLVER_LOG"; then
                echo "FAIL: $approach did not converge"
                failures=$((failures + 1))
                continue
            fi
            # Report failed linear solves by their KSP convergence reason;
            # DIVERGED_ITS is the iteration limit (ksp_max_it)
            n_linear_fail=$(grep -c 'Linear solve did not converge' "$SOLVER_LOG" || true)
            linear_fail_reasons=$(
                grep -o 'Linear solve did not converge due to [A-Z_]*' "$SOLVER_LOG" \
              | awk '{print $NF}' | sort | uniq -c \
              | awk '{printf "%s%s %d", s, $2, $1; s = ", "}' \
              || true
            )
            echo "NOTE: $approach: $n_linear_fail failed linear solve(s)${linear_fail_reasons:+ ($linear_fail_reasons)}"
        elif grep -q 'DIVERGED_' "$SOLVER_LOG"; then
            echo "FAIL: $approach did not converge"
            failures=$((failures + 1))
            continue
        fi

        displacement_l2=$(extract_norm "Writing DDifference field" 3)
        stress_l2=$(extract_norm "Writing sigmaDifference field" 3)

        echo
        echo "Checking $approach ($mesh)"
        if [[ "$approach" == "petscSnesPressure" ]]; then
            # The nonlinear solve must report convergence, and the pressure
            # error must be present: a missing value fails check_tolerance
            pressure_rms=$(extract_norm "Writing pDifference field" 3)
            check_tolerance "displacement L2" "$displacement_l2" "$MIXED_HEX_DISP_TOL" || failures=$((failures + 1))
            check_tolerance "stress L2" "$stress_l2" "$MIXED_HEX_STRESS_TOL" || failures=$((failures + 1))
            check_tolerance "pressure cell RMS" "$pressure_rms" "$MIXED_HEX_PRESSURE_TOL" || failures=$((failures + 1))
        elif [[ "$approach" == highOrder-* ]]; then
            check_log_message 'Using volume-averaged manufactured body force' || failures=$((failures + 1))
            if [[ "$approach" == "highOrder-kExactLeastSquares" ]]; then
                check_log_message 'Using cell-average analytical displacement' || failures=$((failures + 1))
            else
                check_log_message 'Using point-valued analytical displacement' || failures=$((failures + 1))
            fi
            check_tolerance "displacement L2" "$displacement_l2" "$HIGH_ORDER_DISP_TOL" || failures=$((failures + 1))
            check_tolerance "stress L2" "$stress_l2" "$HIGH_ORDER_STRESS_TOL" || failures=$((failures + 1))
        elif [[ "$mesh" == "tet" ]]; then
            check_tolerance "displacement L2" "$displacement_l2" "$TET_DISP_TOL" || failures=$((failures + 1))
            check_tolerance "stress L2" "$stress_l2" "$TET_STRESS_TOL" || failures=$((failures + 1))
        else
            check_tolerance "displacement L2" "$displacement_l2" "$HEX_DISP_TOL" || failures=$((failures + 1))
            check_tolerance "stress L2" "$stress_l2" "$HEX_STRESS_TOL" || failures=$((failures + 1))
        fi
    done
done

# The negative and parallel arms below run whenever petscSnesPressure and the
# hex mesh are both selected, including the default invocation
mixed_selected=false
hex_selected=false
for approach in "${APPROACHES[@]}"; do
    [[ "$approach" == "petscSnesPressure" ]] && mixed_selected=true
done
for mesh in "${MESHES[@]}"; do
    [[ "$mesh" == "hex" ]] && hex_selected=true
done
# They start from the serial hex case, which Allrun has meshed and converted
# for this OpenFOAM flavour, and change only the solid properties
MIXED_HEX_DIR="$SCRIPT_DIR/regressionTests/petscSnesPressure-hex"
run_guard=false
if [[ "$mixed_selected" == true && "$hex_selected" == true ]]; then
    if [[ -z "${PETSC_DIR:-}" ]]; then
        echo "SKIP: petscSnesPressure negative and parallel arms require PETSc"
    elif ! solids4Foam::petscHasHypre; then
        echo "SKIP: petscSnesPressure negative and parallel arms require" \
             "PETSc built with hypre"
    elif [[ "$CHECK_ONLY" == false && ! -d "$MIXED_HEX_DIR/constant/polyMesh" ]]; then
        echo "SKIP: petscSnesPressure negative and parallel arms: no serial hex mesh"
    else
        run_guard=true
    fi
fi

copy_mixed_hex_case()
{
    local dest="$1" src="${2:-$MIXED_HEX_DIR}" item name
    rm -rf "$dest"
    mkdir -p "$dest"
    for item in "$src"/*; do
        name=$(basename "$item")
        case "$name" in
            postProcessing|processor*|log.*|[1-9]*) continue ;;
        esac
        cp -a "$item" "$dest/"
    done
}

# As Allrun, OpenFOAM.org and foam-extend use the tutorial source model
use_solid_properties()
{
    local variant="$1"
    rm -f constant/solidProperties
    if [[ "$(solids4Foam::foamFlavour)" == "com" ]]; then
        ln -s "$variant" constant/solidProperties
    else
        sed 's/^solidModel .*/solidModel manufacturedSolutionSolid;/' \
            "constant/$variant" > constant/solidProperties
    fi
}

# Negative test: the mixed formulation must refuse the high-order Jacobian,
# which would reconstruct a negative shear modulus from the implicit stiffness
if [[ "$run_guard" == true ]]; then
    CASE_DIR="$SCRIPT_DIR/regressionTests/petscSnesPressure-highOrderJacobian"
    SOLVER_LOG="$CASE_DIR/log.solids4Foam"
    if [[ "$CHECK_ONLY" == false ]]; then
        copy_mixed_hex_case "$CASE_DIR"
        (
            cd "$CASE_DIR"
            use_solid_properties solidProperties.petscSnesPressureHighOrderJacobian
            # Expected to fail: record, rather than stop on, the exit status
            if solids4Foam > log.solids4Foam 2>&1; then
                echo "accepted" > log.guardOutcome
            else
                echo "refused" > log.guardOutcome
            fi
        )
    fi
    echo
    echo "Checking that petscSnesPressure refuses the high-order Jacobian"
    if [[ "$(cat "$CASE_DIR/log.guardOutcome" 2>/dev/null)" == "refused" ]] \
    && grep -q 'solvePressure must be disabled when using the high order' \
        "$SOLVER_LOG"; then
        echo "PASS: the high-order Jacobian is refused with solvePressure"
    else
        echo "FAIL: the high-order Jacobian was not refused with solvePressure"
        failures=$((failures + 1))
    fi
fi

# Two time steps. The SNES solution vector is seeded from D and p at the start
# of every time step and holds the scaled pressure. The problem is steady, so
# the second step starts from the converged first step and its first residual
# norm must be the last one of the first step. Seeding the unscaled pressure
# multiplies it by the scale, about 1e11 here
if [[ "$run_guard" == true ]]; then
    CASE_DIR="$SCRIPT_DIR/regressionTests/petscSnesPressure-hex-twoSteps"
    SOLVER_LOG="$CASE_DIR/log.solids4Foam"
    if [[ "$CHECK_ONLY" == false ]]; then
        copy_mixed_hex_case "$CASE_DIR"
        (
            cd "$CASE_DIR"
            sed 's/^endTime .*/endTime         2;/' system/controlDict \
                > system/controlDict.twoSteps
            mv system/controlDict.twoSteps system/controlDict
            solids4Foam::runApplication solids4Foam
        ) > "$CASE_DIR/log.Allrun" 2>&1 || true
    fi
    echo
    echo "Checking the SNES seeding of the second time step (petscSnesPressure)"
    # First and last SNES residual norm of each time step, one line per step
    step_norms=$(
        awk '/^Time = / {if (n) print first, last; n = 0}
             /SNES Function norm/ {if (!n) first = $NF; last = $NF; n++}
             END {if (n) print first, last}' "$SOLVER_LOG" 2>/dev/null || true
    )
    step1_last=$(echo "$step_norms" | awk 'NR == 1 {print $2}')
    step2_first=$(echo "$step_norms" | awk 'NR == 2 {print $1}')
    if ! grep -q '^End' "$SOLVER_LOG" 2>/dev/null; then
        echo "FAIL: the two-step petscSnesPressure run did not complete"
        failures=$((failures + 1))
    elif agree "$step2_first" "$step1_last" 1e-3; then
        echo "PASS: first SNES residual norm of step 2 $step2_first," \
            "last of step 1 $step1_last"
    else
        echo "FAIL: first SNES residual norm of step 2 '$step2_first'," \
            "last of step 1 '$step1_last'"
        failures=$((failures + 1))
    fi
fi

# Parallel tests, on two processors (CI runners have two MPI slots), on the
# hex mesh with its points perturbed as for distHex in Allrun. The unequal cell
# volumes and least-squares vectors make processor-patch coefficients that
# take the wrong cell's values differ from the serial ones, which a uniform
# mesh would hide
DIST_DIR="$SCRIPT_DIR/regressionTests/petscSnesPressure-distHex"
NEWTON_DIR="$SCRIPT_DIR/regressionTests/petscSnesPressure-distHex-newton"
run_parallel=false
if [[ "$run_guard" == true ]]; then
    if ! command -v mpirun >/dev/null 2>&1; then
        echo "SKIP: petscSnesPressure 2-processor arms require mpirun"
    else
        run_parallel=true
    fi
fi

write_decompose_par_dict()
{
    rm -f system/decomposeParDict
    cat > system/decomposeParDict <<'DICT'
/*--------------------------------*- C++ -*----------------------------------*\
| solids4foam: solid mechanics and fluid-solid interaction simulations        |
| Version:     v2.4                                                           |
| Web:         https://solids4foam.github.io                                  |
| Disclaimer:  This offering is not approved or endorsed by OpenCFD Limited,  |
|              producer and distributor of the OpenFOAM software via          |
|              www.openfoam.com, and owner of the OPENFOAM® and OpenCFD®      |
|              trade marks.                                                   |
\*---------------------------------------------------------------------------*/
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      decomposeParDict;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

numberOfSubdomains 2;

method          simple;

simpleCoeffs
{
    n           (2 1 1);
    delta       0.001;
}

// ************************************************************************* //
DICT
}

# Run a prepared case in parallel, in a copy
run_parallel_copy()
{
    local src="$1" dest="$2"
    copy_mixed_hex_case "$dest" "$src"
    (
        cd "$dest"
        write_decompose_par_dict
        solids4Foam::runApplication decomposePar
        solids4Foam::runParallel solids4Foam
    ) > "$dest/log.Allrun" 2>&1 || true
}

# The nonlinear residual norm of SNES iteration n (from 0) in a log
snes_norm()
{
    grep -E "^ *$2 SNES Function norm" "$1" 2>/dev/null | head -1 \
        | awk '{print $NF}'
}

if [[ "$run_parallel" == true && "$CHECK_ONLY" == false ]]; then
    # Serial reference on the perturbed mesh
    copy_mixed_hex_case "$DIST_DIR"
    (
        cd "$DIST_DIR"
        solids4Foam::runApplication perturbMeshPoints
        solids4Foam::runApplication solids4Foam
    ) > "$DIST_DIR/log.Allrun" 2>&1 || true
    run_parallel_copy "$DIST_DIR" "$DIST_DIR-parallel"

    # Newton with the assembled approximate Jacobian, in place of the
    # Jacobian-free operator, a full Schur factorisation and accurate linear
    # solves: the nonlinear residual history then follows the assembled
    # Jacobian, so equal serial and parallel histories need equal Jacobians,
    # including the processor coefficients of the gradient (p-in-D) block,
    # which the default lower factorisation never uses. The approximate
    # Jacobian does not converge, so two Newton steps are taken and the SNES
    # error is not fatal
    copy_mixed_hex_case "$NEWTON_DIR" "$DIST_DIR"
    (
        cd "$NEWTON_DIR"
        awk '
            /^ *snes_mf;/ || /^ *snes_mf_operator;/ {next}
            /^ *pc_fieldsplit_schur_fact_type / {
                print "            pc_fieldsplit_schur_fact_type full;"; next
            }
            /^ *ksp_rtol / {print "            ksp_rtol \"1e-10\";"; next}
            /^ *ksp_max_it / {print "            ksp_max_it \"1000\";"; next}
            /^ *snes_rtol / {print; print "            snes_max_it \"2\";"; next}
            {print}
        ' system/fvSolution > system/fvSolution.newton
        rm -f system/fvSolution
        mv system/fvSolution.newton system/fvSolution
        awk '{print} /^ *solvePressure / {
            print "    stopOnPetscError  no;"}' \
            constant/solidProperties.petscSnesPressure \
            > constant/solidProperties.petscSnesPressureNewton
        use_solid_properties solidProperties.petscSnesPressureNewton
        solids4Foam::runApplication solids4Foam
    ) > "$NEWTON_DIR/log.Allrun" 2>&1 || true
    run_parallel_copy "$NEWTON_DIR" "$NEWTON_DIR-parallel"
fi

if [[ "$run_parallel" == true ]]; then
    SERIAL_LOG="$DIST_DIR/log.solids4Foam"
    SOLVER_LOG="$DIST_DIR-parallel/log.solids4Foam"
    echo
    echo "Checking petscSnesPressure (distHex, 2 processors) against serial"
    if ! grep -q '^End' "$SERIAL_LOG" 2>/dev/null \
    || ! grep -q '^End' "$SOLVER_LOG" 2>/dev/null \
    || ! grep -q 'Nonlinear solve converged' "$SOLVER_LOG"; then
        echo "FAIL: the serial or parallel distHex petscSnesPressure run did not complete"
        failures=$((failures + 1))
    else
        for marker in "Writing DDifference field" "Writing sigmaDifference field" \
                      "Writing pDifference field"; do
            serial=$(SOLVER_LOG="$SERIAL_LOG" extract_norm "$marker" 3)
            parallel=$(extract_norm "$marker" 3)
            if agree "$parallel" "$serial" 1e-4; then
                echo "PASS: ${marker#Writing } cell RMS: parallel $parallel, serial $serial"
            else
                echo "FAIL: ${marker#Writing } cell RMS: parallel '$parallel', serial '$serial'"
                failures=$((failures + 1))
            fi
        done
    fi

    echo
    echo "Checking the assembled Jacobian in parallel (distHex, Newton, 2 processors)"
    for it in 1 2; do
        serial=$(snes_norm "$NEWTON_DIR/log.solids4Foam" "$it")
        parallel=$(snes_norm "$NEWTON_DIR-parallel/log.solids4Foam" "$it")
        if agree "$parallel" "$serial" 1e-6; then
            echo "PASS: SNES residual norm $it: parallel $parallel, serial $serial"
        else
            echo "FAIL: SNES residual norm $it: parallel '$parallel', serial '$serial'"
            failures=$((failures + 1))
        fi
    done

    # Serial and parallel would share a wrong sign of an off-diagonal block.
    # With the full factorisation each Newton step of the assembled Jacobian
    # reduces the residual; with -grad(p) inserted as +grad(p) it grows
    echo
    echo "Checking the Newton steps of the assembled Jacobian (distHex, serial)"
    previous=$(snes_norm "$NEWTON_DIR/log.solids4Foam" 0)
    for it in 1 2; do
        current=$(snes_norm "$NEWTON_DIR/log.solids4Foam" "$it")
        if [[ -n "$previous" && -n "$current" ]] \
        && awk "BEGIN {exit !($current < $previous)}"; then
            echo "PASS: SNES residual norm $it $current below $previous"
        else
            echo "FAIL: SNES residual norm $it '$current' not below '$previous'"
            failures=$((failures + 1))
        fi
        previous="$current"
    done
fi

# Adaptive stencils: Test-highOrderGrad on three uniform hex meshes, with
# pointLeastSquares stencils that start too small. They start from the serial
# highOrder-pointLeastSquares hex case, which Allrun has converted for this
# OpenFOAM flavour, and change the mesh and the reconstruction settings
#   elongated: order 1. The nearest cells lie in one plane, so the third
#              direction holds only round-off of the cell centres, which
#              must count as a missing direction
#   tied:      order 2. All cells at one distance are added together, so a
#              larger request can return the same stencil, which must not
#              end the growth
#   singular:  order 3 on three layers of cells, which no stencil can
#              determine: the run must stop and say so
ADAPTIVE_SRC_DIR="$SCRIPT_DIR/regressionTests/highOrder-pointLeastSquares-hex"
ADAPTIVE_LOG="log.Test-highOrderGrad"
run_adaptive=false
for approach in "${APPROACHES[@]}"; do
    [[ "$approach" == "highOrder-pointLeastSquares" ]] && run_adaptive=true
done
if [[ "$run_adaptive" == true && "$hex_selected" == true ]]; then
    test_app_status=0
    solids4Foam::requireTestApp Test-highOrderGrad || test_app_status=$?
    if ((test_app_status == 2)); then
        failures=$((failures + 1))
    fi
    if ((test_app_status != 0)); then
        run_adaptive=false
    elif [[ -z "${PETSC_DIR:-}" ]]; then
        echo "SKIP: adaptive stencil checks require PETSc"
        run_adaptive=false
    elif [[ "$CHECK_ONLY" == false \
         && ! -d "$ADAPTIVE_SRC_DIR/constant/polyMesh" ]]; then
        echo "SKIP: adaptive stencil checks: no serial hex mesh"
        run_adaptive=false
    fi
else
    run_adaptive=false
fi

# Build the mesh and run Test-highOrderGrad in a copy of the serial case
run_adaptive_stencil_case()
{
    local name="$1" cells="$2" order="$3" extraCells="$4" maxExtraCells="$5"
    local dest="$SCRIPT_DIR/regressionTests/adaptiveStencil-$name"

    copy_mixed_hex_case "$dest" "$ADAPTIVE_SRC_DIR"
    (
        cd "$dest"
        meshDict="$(solids4Foam::blockMeshDictDir)/blockMeshDict"
        sed "s/(5 5 5)/($cells)/" "$meshDict" > blockMeshDict.adaptive
        grep -q "($cells)" blockMeshDict.adaptive
        cat blockMeshDict.adaptive > "$meshDict"

        # Test-highOrderGrad looks for the coefficients under the name of
        # the solid model, so the tutorial source model that OpenFOAM.org
        # and foam-extend use is replaced by the library one. They differ
        # in the body force, which this test does not use
        awk -v order="$order" -v extraCells="$extraCells" \
            -v maxExtraCells="$maxExtraCells" '
            /^solidModel / {
                print "solidModel     linearGeometryTotalDisplacement;"
                next
            }
            /^ *polynomialOrder / {
                print "            polynomialOrder " order ";"
                print "            adaptiveStencilCoeffs"
                print "            {"
                print "                maxConditionNumber 100;"
                print "                maxExtraCells " maxExtraCells ";"
                print "            }"
                next
            }
            /^ *faceStencilExtraCells / {
                print "            faceStencilExtraCells " extraCells ";"
                next
            }
            {print}
        ' constant/solidProperties > solidProperties.adaptive
        grep -q adaptiveStencilCoeffs solidProperties.adaptive
        cat solidProperties.adaptive > constant/solidProperties

        solids4Foam::runApplication blockMesh
        Test-highOrderGrad > "$ADAPTIVE_LOG" 2>&1
    ) > "$dest/log.Allrun" 2>&1 || true
}

check_adaptive_stencil_case()
{
    local name="$1" expected="$2"
    local log="$SCRIPT_DIR/regressionTests/adaptiveStencil-$name/$ADAPTIVE_LOG"

    if ! grep -q '^Adaptive cell stencils:' "$log" 2>/dev/null; then
        echo "FAIL: adaptive stencils ($name): the stencils were not adapted"
        return 1
    fi

    if [[ "$expected" == "singular" ]]; then
        if grep -q 'of the cell stencils are singular' "$log" \
        && ! grep -q 'Overall result' "$log"; then
            echo "PASS: adaptive stencils ($name): stopped on singular stencils"
            return 0
        fi
        echo "FAIL: adaptive stencils ($name): no stop on singular stencils"
        return 1
    fi

    if grep -q 'Overall result: PASSED' "$log"; then
        echo "PASS: adaptive stencils ($name): polynomials reproduced"
        return 0
    fi
    echo "FAIL: adaptive stencils ($name): polynomials not reproduced"
    return 1
}

if [[ "$run_adaptive" == true ]]; then
    if [[ "$CHECK_ONLY" == false ]]; then
        run_adaptive_stencil_case elongated "16 16 6" 1 2 16
        run_adaptive_stencil_case tied "12 12 8" 2 4 60
        run_adaptive_stencil_case singular "12 12 3" 3 4 60
    fi
    echo
    echo "Checking adaptive stencils (pointLeastSquares, uniform hex meshes)"
    check_adaptive_stencil_case elongated exact || failures=$((failures + 1))
    check_adaptive_stencil_case tied exact || failures=$((failures + 1))
    check_adaptive_stencil_case singular singular || failures=$((failures + 1))
fi

if ((failures)); then
    echo "Regression test FAILED ($failures checks)"
    exit 1
fi

echo "Regression test PASSED"
