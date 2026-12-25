#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
CASE_DIR="${REGRESSION_ROOT}/main"
SOLIDS4FOAM_SCRIPTS="${SCRIPT_DIR}/../../../../applications/scripts/solids4FoamScripts.sh"
SOLIDS4FOAM_ROOT_ABS=$(cd "${SCRIPT_DIR}/../../../../" && pwd)

if [[ -f "${SOLIDS4FOAM_SCRIPTS}" ]]; then
    source "${SOLIDS4FOAM_SCRIPTS}"
fi

# GNU sed, for the in-place edits below
solids4Foam::requireGnuSed

# ============================================================
# sphericalCavity regression test
# Checks selected solution approaches against the expected solution bounds
# ============================================================

# ------------------------------------------------------------
# Regression tolerances
# ------------------------------------------------------------

EPS_MIN=7.0e-6
EPS_MAX=9.0e-6
SIGMA_MIN=1.8e6
SIGMA_MAX=2.0e6

# Log files
SOLVER_LOGFILE="log.solids4Foam"
ALLRUN_LOGFILE="log.Allrun"
PARALLEL_N_PROCS=2

# Largest difference between the serial and the parallel leastSquaresS4f
# gradients, relative to the largest gradient. The two differ by rounding, of
# the order of 1e-15
GRADIENT_CASE_DIR="${REGRESSION_ROOT}/gradient"
GRADIENT_TOL=1e-10

APPROACHES=(
    segregated
    petscSnes
    highOrder-movingLeastSquares
    highOrder-kExactLeastSquares
    highOrder-pointLeastSquares
    highOrder-movingLeastSquares-parallel
    highOrder-kExactLeastSquares-parallel
    highOrder-pointLeastSquares-parallel
)

echo "============================================================"
echo "sphericalCavity regression test"
echo "Max epsilonEq in [${EPS_MIN}, ${EPS_MAX}]"
echo "Max sigmaEq   in [${SIGMA_MIN}, ${SIGMA_MAX}]"
echo "Gradient serial/parallel relative tolerance: ${GRADIENT_TOL}"
echo "============================================================"
echo

prepare_case() {
    rm -rf "${CASE_DIR}"
    mkdir -p "${CASE_DIR}"

    for item in "${SCRIPT_DIR}"/*; do
        base_item=$(basename "${item}")
        if [[ "${base_item}" == "regressionTests" ]]; then
            continue
        fi
        cp -a "${item}" "${CASE_DIR}/"
    done

    # The regression copy lives deeper than the source tutorial, so the
    # relative SOLIDS4FOAM_ROOT in this local library build no longer points to
    # the repository root.
    "${SOLIDS4FOAM_SED}" -i.bak \
        "s|^SOLIDS4FOAM_ROOT := .*|SOLIDS4FOAM_ROOT := ${SOLIDS4FOAM_ROOT_ABS}|" \
        "${CASE_DIR}/src/Make/options"

    sed -E -i.bak \
        "s/^[[:space:]]*numberOfSubdomains[[:space:]]+[0-9]+;/numberOfSubdomains ${PARALLEL_N_PROCS};/" \
        "${CASE_DIR}/system/decomposeParDict"
    rm -f "${CASE_DIR}/system/decomposeParDict.bak"

}

# ------------------------------------------------------------
# Clean & run case
# ------------------------------------------------------------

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
    if ! command -v gmsh > /dev/null 2>&1; then
        echo "Skipping regression checks because Gmsh is not installed"
        exit 0
    fi

    prepare_case
else
    echo "Running in check-only mode: skipping Allclean and Allrun"
fi

# ------------------------------------------------------------
# Extract helpers
# ------------------------------------------------------------

extract_max_epsilon() {
    grep "Max epsilonEq" "${CASE_DIR}/${SOLVER_LOGFILE}" 2>/dev/null \
        | tail -n 1 \
        | awk '{print $NF}' || true
}

extract_max_sigma() {
    grep "Max sigmaEq (von Mises stress)" "${CASE_DIR}/${SOLVER_LOGFILE}" 2>/dev/null \
        | tail -n 1 \
        | awk '{print $NF}' || true
}

select_run_approach() {
    local requested="$1"

    case "${requested}" in
        highOrder-movingLeastSquares|highOrder-kExactLeastSquares|highOrder-pointLeastSquares)
            local least_squares_type="${requested#highOrder-}"
            sed -E -i.bak \
                -e "s/^([[:space:]]*)type[[:space:]]+(movingLeastSquares|kExactLeastSquares|pointLeastSquares);/\\1type ${least_squares_type};/" \
                -e "s/^([[:space:]]*)highOrderJacobian[[:space:]]+(true|false);/\\1highOrderJacobian false;/" \
                "${CASE_DIR}/constant/solidProperties.highOrder"
            rm -f "${CASE_DIR}/constant/solidProperties.highOrder.bak"
            RUN_APPROACH=highOrder
            RUN_MODE=serial
            ;;
        highOrder-movingLeastSquares-parallel|highOrder-kExactLeastSquares-parallel|highOrder-pointLeastSquares-parallel)
            local least_squares_type="${requested#highOrder-}"
            least_squares_type="${least_squares_type%-parallel}"
            sed -E -i.bak \
                -e "s/^([[:space:]]*)type[[:space:]]+(movingLeastSquares|kExactLeastSquares|pointLeastSquares);/\\1type ${least_squares_type};/" \
                -e "s/^([[:space:]]*)highOrderJacobian[[:space:]]+(true|false);/\\1highOrderJacobian false;/" \
                "${CASE_DIR}/constant/solidProperties.highOrder"
            rm -f "${CASE_DIR}/constant/solidProperties.highOrder.bak"
            RUN_APPROACH=highOrder
            RUN_MODE=parallel
            ;;
        *)
            RUN_APPROACH="${requested}"
            RUN_MODE=serial
            ;;
    esac
}

link_case_files_for_suffix() {
    local suffix="$1"

    while IFS= read -r -d '' file; do
        rm -f "${file%.*}"
        ln -nsf "$(basename "${file}")" "${file%.*}"
    done < <(
        find "${CASE_DIR}/constant" "${CASE_DIR}/system" \
            -type f -name "*.${suffix}" -print0
    )
}

run_parallel_case() {
    solids4Foam::caseDoesNotRunWithOpenFOAMOrg
    solids4Foam::requirePetscOrExitSilently

    link_case_files_for_suffix highOrder

    (
        cd "${CASE_DIR}"

        # Check case version is correct
        solids4Foam::convertCaseFormat .

        echo "Compiling libraries..."
        (cd src && bash ./Allwmake -s) || exit 1

        mv 0 0.tmp
        solids4Foam::runApplication gmsh -3 -format msh2 sphericalCavity.geo
        solids4Foam::runApplication gmshToFoam sphericalCavity.msh
        solids4Foam::runApplication changeDictionary
        mv 0.tmp 0

        solids4Foam::runApplication decomposePar
        solids4Foam::runParallel solids4Foam
        solids4Foam::runApplication reconstructPar
    )
}

run_parallel_high_order_grad_test() {
    local least_squares_type="$1"
    local suffix="${least_squares_type}.parallel"
    local log_file="${CASE_DIR}/log.Test-highOrderGrad.${suffix}"

    if ! command -v Test-highOrderGrad >/dev/null 2>&1; then
        echo "SKIP: Test-highOrderGrad is not available"
        return 0
    fi

    sed -E -i.bak \
        "s/^([[:space:]]*)type[[:space:]]+(movingLeastSquares|kExactLeastSquares|pointLeastSquares);/\1type ${least_squares_type};/" \
        "${CASE_DIR}/constant/solidProperties.highOrder"
    rm -f "${CASE_DIR}/constant/solidProperties.highOrder.bak"

    if ! grep -qE \
        "^[[:space:]]*type[[:space:]]+${least_squares_type};" \
        "${CASE_DIR}/constant/solidProperties.highOrder"
    then
        echo "FAIL: Could not select ${least_squares_type}"
        return 1
    fi

    if ! (
        cd "${CASE_DIR}"
        solids4Foam::runParallel \
            -n "${PARALLEL_N_PROCS}" \
            -o -s "${suffix}" Test-highOrderGrad >/dev/null 2>&1
    ); then
        echo "FAIL: Test-highOrderGrad (${least_squares_type}, parallel)"
        return 1
    fi

    if grep -q "Overall result: PASSED" "${log_file}"
    then
        echo "PASS: Test-highOrderGrad (${least_squares_type}, parallel)"
        return 0
    fi

    echo "FAIL: Test-highOrderGrad (${least_squares_type}, parallel)"
    return 1
}

check_solver_extrema() {
    local approach="$1"
    local epsilon
    local sigma
    local failures=0

    epsilon=$(extract_max_epsilon)
    sigma=$(extract_max_sigma)

    if [[ -z "${epsilon}" || -z "${sigma}" ]]; then
        echo "FAIL: Could not extract one or more regression quantities for ${approach}"
        return 1
    fi

    if awk "BEGIN {exit !(${epsilon} >= ${EPS_MIN} && ${epsilon} <= ${EPS_MAX})}"; then
        printf "PASS: Max epsilonEq = %.6g\n" "${epsilon}"
    else
        printf "FAIL: Max epsilonEq = %.6g\n" "${epsilon}"
        failures=$((failures + 1))
    fi

    if awk "BEGIN {exit !(${sigma} >= ${SIGMA_MIN} && ${sigma} <= ${SIGMA_MAX})}"; then
        printf "PASS: Max sigmaEq = %.6g\n" "${sigma}"
    else
        printf "FAIL: Max sigmaEq = %.6g\n" "${sigma}"
        failures=$((failures + 1))
    fi

    return "${failures}"
}

# ------------------------------------------------------------
# leastSquaresS4f gradient, serial against parallel
#
# leastSquaresS4f widens the stencil of a tetrahedral cell to the cells that
# share a point with it, leaving out the cells of another material. The cells
# on other processors must be found, and filtered, as in serial, so the
# gradient of a quadratic field, which the stencil does not reproduce exactly
# and which therefore depends on every cell in it, must be the serial one.
# ------------------------------------------------------------

# Write system/topoSetDict, which puts the cells into the zones "lower" and
# "upper", one for each material, from two topoSet cell sources
write_material_zones() {
    local source="$1" lower="$2" upper="$3"
    local name selection

    {
        echo "FoamFile"
        echo "{"
        echo "    version     2.0;"
        echo "    format      ascii;"
        echo "    class       dictionary;"
        echo "    object      topoSetDict;"
        echo "}"
        echo "actions"
        echo "("
        for name in lower upper; do
            selection="${lower}"
            [[ "${name}" == "upper" ]] && selection="${upper}"
            echo "    {"
            echo "        name ${name}; type cellSet; action new;"
            echo "        source ${source}; ${selection}"
            echo "    }"
            echo "    {"
            echo "        name ${name}; type cellZoneSet; action new;"
            echo "        source setToCellZone; set ${name};"
            echo "    }"
        done
        echo ");"
    } > system/topoSetDict
}

# Give the two zones a material each
write_two_materials() {
    "${SOLIDS4FOAM_SED}" -n '1,/^planeStress/p' \
        "${SCRIPT_DIR}/constant/mechanicalProperties"
    echo "mechanical"
    echo "("
    local name
    for name in lower upper; do
        echo "    ${name}"
        echo "    {"
        echo "        type            linearElastic;"
        echo "        rho             rho [1 -3 0 0 0 0 0] 7800;"
        echo "        E               E [1 -1 -2 0 0 0 0] 200e+09;"
        echo "        nu              nu [0 0 0 0 0 0 0] 0.3;"
        echo "    }"
    done
    echo ");"
}

# Mesh a coarse copy of the case, on which each gradient run takes about a
# second. Only the types of the displacement conditions matter here: the
# gradient uses the face values of a fixedDisplacement patch, the mirror
# cells of a symmetry patch and neither on any other
prepare_gradient_case() {
    rm -rf "${GRADIENT_CASE_DIR}"
    mkdir -p "${GRADIENT_CASE_DIR}"
    cp -a "${SCRIPT_DIR}/constant" "${SCRIPT_DIR}/system" \
        "${SCRIPT_DIR}/sphericalCavity.geo" "${GRADIENT_CASE_DIR}/"
    cd "${GRADIENT_CASE_DIR}"

    solids4Foam::setDictEntry system/controlDict libs \
        '("libsolids4FoamModels.so")'
    solids4Foam::setDictEntry system/controlDict writePrecision 16
    solids4Foam::setDictEntry system/decomposeParDict numberOfSubdomains \
        "${PARALLEL_N_PROCS}"
    "${SOLIDS4FOAM_SED}" -i '/^functions/,$d' system/controlDict
    "${SOLIDS4FOAM_SED}" -i \
        's/^\([[:space:]]*default[[:space:]]*\)none;/\1leastSquaresS4f;/' \
        system/fvSchemes

    solids4Foam::runApplication gmsh -3 -format msh2 -clscale 3 \
        sphericalCavity.geo
    solids4Foam::runApplication gmshToFoam sphericalCavity.msh
    solids4Foam::runApplication changeDictionary

    mkdir 0
    "${SOLIDS4FOAM_SED}" \
        -e '/posZ/,/}/s/analyticalSphericalCavityTraction/fixedDisplacement/' \
        -e 's/analyticalSphericalCavityTraction/zeroGradient/' \
        "${SCRIPT_DIR}/0/D" > 0/D
}

# Write the gradients of the analytical fields and keep that of phi_quadratic
# under the given name. Further arguments are passed to the application
run_gradient_serial() {
    local name="$1"
    shift

    rm -f 0/*phi_*
    solids4Foam::runApplication -s "${name}" \
        Test-leastSquaresS4fGrad -writeFields "$@"
    mv 0/grad_phi_quadratic "gradient.${name}"
    rm -f 0/*phi_*
}

run_gradient_parallel() {
    local name="$1" method="$2"
    shift 2

    solids4Foam::setDictEntry system/decomposeParDict method "${method}"
    solids4Foam::runApplication -s "${name}" decomposePar -force
    solids4Foam::runParallel -s "${name}" -n "${PARALLEL_N_PROCS}" \
        Test-leastSquaresS4fGrad -writeFields "$@"
    solids4Foam::runApplication -s "${name}" reconstructPar -withZero \
        -fields '(grad_phi_quadratic)'
    mv 0/grad_phi_quadratic "gradient.${name}"
}

run_gradient_cases() (
    set -e
    prepare_gradient_case

    # One material, split in x
    run_gradient_serial oneMaterial
    run_gradient_parallel oneMaterial.split simple

    # Each processor holds one material, so that the material interface is
    # the processor boundary
    solids4Foam::runApplication -s cellDist decomposePar -force -cellDist
    write_material_zones fieldToCell \
        "field cellDist; min -0.5; max 0.5;" \
        "field cellDist; min 0.5; max 1.5;"
    solids4Foam::runApplication -s onBoundary topoSet
    rm -f 0/cellDist
    write_two_materials > constant/mechanicalProperties
    run_gradient_serial onBoundary
    run_gradient_parallel onBoundary.split simple

    # Two materials whose interface, z = 0.25, crosses the processor boundary
    rm -f constant/polyMesh/cellZones
    write_material_zones boxToCell \
        "box (-1 -1 -1) (1 1 0.25);" "box (-1 -1 0.25) (1 1 1);"
    solids4Foam::runApplication -s crossing topoSet
    run_gradient_serial crossing
    run_gradient_parallel crossing.split simple

    # As above, with the points moved after the stencil has been built, which
    # is then kept
    run_gradient_serial moved -moveMesh
    run_gradient_parallel moved.split simple -moveMesh

    # The unmoved mesh, with every cell on the first processor: the other one has no
    # widened cells, and must still take part in the exchange
    local n_cells
    n_cells=$(sed -n 's/.*nCells: *\([0-9]*\).*/\1/p' \
        constant/polyMesh/owner)
    {
        echo "FoamFile"
        echo "{"
        echo "    version     2.0;"
        echo "    format      ascii;"
        echo "    class       labelList;"
        echo "    object      cellDecomposition;"
        echo "}"
        echo "${n_cells}{0}"
    } > constant/cellDecomposition
    run_gradient_parallel crossing.emptyProcessor manual
)

check_gradient_cases() {
    local failures=0
    local dir="${GRADIENT_CASE_DIR}"
    local name

    # The parallel comparisons test the material filter only if the filter
    # changes the serial gradient
    for name in onBoundary crossing; do
        if solids4Foam::compareFieldFiles "${name}" \
            "${dir}/gradient.oneMaterial" "${dir}/gradient.${name}" \
            "${GRADIENT_TOL}" > /dev/null
        then
            echo "FAIL: gradient: ${name}: the second material does not change the gradient"
            failures=$((failures + 1))
        fi
    done

    # Nor does the moved mesh test anything if the gradient did not change
    if solids4Foam::compareFieldFiles moved "${dir}/gradient.crossing" \
        "${dir}/gradient.moved" "${GRADIENT_TOL}" > /dev/null
    then
        echo "FAIL: gradient: moving the points does not change the gradient"
        failures=$((failures + 1))
    fi

    for name in oneMaterial.split onBoundary.split crossing.split \
        moved.split crossing.emptyProcessor
    do
        solids4Foam::compareFieldFiles "gradient: ${name} against serial" \
            "${dir}/gradient.${name%.*}" "${dir}/gradient.${name}" \
            "${GRADIENT_TOL}" || failures=$((failures + 1))
    done

    return "${failures}"
}

run_gradient_test() {
    local status=0

    if [[ "$(solids4Foam::foamFlavour)" != "com" ]]; then
        echo "SKIP: leastSquaresS4f widens the stencil across processor boundaries only"
        echo "      on OpenFOAM.com, so the parallel gradient is not compared with the"
        echo "      serial one"
        return 0
    fi

    solids4Foam::requireTestApp Test-leastSquaresS4fGrad || status=$?
    if (( status != 0 )); then
        return $((status - 1))
    fi

    mkdir -p "${REGRESSION_ROOT}"
    run_gradient_cases > "${REGRESSION_ROOT}/log.gradient" 2>&1
    status=$?
    if (( status != 0 )); then
        echo "FAIL: gradient: a run failed (see ${GRADIENT_CASE_DIR})"
        tail -n 5 "${REGRESSION_ROOT}/log.gradient"
        return 1
    fi

    check_gradient_cases
}

# ------------------------------------------------------------
# Checks
# ------------------------------------------------------------

failures=0

if [ "$CHECK_ONLY" = false ]; then
    echo
    echo "------------------------------------------------------------"
    echo "Testing the leastSquaresS4f gradient in serial and parallel"
    echo "------------------------------------------------------------"

    # Not in an if or an || list, where the set -e of run_gradient_cases would
    # have no effect
    set +e
    run_gradient_test
    gradient_failures=$?
    set -e
    failures=$((failures + gradient_failures))
fi

if [ "$CHECK_ONLY" = false ]; then
    for approach in "${APPROACHES[@]}"; do
        echo
        echo "------------------------------------------------------------"
        echo "Testing approach: ${approach}"
        echo "------------------------------------------------------------"

        select_run_approach "${approach}"
        ( cd "${CASE_DIR}" && ./Allclean > /dev/null 2>&1 ) || true

        if [[ "${RUN_MODE}" == "parallel" ]]; then
            # In a subshell, as it exits where the case cannot run
            ( run_parallel_case ) \
                > "${CASE_DIR}/${ALLRUN_LOGFILE}" 2>&1
        else
            (
                cd "${CASE_DIR}"
                ./Allrun "${RUN_APPROACH}" \
                    > "${ALLRUN_LOGFILE}" 2>&1
            )
        fi

        if solids4Foam::regressionCaseSkipped "${CASE_DIR}/${ALLRUN_LOGFILE}"; then
            echo "Skipping ${approach} because it is unavailable in this environment"
            continue
        fi

        if [[ "${approach}" == highOrder-*-parallel ]]; then
            least_squares_type="${approach#highOrder-}"
            least_squares_type="${least_squares_type%-parallel}"

            if ! run_parallel_high_order_grad_test "${least_squares_type}"; then
                failures=$((failures + 1))
            fi
        fi

        if ! check_solver_extrema "${approach}"; then
            failures=$((failures + 1))
        fi
    done
else
    if solids4Foam::regressionCaseSkipped "${CASE_DIR}/${ALLRUN_LOGFILE}"; then
        echo "Skipping regression checks because the tutorial skipped in this environment"
        exit 0
    fi

    if ! check_solver_extrema "check-only"; then
        failures=$((failures + 1))
    fi
fi

# Clean case again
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
