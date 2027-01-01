#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
CASE_DIR="${REGRESSION_ROOT}/main"

# Source solids4Foam scripts
source "${SCRIPT_DIR}/../../../../applications/scripts/solids4FoamScripts.sh"
solids4Foam::requireGnuSed

# ============================================================
# cooksMembrane regression test
# Checks the top-right corner displacement in the elastoplastic case, the
# displacement of a traction patch over many load increments in an elastic
# version of the case, and, with mpirun, a parallel run in which one processor
# holds no cells (the 2-D point correction, twoDPointCorrectorS4f).
# ============================================================

# The mesh-converged value is about 7.4 mm
TOP_RIGHT_MIN=0.0059
TOP_RIGHT_MAX=0.0063

ALLRUN_LOGFILE="log.Allrun"
DISP_FILE="postProcessing/0/solidPointDisplacement_pointDisp.dat"

echo "============================================================"
echo "cooksMembrane regression test"
echo "Top-right displacement in [${TOP_RIGHT_MIN}, ${TOP_RIGHT_MAX}] m"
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
    prepare_case
    ( cd "${CASE_DIR}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 )
else
    echo "Running in check-only mode: skipping Allclean and Allrun"
fi

if [[ ! -f "${CASE_DIR}/${DISP_FILE}" ]]; then
    echo "FAIL: Could not find ${DISP_FILE}"
    exit 1
fi

top_right_disp=$(awk 'END {print $5}' "${CASE_DIR}/${DISP_FILE}")

if [[ -z "${top_right_disp}" ]]; then
    echo "FAIL: Could not extract top-right displacement"
    exit 1
fi

failures=0

if awk "BEGIN {exit !(${top_right_disp} >= ${TOP_RIGHT_MIN} && ${top_right_disp} <= ${TOP_RIGHT_MAX})}"; then
    printf "PASS: Top-right displacement = %.6g\n" "${top_right_disp}"
else
    printf "FAIL: Top-right displacement = %.6g\n" "${top_right_disp}"
    failures=$((failures + 1))
fi

# ------------------------------------------------------------
# accumulateStabilisation
# ------------------------------------------------------------
# With this option, the tip displacement must not depend on the number of load
# increments. Without it, it changes by about a fifth from 30 to 120 increments.
# A run that is continued from the plastic range, and a parallel run, must give
# the same displacement, and a run cannot be continued without the
# stabilisation of the earlier increments
STABILISATION_STEP_REL_TOL=0.02
STABILISATION_RESTART_REL_TOL=1e-6
STABILISATION_PARALLEL_REL_TOL=1e-4

# Create the case regressionTests/<$1> with the time step $2
prepare_stabilisation_case() {
    local d="${REGRESSION_ROOT}/$1"

    rm -rf "${d}" || return 1
    mkdir -p "${d}" || return 1
    for item in 0 constant system; do
        cp -a "${SCRIPT_DIR}/${item}" "${d}/" || return 1
    done

    ( cd "${d}" && solids4Foam::convertCaseFormat . \
        > log.convertCaseFormat 2>&1 ) || return 1

    "${SOLIDS4FOAM_SED}" -i \
        "s/^deltaT .*/deltaT          $2;/; s/^writeInterval .*/writeInterval   6;/; s/^purgeWrite .*/purgeWrite      0;/; s/^writePrecision .*/writePrecision  16;/; s/^writeControl .*/writeControl    runTime;/" \
        "${d}/system/controlDict" || return 1
    "${SOLIDS4FOAM_SED}" -i \
        "s/^    nCorrectors .*/    accumulateStabilisation yes;\n    restart                 yes;\n&/" \
        "${d}/constant/solidProperties" || return 1

    if ! grep -q "accumulateStabilisation yes;" \
        "${d}/constant/solidProperties" \
        || ! grep -q "^deltaT          $2;" "${d}/system/controlDict"
    then
        return 1
    fi

    ( cd "${d}" && blockMesh > log.blockMesh 2>&1 )
}

# Print the magnitude of the tip displacement of regressionTests/<$1> at the
# end time, if it was reached. The output is in the directory of the start time
stabilisation_tip() {
    local file
    file=$(find "${REGRESSION_ROOT}/$1/postProcessing" \
        -name solidPointDisplacement_pointDisp.dat 2>/dev/null | head -n 1)

    if [[ -n "${file}" ]]; then
        awk '!/^#/ {t = $1; v = $5} END {if (t == 30) print v}' "${file}"
    fi
}

# Compare the tip displacements $2 and $3, with the relative tolerance $4
check_stabilisation_tip() {
    if [[ -n "$2" && -n "$3" ]] && awk -v a="$2" -v b="$3" -v tol="$4" \
        'BEGIN {exit !(a > 0 && (a - b)^2 <= (tol*a)^2)}'
    then
        echo "PASS: accumulateStabilisation: $1 (${3} vs ${2})"
        return 0
    fi

    echo "FAIL: accumulateStabilisation: $1 ('${3}' vs '${2}')"
    return 1
}

run_accumulated_stabilisation_test() {
    local result=0

    # Called under 'if !', where set -e does not apply
    if [ "$CHECK_ONLY" = false ]; then
        if ! prepare_stabilisation_case stabilisation30 1 \
            || ! prepare_stabilisation_case stabilisation120 0.25
        then
            echo "FAIL: accumulateStabilisation: could not set up the cases"
            return 1
        fi

        local name
        for name in stabilisation30 stabilisation120; do
            if ! ( cd "${REGRESSION_ROOT}/${name}" \
                && solids4Foam > log.solids4Foam 2>&1 )
            then
                echo "FAIL: accumulateStabilisation: ${name} did not finish"
                return 1
            fi
        done

        # Continue from t = 24
        local r="${REGRESSION_ROOT}/stabilisationRestart"
        local m="${REGRESSION_ROOT}/stabilisationMissing"
        rm -rf "${r}" "${m}"
        cp -a "${REGRESSION_ROOT}/stabilisation30" "${r}" || return 1
        rm -rf "${r}/30" "${r}/postProcessing"
        "${SOLIDS4FOAM_SED}" -i \
            "s/^startFrom .*/startFrom       latestTime;/" \
            "${r}/system/controlDict" || return 1
        cp -a "${r}" "${m}" || return 1
        rm -f "${m}/24/stabilisationTraction"

        ( cd "${r}" && solids4Foam > log.solids4Foam 2>&1 ) || true

        if ( cd "${m}" && solids4Foam > log.solids4Foam 2>&1 ); then
            echo "FAIL: accumulateStabilisation: continued without its data"
            result=1
        fi
    fi

    local tip_30
    tip_30=$(stabilisation_tip stabilisation30)

    # On foam-extend, the displacement depends on the number of increments for
    # another reason too: the mesh moves with an error of the displacement on
    # traction patches, which each increment adds to
    if [[ "$(solids4Foam::foamFlavour)" == "foamextend" ]]; then
        echo "SKIP: accumulateStabilisation: 120 increments (foam-extend)"
    else
        check_stabilisation_tip "120 increments give the same as 30" \
            "${tip_30}" "$(stabilisation_tip stabilisation120)" \
            "${STABILISATION_STEP_REL_TOL}" || result=1
    fi

    check_stabilisation_tip "a continued run gives the same" \
        "${tip_30}" "$(stabilisation_tip stabilisationRestart)" \
        "${STABILISATION_RESTART_REL_TOL}" || result=1

    if grep -a -q "stabilisationTraction is not there" \
        "${REGRESSION_ROOT}/stabilisationMissing/log.solids4Foam" 2>/dev/null
    then
        echo "PASS: accumulateStabilisation: refuses when its data is missing"
    else
        echo "FAIL: accumulateStabilisation: no message for the missing data"
        result=1
    fi

    if ! command -v mpirun > /dev/null 2>&1; then
        echo "SKIP: accumulateStabilisation in parallel (no mpirun)"
        return ${result}
    fi

    if [ "$CHECK_ONLY" = false ]; then
        local p="${REGRESSION_ROOT}/stabilisationParallel"
        if ! prepare_stabilisation_case stabilisationParallel 1; then
            echo "FAIL: accumulateStabilisation: could not set up the cases"
            return 1
        fi

        cat > "${p}/system/decomposeParDict" << EOD
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 2;
method simple;
simpleCoeffs { n (2 1 1); delta 0.001; }
EOD
        ( cd "${p}" && decomposePar > log.decomposePar 2>&1 \
            && mpirun -np 2 solids4Foam -parallel > log.par 2>&1 ) || true
    fi

    check_stabilisation_tip "a parallel run gives the same" \
        "${tip_30}" "$(stabilisation_tip stabilisationParallel)" \
        "${STABILISATION_PARALLEL_REL_TOL}" || result=1

    return ${result}
}

if ! run_accumulated_stabilisation_test; then
    failures=$((failures + 1))
fi

# ------------------------------------------------------------
# A processor with no cells
# ------------------------------------------------------------
# The whole mesh is decomposed onto processor0 and processor1 is left empty.
# The 2-D point correction must then work on a processor with no empty faces:
# perturbMeshPoints, which moves the points, must run, and the updated
# Lagrangian solid model, which moves the mesh each time step, must give the
# serial answer. OpenFOAM's twoDPointCorrector stops on the empty processor
# ("Cannot determine normal vector from patches")
EMPTY_END_TIME=5

# A deadlock fails the test instead of blocking the suite (where timeout
# exists, e.g. Linux and macOS with coreutils)
EMPTY_TIMEOUT=600

run_bounded() {
    if command -v timeout > /dev/null 2>&1; then
        timeout "${EMPTY_TIMEOUT}" "$@"
    elif command -v gtimeout > /dev/null 2>&1; then
        gtimeout "${EMPTY_TIMEOUT}" "$@"
    else
        "$@"
    fi
}

run_empty_processor_test() {
    if ! command -v mpirun > /dev/null 2>&1; then
        echo "SKIP: empty processor (no mpirun)"
        return 0
    fi

    # foam-extend cannot build a 2-D mesh on a processor with no cells:
    # polyMesh::calcDirections stops ("Some processors detect different
    # empty (2-D) directions") before any solids4foam code runs
    if [[ "${WM_PROJECT:-}" == "foam" ]]; then
        echo "SKIP: empty processor (foam-extend's polyMesh::calcDirections)"
        return 0
    fi

    local d="${REGRESSION_ROOT}/emptyProcessor"
    local s="${REGRESSION_ROOT}/emptyProcessorSerial"
    local p="${REGRESSION_ROOT}/emptyProcessorPerturb"
    # Called under 'if !', where set -e does not apply: every setup step
    # returns on failure
    rm -rf "${d}" "${s}" "${p}" || return 1
    mkdir -p "${d}" || return 1
    for item in 0 constant system; do
        cp -a "${SCRIPT_DIR}/${item}" "${d}/" || return 1
    done

    # As in Allrun: e.g. foam-extend reads the blockMeshDict from
    # constant/polyMesh
    if ! ( cd "${d}" && solids4Foam::convertCaseFormat . \
        > log.convertCaseFormat 2>&1 )
    then
        echo "FAIL: empty processor: could not convert the case format"
        return 1
    fi

    "${SOLIDS4FOAM_SED}" -i.bak \
        "s/^endTime .*/endTime         ${EMPTY_END_TIME};/; s/^writeInterval .*/writeInterval   ${EMPTY_END_TIME};/" \
        "${d}/system/controlDict" || return 1
    rm -f "${d}/system/controlDict.bak"

    if ! grep -q "^endTime         ${EMPTY_END_TIME};" "${d}/system/controlDict"
    then
        echo "FAIL: empty processor: could not set the end time"
        return 1
    fi

    if ! ( cd "${d}" && blockMesh > log.blockMesh 2>&1 ); then
        echo "FAIL: empty processor: blockMesh failed"
        return 1
    fi

    local n_cells
    n_cells=$(awk '/nCells:/ {print $2; exit}' "${d}/log.blockMesh")
    if [[ -z "${n_cells}" ]]; then
        echo "FAIL: empty processor: could not read the number of cells"
        return 1
    fi

    {
        echo 'FoamFile { version 2.0; format ascii; class labelList;'
        echo '    object cellDecomposition; }'
        echo "${n_cells}"
        echo '('
        awk -v n="${n_cells}" 'BEGIN {for (i = 0; i < n; i++) print 0}'
        echo ')'
    } > "${d}/constant/cellDecomposition" || return 1

    cat > "${d}/system/decomposeParDict" << EOD
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 2;
method manual;
coeffs { dataFile "cellDecomposition"; }
manualCoeffs { dataFile "cellDecomposition"; }
EOD
    [[ $? -eq 0 ]] || return 1

    cat > "${d}/system/perturbMeshPointsDict" << EOD
FoamFile { version 2.0; format ascii; class dictionary; object perturbMeshPointsDict; }
scaleFactor (0.1 0.1 0);
Gaussian no;
seed 1;
minCos 0.7;
fixedPatches ();
EOD
    [[ $? -eq 0 ]] || return 1

    cp -a "${d}" "${s}" || return 1

    if ! ( cd "${s}" && solids4Foam > log.solids4Foam 2>&1 ); then
        echo "FAIL: empty processor: the serial run failed"
        return 1
    fi

    if ! ( cd "${d}" && decomposePar > log.decomposePar 2>&1 ); then
        echo "FAIL: empty processor: decomposePar failed"
        return 1
    fi

    cp -a "${d}" "${p}" || return 1

    if ( cd "${p}" \
        && run_bounded mpirun -np 2 perturbMeshPoints -parallel \
            > log.perturbMeshPoints 2>&1 )
    then
        echo "PASS: empty processor: perturbMeshPoints runs in parallel"
    else
        echo "FAIL: empty processor: perturbMeshPoints failed in parallel"
        grep -a -m1 -A3 "FOAM FATAL" "${p}/log.perturbMeshPoints" || true
        return 1
    fi

    if ! ( cd "${d}" \
        && run_bounded mpirun -np 2 solids4Foam -parallel > log.par 2>&1 )
    then
        echo "FAIL: empty processor: the parallel run failed"
        grep -a -m1 -A3 "FOAM FATAL" "${d}/log.par" || true
        return 1
    fi

    local a b
    a=$(awk 'END {print $5}' "${s}/${DISP_FILE}")
    b=$(awk 'END {print $5}' "${d}/${DISP_FILE}")

    if [[ -z "${a}" || -z "${b}" ]]; then
        echo "FAIL: empty processor: could not extract the displacements"
        return 1
    fi

    if awk "BEGIN {exit !((${a} - ${b})^2 <= (1e-8*${a})^2)}"; then
        printf "PASS: empty processor: parallel matches serial (%.10g vs %.10g)\n" \
            "${a}" "${b}"
    else
        printf "FAIL: empty processor: parallel differs from serial (%.10g vs %.10g)\n" \
            "${a}" "${b}"
        return 1
    fi

    return 0
}

# ------------------------------------------------------------
# Displacement of a traction patch over many load increments
# ------------------------------------------------------------
# An elastic version of the case with a larger load and small increments. The
# displacement D of the loaded patch must follow the patch faces, which move
# with the mesh, and the tip displacement must not depend on an error of the
# patch displacement increment. An error that is added in each increment fails
# both, the second one where the points are interpolated from the patch values
# (foam-extend).
ELASTIC_DELTA_T=0.25
ELASTIC_TRACTION=9.375e+06

# Largest distance between D and the displacement of the faces, relative to the
# tip displacement
PATCH_D_REL_TOL=0.01

# The tip displacement of OpenFOAM.com v2512
ELASTIC_TIP_REF=0.016621
ELASTIC_TIP_REL_TOL=0.02

run_patch_displacement_test() {
    local d="${REGRESSION_ROOT}/patchDisplacement"

    # Called under 'if !', where set -e does not apply
    if [ "$CHECK_ONLY" = false ]; then
        rm -rf "${d}" || return 1
        mkdir -p "${d}" || return 1
        for item in 0 constant system; do
            cp -a "${SCRIPT_DIR}/${item}" "${d}/" || return 1
        done

        if ! ( cd "${d}" && solids4Foam::convertCaseFormat . \
            > log.convertCaseFormat 2>&1 )
        then
            echo "FAIL: patch displacement: could not convert the case format"
            return 1
        fi

        "${SOLIDS4FOAM_SED}" -i \
            "s/^deltaT .*/deltaT          ${ELASTIC_DELTA_T};/; s/^writeInterval .*/writeInterval   120;/; s/^writePrecision .*/writePrecision  10;/" \
            "${d}/system/controlDict" || return 1
        "${SOLIDS4FOAM_SED}" -i \
            "s/neoHookeanElasticMisesPlastic/neoHookeanElastic/" \
            "${d}/constant/mechanicalProperties" || return 1
        "${SOLIDS4FOAM_SED}" -i "s/312500/${ELASTIC_TRACTION}/" \
            "${d}/constant/timeVsTraction" || return 1

        if ! grep -q "neoHookeanElastic;" "${d}/constant/mechanicalProperties" \
            || ! grep -q "${ELASTIC_TRACTION}" "${d}/constant/timeVsTraction" \
            || ! grep -q "^deltaT          ${ELASTIC_DELTA_T};" \
                "${d}/system/controlDict"
        then
            echo "FAIL: patch displacement: could not set up the case"
            return 1
        fi

        if ! ( cd "${d}" && blockMesh > log.blockMesh 2>&1 \
            && solids4Foam > log.solids4Foam 2>&1 )
        then
            echo "FAIL: patch displacement: the run failed"
            grep -a -m1 -A3 "FOAM FATAL" "${d}/log.solids4Foam" || true
            return 1
        fi
    fi

    local tip
    tip=$(awk '!/^#/ {t = $1; v = $5} END {if (t == 30) print v}' \
        "${d}/${DISP_FILE}" 2>/dev/null)

    if [[ -z "${tip}" ]]; then
        echo "FAIL: patch displacement: could not extract the tip displacement"
        return 1
    fi

    # Largest |D - (Cf - Cf at the start)| of the patch, with the face centres
    # as the averages of the four points
    local distance
    distance=$(awk '
        # Numbers in parentheses, e.g. "(1 2 3)" and "4(1 2 3 4)"
        function split_list(s) {
            sub(/^[^(]*[(]/, "", s); sub(/[)].*/, "", s)
            return split(s, v, " ")
        }
        FNR == 1 {file++; n = 0}
        file == 1 && $1 == "right" {in_patch = 1}
        file == 1 && in_patch && $1 == "nFaces" {n_faces = $2 + 0}
        file == 1 && in_patch && $1 == "startFace" {
            start = $2 + 0; in_patch = 0
        }
        file == 2 && /^ *[0-9]+ *[(].*[)]/ {
            if (n >= start && n < start + n_faces) {
                if (split_list($0) != 4) {bad = 1}
                for (i = 1; i <= 4; i++) face[n - start, i] = v[i]
            }
            n++
        }
        (file == 3 || file == 4) && /^ *[(][^()]+[)] *$/ {
            split_list($0)
            for (i = 1; i <= 3; i++) x[file, n, i] = v[i]
            n++
        }
        file == 5 && $1 == "boundaryField" {in_boundary = 1}
        file == 5 && in_boundary && $1 == "right" {in_right = 1}
        file == 5 && in_right && $1 == "value" {in_value = 1}
        file == 5 && in_value && /^ *[(][^()]+[)] *$/ && n < n_faces {
            split_list($0)
            sum = 0
            for (i = 1; i <= 3; i++) {
                u = 0
                for (j = 1; j <= 4; j++) {
                    p = face[n, j]
                    u += (x[4, p, i] - x[3, p, i])/4
                }
                sum += (v[i] - u)^2
            }
            if (sum > max) max = sum
            n++
        }
        END {if (!bad && n_faces > 0 && n == n_faces) print sqrt(max)}
        ' "${d}/constant/polyMesh/boundary" "${d}/constant/polyMesh/faces" \
        "${d}/constant/polyMesh/points" "${d}/30/polyMesh/points" "${d}/30/D" \
        2>/dev/null)

    if [[ -z "${distance}" ]]; then
        echo "FAIL: patch displacement: could not compare D with the faces"
        return 1
    fi

    local result=0

    if awk "BEGIN {exit !(${distance} <= ${PATCH_D_REL_TOL}*${tip})}"; then
        printf "PASS: patch displacement: D follows the faces (%.3g of %.6g m)\n" \
            "${distance}" "${tip}"
    else
        printf "FAIL: patch displacement: D is %.3g m from the faces, tip %.6g m\n" \
            "${distance}" "${tip}"
        result=1
    fi

    if awk "BEGIN {exit !((${tip} - ${ELASTIC_TIP_REF})^2 \
        <= (${ELASTIC_TIP_REL_TOL}*${ELASTIC_TIP_REF})^2)}"
    then
        printf "PASS: patch displacement: elastic tip displacement %.6g (%.6g)\n" \
            "${tip}" "${ELASTIC_TIP_REF}"
    else
        printf "FAIL: patch displacement: elastic tip displacement %.6g (%.6g)\n" \
            "${tip}" "${ELASTIC_TIP_REF}"
        result=1
    fi

    return ${result}
}

if ! run_patch_displacement_test; then
    failures=$((failures + 1))
fi

if [ "$CHECK_ONLY" = false ]; then
    if ! run_empty_processor_test; then
        failures=$((failures + 1))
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
