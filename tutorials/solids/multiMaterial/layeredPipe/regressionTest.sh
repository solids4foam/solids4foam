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
# layeredPipe regression test
# Compares sampled transformed stresses against the analytical
# cylinder solution used by the tutorial plots.
# ============================================================

RADIUS_STRESS_ERR_MAX=0.03
THETA_POINT_ERR_MAX=0.01

# The point displacement of the removed legacy mechanicalModel, as the max and
# mean component magnitude of its final pointD, from the last commit that had
# it (mcl-stage8-coverage, c3a92b3d). The two are different discretisations -
# the legacy model took its gradient per material on sub-meshes, the framework
# takes it from the material-aware leastSquaresS4f scheme on the whole mesh -
# so their cell displacements differ by about 1.5e-3 of the largest
# displacement, and the point displacements by 1.5e-3 on both foam-extend 4.1
# and OpenFOAM.com v2512. Interpolating the framework displacement to the
# points with foam-extend's least squares fit, which straddles the interface,
# instead puts the difference at 4.9e-3, so the 3e-3 threshold the two were
# compared with separates the two. These are OpenFOAM.com v2512's; foam-extend
# 4.1's differ by 6e-5, well inside it. The legacy model never ran this case
# on OpenFOAM.org, so there it is not compared
REF_POINT_D_MAX=1.62294e-07
REF_POINT_D_MEAN=3.77074821948899e-08
POINT_D_REF_REL_MAX=3e-3

# The parallel arms against the serial arm. The solver is
# not decomposition invariant to round-off with any gradient scheme: a single
# material on this mesh differs from serial by 3.5e-5 in D (interface
# decomposition) and 4.9e-5 with leastSquares, 8.2e-5 with leastSquaresS4f
# (simple), on the legacy path and the framework alike. Two materials measure
# 1.4e-5 on the interface decomposition, where no processor face crosses the
# interface, but 3.5e-4 on the simple one, where the processor boundary cuts
# across it - four times the one-material baseline, on foam-extend 4.1 and
# OpenFOAM.com v2512 alike. That excess is the multi-material path's own
# decomposition dependence where a processor boundary meets the interface,
# tracked in #470; this bound holds it where it is
PARALLEL_REL_MAX=5e-4

# High-order arms: the largest displacement error against the analytical
# solution, relative to the largest displacement, taken against the cell
# averages for kExactLeastSquares, whose unknowns they are, and against the
# cell-centre values for the other schemes. The second-order discretisation
# gives 1.6e-3 on this mesh, the high-order one about 5e-5 with each scheme.
# Listing the materials in the other order must give the same field
HIGH_ORDER_D_ERR_MAX=1e-4
HIGH_ORDER_ORDER_REL_MAX=1e-10
# Krylov iterations of the whole high-order solve: about 20 with the default
# interface stabilisation, thousands (or a stall) when it is too weak
HIGH_ORDER_KSP_MAX=200
# Parallel against serial, with the material interface on the processor
# boundary or with the processor boundary cutting across it: the two agree to
# the solver tolerance (about 1e-9 here), and the bound leaves a margin
HIGH_ORDER_PARALLEL_REL_MAX=1e-7
# The high-order Jacobian (highOrderJacobian true), which with two materials
# assembles both sides of each interface face. Krylov iterations of the whole
# solve in serial: 1 with each scheme, as the problem is linear (4 with
# kExactLeastSquares and pointLeastSquares when the symmetry-face rows keep
# the shear traction), against about 20 with the compact Jacobian of the
# matrix-free arms. With the interface decomposition every interface face is
# a processor face, which each processor assembles from its own side only,
# with its own material and weight: 40 with movingLeastSquares and 45 with
# the other two, against 46 and 90 with the compact Jacobian. Its answer is
# the matrix-free arm's to the solver tolerance
HIGH_ORDER_JACOBIAN_KSP_MAX=3
HIGH_ORDER_JACOBIAN_PARALLEL_KSP_MAX=200
HIGH_ORDER_JACOBIAN_REL_MAX=1e-7
# The high-order variant in parallel with Allrun's own preconditioner,
# BoomerAMG, on the simple decomposition: about 70 Krylov iterations, against
# about 260 with block Jacobi and LU
HIGH_ORDER_BOOMERAMG_KSP_MAX=120
# The plate with a thin soft inclusion, parallel against serial in D and
# sigma: the stencils are those of the serial run, so the two agree to
# round-off (about 1e-14 measured, with a tight solver tolerance). A stencil
# that reaches across the inclusion in parallel differs by about 1e-2 in D
INCLUSION_PARALLEL_REL_MAX=1e-9
# A restart of the plastic plate against the uninterrupted run: the same
# computation, so equal to round-off (about 3e-14 measured). Restarting with
# the neighbour-side plastic strain zeroed differs by about 2e-5
RESTART_REL_MAX=1e-8

R1=0.05
R2=0.07
R3=0.1
E1=20e9
E2=200e9
NU1=0.35
NU2=0.3
PLOAD=1e5

SOLVER_LOGFILE="log.solids4Foam"
ALLRUN_LOGFILE="log.Allrun"
CONSTITUTIVE_LOGFILE="log.Test-mechanicalConstitutiveLaw"

echo "============================================================"
echo "layeredPipe regression test"
echo "Max radial stress error  < ${RADIUS_STRESS_ERR_MAX}"
echo "Outer-point theta error  < ${THETA_POINT_ERR_MAX}"
echo "Plus the mechanicalConstitutiveLaw framework checks"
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

sample_file() {
    local preferred
    preferred="$(find "${CASE_DIR}" -name 'line_sigma:Transformed.xy' | sort | tail -n 1)"
    if [[ -n "${preferred}" ]]; then
        printf '%s\n' "${preferred}"
        return 0
    fi

    find "${CASE_DIR}" -name 'sigma:Transformed' | sort | tail -n 1
}

# Exercise the mechanicalConstitutiveLawManager evaluation paths on this case.
# This tutorial is used because it is the only one with more than one material,
# and the manager's integration-point addressing is per material. The solid
# models can now take their stress from the framework, so this is no longer its
# only runtime coverage, but it remains the only multi-material coverage
run_constitutive_test() {
    # A skip where the application is not built, and a failure in CI, where
    # it always is
    solids4Foam::requireTestApp Test-mechanicalConstitutiveLaw \
        || return $(( $? - 1 ))

    if [[ ! -d "${CASE_DIR}/constant/polyMesh" ]]; then
        echo "SKIP: mechanicalConstitutiveLaw checks (case has no mesh)"
        return 0
    fi

    if ( cd "${CASE_DIR}" && Test-mechanicalConstitutiveLaw \
            > "${CONSTITUTIVE_LOGFILE}" 2>&1 )
    then
        local n_passed
        n_passed=$(grep -c 'PASS:' "${CASE_DIR}/${CONSTITUTIVE_LOGFILE}" || true)

        if (( n_passed == 0 )); then
            # The test exited zero but reported nothing: it did not run the
            # checks it is here for, so this is a failure, not a skip
            echo "FAIL: mechanicalConstitutiveLaw checks (no checks reported)"
            return 1
        fi

        echo "PASS: mechanicalConstitutiveLaw checks (${n_passed} checks)"
        return 0
    fi

    echo "FAIL: mechanicalConstitutiveLaw checks"
    grep 'FAIL:' "${CASE_DIR}/${CONSTITUTIVE_LOGFILE}" || true
    return 1
}

# The largest pointwise difference between two fields' internal values,
# relative to the first's largest magnitude, and both largest magnitudes, as
# "rel<TAB>max1<TAB>max2"
compare_internal_vector_fields() {
    local a b
    a=$(solids4Foam::internalFieldValues "$1") || return 1
    b=$(solids4Foam::internalFieldValues "$2") || return 1

    paste <(echo "${a}") <(echo "${b}") | awk '
        NF != 2 {
            print "different internalField sizes" > "/dev/stderr"
            bad = 1
            exit 1
        }
        {
            d = $1 - $2; if (d < 0) d = -d; if (d > maxDiff) maxDiff = d
            x = ($1 < 0 ? -$1 : $1); if (x > maxA) maxA = x
            y = ($2 < 0 ? -$2 : $2); if (y > maxB) maxB = y
        }
        END {
            if (bad) exit 1
            printf "%.10g\t%.10g\t%.10g\n", (maxA ? maxDiff/maxA : maxDiff), maxA, maxB
        }'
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
    ( cd "${CASE_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
    ( cd "${CASE_DIR}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 )
else
    echo "Running in check-only mode: skipping Allclean and Allrun"
fi

if solids4Foam::regressionCaseSkipped "${CASE_DIR}/${ALLRUN_LOGFILE}"; then
    echo "Skipping regression checks because the tutorial skipped in this environment"
    exit 0
fi

DATA_FILE="$(sample_file)"

if [[ -z "${DATA_FILE}" || ! -f "${DATA_FILE}" ]]; then
    echo "FAIL: Could not find sampled stress data"
    exit 1
fi

compute_radial_err() {
    awk -v r1="${R1}" -v r2="${R2}" -v r3="${R3}" \
        -v e1="${E1}" -v e2="${E2}" -v nu1="${NU1}" -v nu2="${NU2}" \
        -v p="${PLOAD}" '
    function abs(x) { return x < 0 ? -x : x }
    BEGIN {
        pint = (2*r1*r1*p/(e1*(r2*r2-r1*r1))) / (((1.0/e2)*(((r3*r3+r2*r2)/(r3*r3-r2*r2))+nu2)) + ((1.0/e1)*(((r2*r2+r1*r1)/(r2*r2-r1*r1))-nu1)))
        maxRad = 0
    }
    NF >= 5 {
        r = $1
        sigmaR = $2

        if (r < r2) {
            sigmaRAnal = (r1*r1*p - r2*r2*pint + (pint-p)*(r1*r2/r)^2) / (r2*r2-r1*r1)
        } else {
            sigmaRAnal = (r2*r2*pint - pint*(r2*r3/r)^2) / (r3*r3-r2*r2)
        }

        radialErr = abs(sigmaR - sigmaRAnal) / p
        if (radialErr > maxRad) {
            maxRad = radialErr
        }
    }
    END {
        printf "%.12g\n", maxRad
    }
    ' "$1"
}

max_radial_err="$(compute_radial_err "${DATA_FILE}")"

outer_theta_err="$(awk -v r1="${R1}" -v r2="${R2}" -v r3="${R3}" \
        -v e1="${E1}" -v e2="${E2}" -v nu1="${NU1}" -v nu2="${NU2}" -v p="${PLOAD}" '
    function abs(x) { return x < 0 ? -x : x }
    BEGIN {
        pint = (2*r1*r1*p/(e1*(r2*r2-r1*r1))) / (((1.0/e2)*(((r3*r3+r2*r2)/(r3*r3-r2*r2))+nu2)) + ((1.0/e1)*(((r2*r2+r1*r1)/(r2*r2-r1*r1))-nu1)))
        lastThetaAnal = 0
        lastThetaSample = 0
    }
    NF >= 5 {
        r = $1
        sigmaTheta = $5

        if (r < r2) {
            sigmaThetaAnal = (r1*r1*p - r2*r2*pint - (pint-p)*(r1*r2/r)^2) / (r2*r2-r1*r1)
        } else {
            sigmaThetaAnal = (r2*r2*pint + pint*(r2*r3/r)^2) / (r3*r3-r2*r2)
        }

        lastThetaAnal = sigmaThetaAnal
        lastThetaSample = sigmaTheta
    }
    END {
        thetaErr = abs(lastThetaSample - lastThetaAnal) / p
        printf "%.12g\n", thetaErr
    }
    ' "${DATA_FILE}")"

if [[ -z "${max_radial_err}" || -z "${outer_theta_err}" ]]; then
    echo "FAIL: Could not extract regression errors"
    exit 1
fi

failures=0

if awk "BEGIN {exit !(${max_radial_err} < ${RADIUS_STRESS_ERR_MAX})}"; then
    printf "PASS: Max radial stress error = %.6g\n" "${max_radial_err}"
else
    printf "FAIL: Max radial stress error = %.6g\n" "${max_radial_err}"
    failures=$((failures + 1))
fi

if awk "BEGIN {exit !(${outer_theta_err} < ${THETA_POINT_ERR_MAX})}"; then
    printf "PASS: Outer-point theta error = %.6g\n" "${outer_theta_err}"
else
    printf "FAIL: Outer-point theta error = %.6g\n" "${outer_theta_err}"
    failures=$((failures + 1))
fi

if ! run_constitutive_test; then
    failures=$((failures + 1))
fi

# ------------------------------------------------------------
# Against the legacy answer
# ------------------------------------------------------------
# Two materials sharing an interface, which is the combination the framework
# exists to handle without the legacy per-material subMeshes. The tutorial
# pairs the framework with the material-aware leastSquaresS4f gradient; that
# pairing is the replacement for the subMesh machinery, and routing the
# framework through the subMeshes instead put the radial stress error at
# 0.0305 against the tolerance of 0.03.
#
# The point displacement is where the two part company: the legacy model
# interpolated per material on its sub-meshes, and the framework on the whole
# mesh, extrapolating each cell with its own material's gradient. The stress
# above does not see it, as this solid model does not feed the point
# displacement back into the solution, so it is compared directly
if [ "$CHECK_ONLY" = false ]; then
    if ! grep -q "Selecting mechanical constitutive law" \
        "${CASE_DIR}/${SOLVER_LOGFILE}" 2>/dev/null
    then
        echo "FAIL: the case constructed no mechanical constitutive law"
        failures=$((failures + 1))
    elif [[ "$(solids4Foam::foamFlavour)" == org ]]; then
        echo "SKIP: pointD against the reference: none on OpenFOAM.org"
    elif ! solids4Foam::checkFieldNorms "pointD" \
        "${CASE_DIR}/$(solids4Foam::latestTime "${CASE_DIR}")/pointD" \
        "${REF_POINT_D_MAX}" "${REF_POINT_D_MEAN}" \
        "${POINT_D_REF_REL_MAX}"
    then
        failures=$((failures + 1))
    fi
fi

# ------------------------------------------------------------
# The framework's multi-material path in parallel
# ------------------------------------------------------------
# Two decompositions: one whose processor boundary is the material interface,
# so an interface face is a processor face on both sides, and a simple one
# whose processor boundaries cut across the interface, so the material
# filter meets processor faces of both materials. Each is held to the
# analytical bound and to the serial arm
run_parallel_arm() {
    local decomposition="$1"
    local arm="parallel-${decomposition}"
    local dir="${REGRESSION_ROOT}/${arm}"
    local item

    rm -rf "${dir}"; mkdir -p "${dir}"
    for item in "${SCRIPT_DIR}"/*; do
        [[ "$(basename "${item}")" == "regressionTests" ]] && continue
        cp -a "${item}" "${dir}/"
    done

    ( cd "${dir}" && ./Allclean > /dev/null 2>&1 ) || true
    ( cd "${dir}" && ./Allrun parallel "${decomposition}" \
        > "${ALLRUN_LOGFILE}" 2>&1 ) || true

    if solids4Foam::regressionCaseSkipped "${dir}/${ALLRUN_LOGFILE}"
    then
        echo "SKIP: ${arm} does not run in this environment"
        return
    fi

    if ! grep -q "Selecting mechanical constitutive law" \
        "${dir}/${SOLVER_LOGFILE}" 2>/dev/null
    then
        echo "FAIL: ${arm}: did not use the framework"
        failures=$((failures + 1))
        return
    fi

    if [[ ! -d "${dir}/processor1" ]]
    then
        echo "FAIL: ${arm}: did not run in parallel"
        failures=$((failures + 1))
        return
    fi

    # The interface decomposition is only the test it claims to be if
    # processor 0 holds exactly the inner material
    if [[ "${decomposition}" == "interface" ]]
    then
        local nInner nProc0
        nInner=$(sed -n '/^[0-9][0-9]*$/{p;q}' \
            "${dir}/constant/polyMesh/sets/inner")
        nProc0=$(grep -o 'nCells:[ ]*[0-9]*' \
            "${dir}/processor0/constant/polyMesh/owner" | grep -o '[0-9]*$')
        if [[ -z "${nInner}" || "${nInner}" != "${nProc0}" ]]
        then
            echo "FAIL: ${arm}: processor 0 holds ${nProc0} cells," \
                "the inner material ${nInner}"
            failures=$((failures + 1))
            return
        fi
    fi

    local par_file par_radial
    par_file="$(find "${dir}" -name 'line_sigma:Transformed.xy' \
        -not -path '*/processor*' | sort | tail -n 1)"

    if [[ -z "${par_file}" ]]
    then
        echo "FAIL: ${arm}: produced no sampled stress"
        failures=$((failures + 1))
    else
        par_radial="$(compute_radial_err "${par_file}")"
        if awk "BEGIN {exit !(${par_radial} < ${RADIUS_STRESS_ERR_MAX})}"
        then
            printf "PASS: %s: Max radial stress error = %.6g\n" \
                "${arm}" "${par_radial}"
        else
            printf "FAIL: %s: Max radial stress error = %.6g\n" \
                "${arm}" "${par_radial}"
            failures=$((failures + 1))
        fi
    fi

    local sr_time par_time fld cmp rel sr_max par_max
    sr_time="$(solids4Foam::latestTime "${CASE_DIR}")"
    par_time="$(solids4Foam::latestTime "${dir}")"

    if [[ -z "${sr_time}" || "${sr_time}" != "${par_time}" ]]
    then
        echo "FAIL: ${arm}: reached '${par_time}', the serial arm '${sr_time}'"
        failures=$((failures + 1))
        return
    fi

    for fld in D pointD; do
        if ! cmp=$(compare_internal_vector_fields \
            "${CASE_DIR}/${sr_time}/${fld}" "${dir}/${par_time}/${fld}")
        then
            echo "FAIL: ${arm}: could not compare ${fld} with the serial arm"
            failures=$((failures + 1))
            continue
        fi

        read -r rel sr_max par_max <<< "${cmp}"

        if ! awk "BEGIN {exit !(${sr_max} > 1e-9 && ${par_max} > 1e-9)}"
        then
            printf "FAIL: %s: %s is trivially small (%.4g, %.4g)\n" \
                "${arm}" "${fld}" "${sr_max}" "${par_max}"
            failures=$((failures + 1))
        elif awk "BEGIN {exit !(${rel} < ${PARALLEL_REL_MAX})}"
        then
            printf "PASS: %s: %s relative diff to serial = %.4g\n" \
                "${arm}" "${fld}" "${rel}"
        else
            printf "FAIL: %s: %s relative diff to serial = %.4g\n" \
                "${arm}" "${fld}" "${rel}"
            failures=$((failures + 1))
        fi
    done
}

# ------------------------------------------------------------
# A material one cell thick is refused, and for that reason
# ------------------------------------------------------------
# The inner material is reduced to the single layer of cells between r = 70
# and 71 mm, inside the outer one. Its cells then have no neighbour of their
# own material in the radial direction, even after the stencil is widened to
# point neighbours, so there is no gradient to reconstruct and the
# material-aware scheme must stop, naming the rank-deficient cells, rather
# than build one from both materials. The error's other cause, a stencil
# truncated at a processor boundary, is not reachable on this mesh: the
# compact stencil reaches across processor faces, and a processor slab one
# layer thick runs to completion
run_one_cell_thick_arm() {
    local arm="oneCellThick"
    local dir="${REGRESSION_ROOT}/${arm}"
    local item

    rm -rf "${dir}"; mkdir -p "${dir}"
    for item in "${SCRIPT_DIR}"/*; do
        [[ "$(basename "${item}")" == "regressionTests" ]] && continue
        cp -a "${item}" "${dir}/"
    done

    cat > "${dir}/batch.setSet" << 'SETEOF'
cellSet outer new cylinderToCell (0.0 0.0 -100) (0.0 0.0 100) 100e-3
cellSet inner new cylinderToCell (0.0 0.0 -100) (0.0 0.0 100) 71e-3
cellSet core new cylinderToCell (0.0 0.0 -100) (0.0 0.0 100) 70e-3
cellSet inner delete cellToCell core
cellSet outer delete cellToCell inner
SETEOF

    ( cd "${dir}" && ./Allclean > /dev/null 2>&1 ) || true
    ( cd "${dir}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 ) || true

    if solids4Foam::regressionCaseSkipped "${dir}/${ALLRUN_LOGFILE}"
    then
        echo "SKIP: ${arm} does not run in this environment"
        return
    fi

    local nLayer
    nLayer=$(sed -n '/^[0-9][0-9]*$/{p;q}' \
        "${dir}/constant/polyMesh/sets/inner" 2>/dev/null)

    if grep -q "^End" "${dir}/${SOLVER_LOGFILE}" 2>/dev/null
    then
        echo "FAIL: ${arm}: ran to completion on a material one cell thick"
        failures=$((failures + 1))
    elif grep -q "${nLayer} cells remain rank-deficient after widening the gradient stencil to point neighbours of the same material" \
        "${dir}/${SOLVER_LOGFILE}" 2>/dev/null
    then
        echo "PASS: ${arm}: refused, naming the ${nLayer} cells of the layer"
    else
        echo "FAIL: ${arm}: did not stop for the rank-deficient stencil" \
            "of the ${nLayer} layer cells"
        failures=$((failures + 1))
    fi
}

# ------------------------------------------------------------
# High order with two materials
# ------------------------------------------------------------
# The high-order face quadrature evaluates a face between the two materials
# from each side, each reconstructed from, and evaluated by, its own material,
# and takes the face traction as the weighted mean of the two sides'. The
# displacement is held to a bound well below the second-order error, and the
# answer must not depend on the order in which the materials are listed
copy_case_to() {
    local dir="$1"
    local item

    rm -rf "${dir}"; mkdir -p "${dir}"
    for item in "${SCRIPT_DIR}"/*; do
        [[ "$(basename "${item}")" == "regressionTests" ]] && continue
        cp -a "${item}" "${dir}/"
    done

    cp "${dir}/constant/solidProperties.highOrder" \
        "${dir}/constant/solidProperties"
    cp "${dir}/system/fvSchemes.highOrder" "${dir}/system/fvSchemes"
    cp "${dir}/system/fvSolution.highOrder" "${dir}/system/fvSolution"

    # Enough digits for the material-order comparison
    sed -i.bak "s/^writePrecision .*/writePrecision  15;/" \
        "${dir}/system/controlDict"
    rm -f "${dir}/system/controlDict.bak"
}

# The analytical (plane-stress Lame) displacement of every cell, as
# "x<TAB>y" per cell in cell order. By default it is the value at the cell
# centre. With "average", it is the cell average: each cell's face on the
# front of the mesh, a quadrilateral, is split into two triangles and the
# displacement is integrated over each with the degree-5, 7-point rule of
# Dunavant. kExactLeastSquares stores cell averages, the other schemes cell
# centre values, and on this mesh the two differ by about as much as the
# high-order error itself
# The cell centres written in a time directory, as "x<TAB>y" per cell: from C,
# or from foam-extend's components ccx and ccy
cell_centres_xy() {
    local tdir="$1"
    local x y

    if [[ -f "${tdir}/C" ]]
    then
        solids4Foam::internalFieldValues "${tdir}/C" \
            | awk '{ c[(NR - 1) % 3] = $1 }
                NR % 3 == 0 { print c[0] "\t" c[1] }'
    else
        x=$(solids4Foam::internalFieldValues "${tdir}/ccx") || return 1
        y=$(solids4Foam::internalFieldValues "${tdir}/ccy") || return 1
        paste <(echo "${x}") <(echo "${y}")
    fi
}

analytical_displacement() {
    local dir="$1"
    local mode="${2:-centre}"
    local t mesh="${dir}/constant/polyMesh"

    if [[ "${mode}" != average ]]
    then
        t="$(solids4Foam::latestTime "${dir}")"
        cell_centres_xy "${dir}/${t}" \
            | awk -v r1="${R1}" -v r2="${R2}" -v r3="${R3}" \
                -v e1="${E1}" -v e2="${E2}" -v nu1="${NU1}" -v nu2="${NU2}" \
                -v p="${PLOAD}" -v mode=centre "${ANALYTICAL_DISPLACEMENT_AWK}"
        return
    fi

    awk -v r1="${R1}" -v r2="${R2}" -v r3="${R3}" \
        -v e1="${E1}" -v e2="${E2}" -v nu1="${NU1}" -v nu2="${NU2}" \
        -v p="${PLOAD}" -v mode=average "${ANALYTICAL_DISPLACEMENT_AWK}" \
        "${mesh}/boundary" "${mesh}/points" "${mesh}/faces" "${mesh}/owner"
}

# The awk program of analytical_displacement. With mode=centre it reads
# "x<TAB>y" cell centres; with mode=average the boundary, points, faces and
# owner files of the mesh
ANALYTICAL_DISPLACEMENT_AWK='
    BEGIN {
        pint = (2*r1*r1*p/(e1*(r2*r2-r1*r1))) / (((1.0/e2)*(((r3*r3+r2*r2)/(r3*r3-r2*r2))+nu2)) + ((1.0/e1)*(((r2*r2+r1*r1)/(r2*r2-r1*r1))-nu1)))
        a1 = (r1*r1*p - r2*r2*pint)/(r2*r2 - r1*r1)
        b1 = -(pint - p)*r1*r1*r2*r2/(r2*r2 - r1*r1)
        a2 = r2*r2*pint/(r3*r3 - r2*r2)
        b2 = pint*r2*r2*r3*r3/(r3*r3 - r2*r2)

        # Dunavant degree 5: barycentric coordinates and weights
        nq = 7
        qa[1] = 1/3; qb[1] = 1/3; qw[1] = 0.225
        s = 0.059715871789770; t = 0.470142064105115; w = 0.132394152788506
        qa[2] = s; qb[2] = t; qw[2] = w
        qa[3] = t; qb[3] = s; qw[3] = w
        qa[4] = t; qb[4] = t; qw[4] = w
        s = 0.797426985353087; t = 0.101286507323456; w = 0.125939180544827
        qa[5] = s; qb[5] = t; qw[5] = w
        qa[6] = t; qb[6] = s; qw[6] = w
        qa[7] = t; qb[7] = t; qw[7] = w
    }

    # The displacement divided by the position vector, at radius r of a cell
    # whose material is given by its centre radius rc
    function scale(r, rc) {
        if (rc < r2) {
            return ((1 - nu1)*a1 + (1 + nu1)*b1/(r*r))/e1
        }
        return ((1 - nu2)*a2 + (1 + nu2)*b2/(r*r))/e2
    }

    mode == "centre" {
        r = sqrt($1*$1 + $2*$2)
        f = scale(r, r)
        printf "%.15g\t%.15g\n", f*$1, f*$2
        next
    }

    FNR == 1 { fileNo++; state = 0 }

    # boundary: the start and size of the frontAndBack patch
    fileNo == 1 {
        if ($1 == "frontAndBack") inPatch = 1
        if (inPatch && $1 == "startFace") startFace = $2 + 0
        if (inPatch && $1 == "nFaces") nFaces = $2 + 0
        if (inPatch && $1 == "}") inPatch = 0
        next
    }

    # points, faces and owner: a count, "(", one entry per line, ")"
    state == 0 { if ($0 ~ /^[0-9]+$/) state = 1; next }
    state == 1 { if ($0 == "(") { state = 2; i = 0 }; next }
    state == 2 && $0 == ")" { state = 3; next }
    state != 2 { next }

    fileNo == 2 {
        gsub(/[()]/, "")
        px[i] = $1; py[i] = $2; pz[i] = $3
        i++
        next
    }

    fileNo == 3 {
        if (i >= startFace && i < startFace + nFaces) {
            line = $0
            sub(/^[0-9]+\(/, "", line)
            sub(/\)$/, "", line)
            nfp[i] = split(line, lbl, " ")
            for (k = 1; k <= nfp[i]; k++) fp[i, k] = lbl[k]
        }
        i++
        next
    }

    fileNo == 4 {
        if (i >= startFace && i < startFace + nFaces) own[i] = $1 + 0
        i++
        next
    }

    END {
        if (mode == "centre") exit 0

        if (nFaces == 0) {
            print "no frontAndBack patch" > "/dev/stderr"
            exit 1
        }

        zMin = 1e300
        for (f = startFace; f < startFace + nFaces; f++) {
            for (k = 1; k <= nfp[f]; k++) {
                if (pz[fp[f, k]] < zMin) zMin = pz[fp[f, k]]
            }
        }

        nCells = 0
        for (f = startFace; f < startFace + nFaces; f++) {
            # The front face only: every point on the lowest plane
            front = 1
            for (k = 1; k <= nfp[f]; k++) {
                if (pz[fp[f, k]] > zMin + 1e-12) front = 0
            }
            if (!front) continue

            if (nfp[f] != 4) {
                print "face " f " is not a quadrilateral" > "/dev/stderr"
                exit 1
            }

            c = own[f]
            if (c in seen) {
                print "cell " c " has two front faces" > "/dev/stderr"
                exit 1
            }
            seen[c] = 1
            nCells++

            xc = 0; yc = 0
            for (k = 1; k <= 4; k++) {
                xv[k] = px[fp[f, k]]; yv[k] = py[fp[f, k]]
                xc += xv[k]/4; yc += yv[k]/4
            }
            rc = sqrt(xc*xc + yc*yc)

            area = 0; sx = 0; sy = 0
            for (tri = 0; tri < 2; tri++) {
                # Triangles (1, 2, 3) and (1, 3, 4)
                ia = 1; ib = 2 + tri; ic = 3 + tri
                at = ((xv[ib] - xv[ia])*(yv[ic] - yv[ia]) \
                    - (xv[ic] - xv[ia])*(yv[ib] - yv[ia]))/2
                if (at < 0) at = -at
                for (q = 1; q <= nq; q++) {
                    l1 = qa[q]; l2 = qb[q]; l3 = 1 - l1 - l2
                    x = l1*xv[ia] + l2*xv[ib] + l3*xv[ic]
                    y = l1*yv[ia] + l2*yv[ib] + l3*yv[ic]
                    fq = scale(sqrt(x*x + y*y), rc)
                    sx += qw[q]*at*fq*x
                    sy += qw[q]*at*fq*y
                }
                area += at
            }
            ux[c] = sx/area
            uy[c] = sy/area
        }

        for (c = 0; c < nCells; c++) {
            if (!(c in seen)) {
                print "cell " c " has no front face" > "/dev/stderr"
                exit 1
            }
            printf "%.15g\t%.15g\n", ux[c], uy[c]
        }
    }'

# The largest displacement error of a case against the analytical solution,
# relative to the largest displacement: against the cell-centre values, or
# with "average" against the cell averages
compute_displacement_err() {
    local dir="$1"
    local mode="${2:-centre}"
    local t d ref

    t="$(solids4Foam::latestTime "${dir}")"
    d=$(solids4Foam::internalFieldValues "${dir}/${t}/D" \
        | awk '{ c[(NR - 1) % 3] = $1 } NR % 3 == 0 { print c[0] "\t" c[1] }') \
        || return 1
    ref=$(analytical_displacement "${dir}" "${mode}") || return 1

    paste <(echo "${d}") <(echo "${ref}") | awk '
    NF != 4 {
        print "different numbers of cells" > "/dev/stderr"
        bad = 1
        exit 1
    }
    {
        ex = $1 - $3
        ey = $2 - $4
        e = sqrt(ex*ex + ey*ey)
        if (e > maxErr) maxErr = e
        u = sqrt($3*$3 + $4*$4)
        if (u > maxU) maxU = u
    }
    END {
        if (bad || NR == 0) exit 1
        printf "%.6g\n", maxErr/maxU
    }'
}

run_high_order_arm() {
    local scheme="$1"
    local arm="highOrder-${scheme}"
    local dir="${REGRESSION_ROOT}/${arm}"
    local swapped="${REGRESSION_ROOT}/${arm}-swapped"
    local d

    copy_case_to "${dir}"
    copy_case_to "${swapped}"

    for d in "${dir}" "${swapped}"; do
        sed -i.bak \
            "s/type kExactLeastSquares;/type ${scheme};/" \
            "${d}/constant/solidProperties"
        rm -f "${d}/constant/solidProperties.bak"
    done

    # The same materials, listed in the other order
    sed -i.bak \
        -e '/^    outer$/,/^    }$/{H;d;}' \
        -e '/^);$/{x;s/^\n//;p;x;}' \
        "${swapped}/constant/mechanicalProperties"
    rm -f "${swapped}/constant/mechanicalProperties.bak"

    for d in "${dir}" "${swapped}"; do
        ( cd "${d}" && ./Allclean > /dev/null 2>&1 ) || true
        ( cd "${d}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 ) || true
    done

    if solids4Foam::regressionCaseSkipped "${dir}/${ALLRUN_LOGFILE}"
    then
        echo "SKIP: ${arm} does not run in this environment"
        return
    fi

    for d in "${dir}" "${swapped}"; do
        if ! grep -q "^End" "${d}/${SOLVER_LOGFILE}" 2>/dev/null
        then
            echo "FAIL: ${arm}: $(basename "${d}") did not run to completion"
            failures=$((failures + 1))
            return
        fi

        # foam-extend has a writeCellCentres utility, which writes the
        # components ccx, ccy and ccz rather than C
        if [[ "$(solids4Foam::foamFlavour)" == foamextend ]]
        then
            ( cd "${d}" && writeCellCentres -latestTime \
                > log.writeCellCentres 2>&1 ) || true
        else
            ( cd "${d}" && postProcess -func writeCellCentres -latestTime \
                > log.writeCellCentres 2>&1 ) || true
        fi
    done

    local nKsp
    nKsp=$(awk '/Linear solve converged/ {n += $NF} END {print n + 0}' \
        "${dir}/${SOLVER_LOGFILE}")

    if grep -q "Linear solve did not converge" "${dir}/${SOLVER_LOGFILE}"
    then
        echo "FAIL: ${arm}: a linear solve did not converge"
        failures=$((failures + 1))
    elif [[ "${nKsp}" -gt 0 && "${nKsp}" -le "${HIGH_ORDER_KSP_MAX}" ]]
    then
        echo "PASS: ${arm}: ${nKsp} Krylov iterations in all"
    else
        echo "FAIL: ${arm}: ${nKsp} Krylov iterations in all" \
            "(at most ${HIGH_ORDER_KSP_MAX})"
        failures=$((failures + 1))
    fi

    # kExactLeastSquares stores cell averages, the others cell-centre values
    local err mode=centre what="cell-centre values"
    if [[ "${scheme}" == kExactLeastSquares ]]
    then
        mode=average
        what="cell averages"
    fi
    err="$(compute_displacement_err "${dir}" "${mode}")" || err=""

    if [[ -z "${err}" ]]
    then
        echo "FAIL: ${arm}: could not compute the displacement error"
        failures=$((failures + 1))
    elif awk "BEGIN {exit !(${err} < ${HIGH_ORDER_D_ERR_MAX})}"
    then
        printf "PASS: %s: max displacement error = %.4g, against %s\n" \
            "${arm}" "${err}" "${what}"
    else
        printf "FAIL: %s: max displacement error = %.4g, against %s\n" \
            "${arm}" "${err}" "${what}"
        failures=$((failures + 1))
    fi

    local t cmp rel max1 max2
    t="$(solids4Foam::latestTime "${dir}")"

    if ! cmp=$(compare_internal_vector_fields \
        "${dir}/${t}/D" "${swapped}/${t}/D")
    then
        echo "FAIL: ${arm}: could not compare the two material orders"
        failures=$((failures + 1))
        return
    fi

    read -r rel max1 max2 <<< "${cmp}"

    if awk "BEGIN {exit !(${rel} < ${HIGH_ORDER_ORDER_REL_MAX})}"
    then
        printf "PASS: %s: material order changes D by %.4g\n" "${arm}" "${rel}"
    else
        printf "FAIL: %s: material order changes D by %.4g\n" "${arm}" "${rel}"
        failures=$((failures + 1))
    fi
}

# A hang in a parallel arm fails the arm instead of blocking the suite (where
# timeout exists, e.g. Linux and macOS with coreutils). A run that ignores the
# TERM signal is killed a minute later
HIGH_ORDER_PARALLEL_TIMEOUT=600

run_bounded() {
    if command -v timeout > /dev/null 2>&1; then
        timeout --kill-after=60 "${HIGH_ORDER_PARALLEL_TIMEOUT}" "$@"
    elif command -v gtimeout > /dev/null 2>&1; then
        gtimeout --kill-after=60 "${HIGH_ORDER_PARALLEL_TIMEOUT}" "$@"
    else
        "$@"
    fi
}

# With the high-order face quadrature, a material interface on a processor
# boundary is evaluated by each processor from its own side, and the two
# sides' tractions are exchanged. The interface decomposition puts all of the
# interface there; the answer must match the serial run of the same scheme.
# With "emptyProcessor", the decomposition has a third processor that holds
# no cells, which must still take part in every collective exchange
run_high_order_processor_interface_arm() {
    local scheme="$1"
    local variant="${2:-}"
    local arm="highOrder-${scheme}-parallel-interface"
    local dir serial="${REGRESSION_ROOT}/highOrder-${scheme}"

    if [[ "${variant}" == emptyProcessor ]]
    then
        arm="highOrder-${scheme}-parallel-emptyProcessor"
    fi
    dir="${REGRESSION_ROOT}/${arm}"

    copy_case_to "${dir}"
    sed -i.bak "s/type kExactLeastSquares;/type ${scheme};/" \
        "${dir}/constant/solidProperties"
    rm -f "${dir}/constant/solidProperties.bak"

    if [[ "${variant}" == emptyProcessor ]]
    then
        # The cell decomposition written by Allrun uses processors 0 and 1
        # only, so processor 2 is left with no cells
        sed -i.bak "s/^numberOfSubdomains 2;/numberOfSubdomains 3;/" \
            "${dir}/system/decomposeParDict.interface"
        rm -f "${dir}/system/decomposeParDict.interface.bak"

        if ! grep -q "^numberOfSubdomains 3;" \
            "${dir}/system/decomposeParDict.interface"
        then
            echo "FAIL: ${arm}: could not add the empty processor"
            failures=$((failures + 1))
            return
        fi
    fi

    ( cd "${dir}" && ./Allclean > /dev/null 2>&1 ) || true
    (
        cd "${dir}" || exit 1
        if [[ "${variant}" == emptyProcessor ]]
        then
            # Open MPI refuses to start more processes than cores, and a
            # GitHub runner has two cores; the empty processor does no work,
            # so oversubscribing costs nothing. Open MPI 4 reads
            # OMPI_MCA_rmaps_base_oversubscribe; Open MPI 5 launches through
            # PRRTE, which reads PRTE_MCA_rmaps_default_mapping_policy
            : "${OMPI_MCA_rmaps_base_oversubscribe:=1}"
            : "${PRTE_MCA_rmaps_default_mapping_policy:=:oversubscribe}"
            export OMPI_MCA_rmaps_base_oversubscribe
            export PRTE_MCA_rmaps_default_mapping_policy
        fi
        run_bounded ./Allrun parallel interface blockJacobi \
            > "${ALLRUN_LOGFILE}" 2>&1
    ) || true

    if solids4Foam::regressionCaseSkipped "${dir}/${ALLRUN_LOGFILE}"
    then
        echo "SKIP: ${arm} does not run in this environment"
        return
    fi

    if grep -q "not enough slots available" \
        "${dir}/${SOLVER_LOGFILE}" 2>/dev/null
    then
        echo "FAIL: ${arm}: mpirun refused to start the processes;" \
            "see ${dir}/${SOLVER_LOGFILE}"
        failures=$((failures + 1))
        return
    fi

    if ! grep -q "^End" "${dir}/${SOLVER_LOGFILE}" 2>/dev/null
    then
        echo "FAIL: ${arm}: did not run to completion"
        failures=$((failures + 1))
        return
    fi

    if [[ "${variant}" == emptyProcessor ]]
    then
        local nProc2
        nProc2=$(grep -o 'nCells:[ ]*[0-9]*' \
            "${dir}/processor2/constant/polyMesh/owner" 2>/dev/null \
            | grep -o '[0-9]*$') || nProc2=""
        if [[ "${nProc2}" != 0 ]]
        then
            echo "FAIL: ${arm}: processor 2 holds '${nProc2}' cells, not 0"
            failures=$((failures + 1))
            return
        fi
    fi

    local t cmp rel max1 max2
    t="$(solids4Foam::latestTime "${serial}")"

    if ! cmp=$(compare_internal_vector_fields \
        "${serial}/${t}/D" "${dir}/${t}/D")
    then
        echo "FAIL: ${arm}: could not compare with the serial run"
        failures=$((failures + 1))
        return
    fi

    read -r rel max1 max2 <<< "${cmp}"

    if awk "BEGIN {exit !(${rel} < ${HIGH_ORDER_PARALLEL_REL_MAX})}"
    then
        printf "PASS: %s: differs from serial by %.4g\n" "${arm}" "${rel}"
    else
        printf "FAIL: %s: differs from serial by %.4g\n" "${arm}" "${rel}"
        failures=$((failures + 1))
    fi
}

# The high-order Jacobian with two materials, in serial and with the
# interface decomposition, where every interface face is a processor face.
# Each arm is held to the analytical bound, to a bound on the Krylov
# iterations, and to the matrix-free serial arm of the same scheme. It is
# skipped when that arm was skipped, and fails when that arm did not finish
run_high_order_jacobian_arm() {
    local scheme="$1"
    local decomposition="${2:-}"
    local arm="highOrder-${scheme}-jacobian"
    local dir serial="${REGRESSION_ROOT}/highOrder-${scheme}"

    if [[ -n "${decomposition}" ]]
    then
        arm="${arm}-parallel-${decomposition}"
    fi
    dir="${REGRESSION_ROOT}/${arm}"

    if solids4Foam::regressionCaseSkipped "${serial}/${ALLRUN_LOGFILE}"
    then
        echo "SKIP: ${arm}: its matrix-free reference arm was skipped"
        return
    fi

    copy_case_to "${dir}"
    sed -i.bak \
        -e "s/type kExactLeastSquares;/type ${scheme};/" \
        -e "s/highOrderJacobian false;/highOrderJacobian true;/" \
        "${dir}/constant/solidProperties"
    rm -f "${dir}/constant/solidProperties.bak"

    if ! grep -q "highOrderJacobian true;" "${dir}/constant/solidProperties"
    then
        echo "FAIL: ${arm}: could not set highOrderJacobian true"
        failures=$((failures + 1))
        return
    fi

    ( cd "${dir}" && ./Allclean > /dev/null 2>&1 ) || true
    if [[ -n "${decomposition}" ]]
    then
        # Block Jacobi, as with BoomerAMG, Allrun's default in parallel, the
        # iterations with the high-order Jacobian vary widely between schemes
        ( cd "${dir}" && run_bounded ./Allrun parallel "${decomposition}" \
            blockJacobi > "${ALLRUN_LOGFILE}" 2>&1 ) || true
    else
        ( cd "${dir}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 ) || true
    fi

    if solids4Foam::regressionCaseSkipped "${dir}/${ALLRUN_LOGFILE}"
    then
        echo "SKIP: ${arm} does not run in this environment"
        return
    fi

    if ! grep -q "^End" "${dir}/${SOLVER_LOGFILE}" 2>/dev/null
    then
        echo "FAIL: ${arm}: did not run to completion"
        failures=$((failures + 1))
        return
    fi

    # foam-extend has a writeCellCentres utility, which writes the
    # components ccx, ccy and ccz rather than C
    if [[ "$(solids4Foam::foamFlavour)" == foamextend ]]
    then
        ( cd "${dir}" && writeCellCentres -latestTime \
            > log.writeCellCentres 2>&1 ) || true
    else
        ( cd "${dir}" && postProcess -func writeCellCentres -latestTime \
            > log.writeCellCentres 2>&1 ) || true
    fi

    local nKsp kspMax="${HIGH_ORDER_JACOBIAN_KSP_MAX}"
    if [[ -n "${decomposition}" ]]
    then
        kspMax="${HIGH_ORDER_JACOBIAN_PARALLEL_KSP_MAX}"
    fi
    nKsp=$(awk '/Linear solve converged/ {n += $NF} END {print n + 0}' \
        "${dir}/${SOLVER_LOGFILE}")

    if grep -q "Linear solve did not converge" "${dir}/${SOLVER_LOGFILE}"
    then
        echo "FAIL: ${arm}: a linear solve did not converge"
        failures=$((failures + 1))
    elif [[ "${nKsp}" -gt 0 && "${nKsp}" -le "${kspMax}" ]]
    then
        echo "PASS: ${arm}: ${nKsp} Krylov iterations in all"
    else
        echo "FAIL: ${arm}: ${nKsp} Krylov iterations in all" \
            "(at most ${kspMax})"
        failures=$((failures + 1))
    fi

    # kExactLeastSquares stores cell averages, the others cell-centre values
    local err mode=centre what="cell-centre values"
    if [[ "${scheme}" == kExactLeastSquares ]]
    then
        mode=average
        what="cell averages"
    fi
    err="$(compute_displacement_err "${dir}" "${mode}")" || err=""

    if [[ -z "${err}" ]]
    then
        echo "FAIL: ${arm}: could not compute the displacement error"
        failures=$((failures + 1))
    elif awk "BEGIN {exit !(${err} < ${HIGH_ORDER_D_ERR_MAX})}"
    then
        printf "PASS: %s: max displacement error = %.4g, against %s\n" \
            "${arm}" "${err}" "${what}"
    else
        printf "FAIL: %s: max displacement error = %.4g, against %s\n" \
            "${arm}" "${err}" "${what}"
        failures=$((failures + 1))
    fi

    if ! grep -q "^End" "${serial}/${SOLVER_LOGFILE}" 2>/dev/null
    then
        echo "FAIL: ${arm}: its matrix-free reference arm did not run to" \
            "completion"
        failures=$((failures + 1))
        return
    fi

    local t cmp rel max1 max2
    t="$(solids4Foam::latestTime "${serial}")"

    if ! cmp=$(compare_internal_vector_fields \
        "${serial}/${t}/D" "${dir}/${t}/D")
    then
        echo "FAIL: ${arm}: could not compare with the matrix-free arm"
        failures=$((failures + 1))
        return
    fi

    read -r rel max1 max2 <<< "${cmp}"

    if awk "BEGIN {exit !(${rel} < ${HIGH_ORDER_JACOBIAN_REL_MAX})}"
    then
        printf "PASS: %s: differs from the matrix-free arm by %.4g\n" \
            "${arm}" "${rel}"
    else
        printf "FAIL: %s: differs from the matrix-free arm by %.4g\n" \
            "${arm}" "${rel}"
        failures=$((failures + 1))
    fi
}

# ------------------------------------------------------------
# High order in parallel with Allrun's preconditioner
# ------------------------------------------------------------
# "./Allrun parallel" preconditions the stock high-order variant with hypre
# BoomerAMG in place of block Jacobi with LU, and restores
# system/fvSolution afterwards. The simple decomposition, whose processor
# boundary cuts across the interface, is where block Jacobi weakens most;
# the answer must be the serial one
run_high_order_boomeramg_arm() {
    local scheme="$1"
    local arm="highOrder-${scheme}-parallel-boomerAMG"
    local dir="${REGRESSION_ROOT}/${arm}"
    local serial="${REGRESSION_ROOT}/highOrder-${scheme}"

    if ! solids4Foam::petscHasHypre
    then
        echo "SKIP: ${arm}: PETSc is not built with hypre"
        return
    fi

    copy_case_to "${dir}"
    sed -i.bak "s/type kExactLeastSquares;/type ${scheme};/" \
        "${dir}/constant/solidProperties"
    rm -f "${dir}/constant/solidProperties.bak"

    ( cd "${dir}" && ./Allclean > /dev/null 2>&1 ) || true
    ( cd "${dir}" && run_bounded ./Allrun parallel simple \
        > "${ALLRUN_LOGFILE}" 2>&1 ) || true

    if solids4Foam::regressionCaseSkipped "${dir}/${ALLRUN_LOGFILE}"
    then
        echo "SKIP: ${arm} does not run in this environment"
        return
    fi

    if ! grep -q "^End" "${dir}/${SOLVER_LOGFILE}" 2>/dev/null
    then
        echo "FAIL: ${arm}: did not run to completion"
        failures=$((failures + 1))
        return
    fi

    if grep -q "Preconditioning with hypre BoomerAMG" \
        "${dir}/${ALLRUN_LOGFILE}"
    then
        echo "PASS: ${arm}: Allrun chose BoomerAMG"
    else
        echo "FAIL: ${arm}: Allrun did not choose BoomerAMG"
        failures=$((failures + 1))
    fi

    if cmp -s "${dir}/system/fvSolution" "${dir}/system/fvSolution.highOrder"
    then
        echo "PASS: ${arm}: Allrun restored system/fvSolution"
    else
        echo "FAIL: ${arm}: Allrun did not restore system/fvSolution"
        failures=$((failures + 1))
    fi

    local nKsp
    nKsp=$(awk '/Linear solve converged/ {n += $NF} END {print n + 0}' \
        "${dir}/${SOLVER_LOGFILE}")

    if grep -q "Linear solve did not converge" "${dir}/${SOLVER_LOGFILE}"
    then
        echo "FAIL: ${arm}: a linear solve did not converge"
        failures=$((failures + 1))
    elif [[ "${nKsp}" -gt 0 \
        && "${nKsp}" -le "${HIGH_ORDER_BOOMERAMG_KSP_MAX}" ]]
    then
        echo "PASS: ${arm}: ${nKsp} Krylov iterations in all"
    else
        echo "FAIL: ${arm}: ${nKsp} Krylov iterations in all" \
            "(at most ${HIGH_ORDER_BOOMERAMG_KSP_MAX})"
        failures=$((failures + 1))
    fi

    if ! grep -q "^End" "${serial}/${SOLVER_LOGFILE}" 2>/dev/null
    then
        echo "FAIL: ${arm}: the serial arm did not run to completion"
        failures=$((failures + 1))
        return
    fi

    local t cmp rel max1 max2
    t="$(solids4Foam::latestTime "${serial}")"

    if ! cmp=$(compare_internal_vector_fields \
        "${serial}/${t}/D" "${dir}/${t}/D")
    then
        echo "FAIL: ${arm}: could not compare with the serial run"
        failures=$((failures + 1))
        return
    fi

    read -r rel max1 max2 <<< "${cmp}"

    if awk "BEGIN {exit !(${rel} < ${HIGH_ORDER_PARALLEL_REL_MAX})}"
    then
        printf "PASS: %s: differs from serial by %.4g\n" "${arm}" "${rel}"
    else
        printf "FAIL: %s: differs from serial by %.4g\n" "${arm}" "${rel}"
        failures=$((failures + 1))
    fi
}

# ------------------------------------------------------------
# High order in parallel beside a thin region of another material
# ------------------------------------------------------------
# A 40 x 36 cell plate with a soft inclusion 3 cells wide and 20 tall (the
# layeredPipe materials: E ratio 10), fixed on the left and pulled on the
# right. The processor boundary runs parallel to the inclusion, two cells to
# its left. The cells of the plate on the far side of the inclusion are in
# the same material region and within reach of a stencil by distance, but a
# stencil walked through neighbours of its own region goes around the
# inclusion instead, as in serial; the parallel run must give the serial
# answer to round-off
write_inclusion_plate_case() {
    local dir="$1"
    local scheme="$2"

    copy_case_to "${dir}"

    # No results of an earlier run of the tutorial, which the checks below
    # could take for this run's
    ( cd "${dir}" && ./Allclean > /dev/null 2>&1 ) || true

    sed -i.bak "s/type kExactLeastSquares;/type ${scheme};/" \
        "${dir}/constant/solidProperties"
    rm -f "${dir}/constant/solidProperties.bak"

    # A tight solver tolerance, so that serial and parallel agree to
    # round-off
    awk '{ print } /snes_type newtonls;/ { print "            snes_rtol \"1e-12\";" }' \
        "${dir}/system/fvSolution" > "${dir}/system/fvSolution.tmp"
    mv "${dir}/system/fvSolution.tmp" "${dir}/system/fvSolution"

    cat > "${dir}/system/blockMeshDict" << 'MESHEOF'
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
    object      blockMeshDict;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

convertToMeters 0.001;

vertices
(
    (0 0 0)
    (40 0 0)
    (40 36 0)
    (0 36 0)
    (0 0 1)
    (40 0 1)
    (40 36 1)
    (0 36 1)
);

blocks
(
    hex (0 1 2 3 4 5 6 7) (40 36 1) simpleGrading (1 1 1)
);

boundary
(
    left
    {
        type patch;
        faces
        (
            (0 4 7 3)
        );
    }
    right
    {
        type patch;
        faces
        (
            (1 2 6 5)
        );
    }
    topAndBottom
    {
        type patch;
        faces
        (
            (3 7 6 2)
            (0 1 5 4)
        );
    }
    frontAndBack
    {
        type empty;
        faces
        (
            (0 3 2 1)
            (4 5 6 7)
        );
    }
);

// ************************************************************************* //
MESHEOF

    cat > "${dir}/0/D" << 'DEOF'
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
    class       volVectorField;
    object      D;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

dimensions      [0 1 0 0 0 0 0];

internalField   uniform (0 0 0);

boundaryField
{
    left
    {
        type            fixedDisplacement;
        value           uniform (0 0 0);
    }
    right
    {
        type            solidTraction;
        traction        uniform (1e6 0 0);
        pressure        uniform 0;
        value           uniform (0 0 0);
    }
    topAndBottom
    {
        type            solidTraction;
        traction        uniform (0 0 0);
        pressure        uniform 0;
        value           uniform (0 0 0);
    }
    frontAndBack
    {
        type            empty;
    }
}

// ************************************************************************* //
DEOF

    # The inclusion is the soft inner material, in cells 22-24 in x and 8-27
    # in y; the simple decomposition cuts at x = 20 mm
    cat > "${dir}/batch.setSet" << 'SETEOF'
cellSet inner new boxToCell (0.022 0.008 -1) (0.025 0.028 1)
cellSet outer new cellToCell inner
cellSet outer invert
SETEOF

    # No sampling: the tutorial's sample line is the pipe's
    cat > "${dir}/Allrun" << 'RUNEOF'
#!/bin/bash
. $WM_PROJECT_DIR/bin/tools/RunFunctions
source solids4FoamScripts.sh

solids4Foam::convertCaseFormat .
solids4Foam::runApplication blockMesh
solids4Foam::runApplication setSet -batch batch.setSet
solids4Foam::runApplication setsToZones

if [[ "${1:-}" == parallel ]]
then
    cp system/decomposeParDict.simple system/decomposeParDict
    solids4Foam::runApplication decomposePar
    solids4Foam::runParallel solids4Foam
    solids4Foam::runApplication reconstructPar -latestTime
else
    solids4Foam::runApplication solids4Foam
fi
RUNEOF
    chmod +x "${dir}/Allrun"
}

# The same comparison, with "slot" on the slotted plate
run_inclusion_plate_arm() {
    local scheme="$1"
    local plate="${2:-inclusion}"
    local arm="highOrder-${scheme}-${plate}Plate"
    local serial="${REGRESSION_ROOT}/${arm}"
    local parallel="${REGRESSION_ROOT}/${arm}-parallel"
    local d

    "write_${plate}_plate_case" "${serial}" "${scheme}"
    "write_${plate}_plate_case" "${parallel}" "${scheme}"

    ( cd "${serial}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 ) || true
    ( cd "${parallel}" && run_bounded ./Allrun parallel \
        > "${ALLRUN_LOGFILE}" 2>&1 ) || true

    for d in "${serial}" "${parallel}"; do
        if ! grep -q "^End" "${d}/${SOLVER_LOGFILE}" 2>/dev/null
        then
            echo "FAIL: ${arm}: $(basename "${d}") did not run to completion"
            failures=$((failures + 1))
            return
        fi
    done

    # Cells of the plate, without those of the slot
    local cells=1440
    local n
    [[ "${plate}" == slot ]] && cells=1420
    for d in "${serial}" "${parallel}"; do
        n=$(grep -o 'nCells:[ ]*[0-9]*' "${d}/constant/polyMesh/owner" \
            2>/dev/null | grep -o '[0-9]*$') || n=""
        if [[ "${n}" != "${cells}" ]]
        then
            echo "FAIL: ${arm}: the mesh of $(basename "${d}") has '${n}'" \
                "cells, not ${cells}"
            failures=$((failures + 1))
            return
        fi
    done
    echo "PASS: ${arm}: ${cells} cells"

    if [[ ! -d "${parallel}/processor1" ]]
    then
        echo "FAIL: ${arm}: did not run in parallel"
        failures=$((failures + 1))
        return
    fi

    local t fld cmp rel max1 max2
    t="$(solids4Foam::latestTime "${serial}")"

    for fld in D sigma; do
        if ! cmp=$(compare_internal_vector_fields \
            "${serial}/${t}/${fld}" "${parallel}/${t}/${fld}")
        then
            echo "FAIL: ${arm}: could not compare ${fld} with the serial run"
            failures=$((failures + 1))
            continue
        fi

        read -r rel max1 max2 <<< "${cmp}"

        if awk "BEGIN {exit !(${rel} < ${INCLUSION_PARALLEL_REL_MAX})}"
        then
            printf "PASS: %s: parallel %s differs from serial by %.4g\n" \
                "${arm}" "${fld}" "${rel}"
        else
            printf "FAIL: %s: parallel %s differs from serial by %.4g\n" \
                "${arm}" "${fld}" "${rel}"
            failures=$((failures + 1))
        fi
    done
}

# ------------------------------------------------------------
# High order in parallel beside a narrow slot, with one material
# ------------------------------------------------------------
# The plate of one material, with a slot one cell wide cut from the bottom
# edge to y = 20 mm, in the cells at x = 20-21 mm, where the simple
# decomposition cuts. A cell beside the slot is near cells on its far side,
# but its stencil, walked through neighbours as in serial, goes around the
# end of the slot; the parallel run must give the serial answer to round-off
write_slot_plate_case() {
    local dir="$1"
    local scheme="$2"

    write_inclusion_plate_case "${dir}" "${scheme}"

    # One material: the inner law removed
    awk '
        /^    inner$/ { skip = 1 }
        !skip { print }
        skip && /^    }$/ { skip = 0 }
    ' "${dir}/constant/mechanicalProperties" \
        > "${dir}/constant/mechanicalProperties.tmp"
    mv "${dir}/constant/mechanicalProperties.tmp" \
        "${dir}/constant/mechanicalProperties"

    cat > "${dir}/batch.setSet" << 'SETEOF'
cellSet slot new boxToCell (0.020 -1 -1) (0.021 0.020 1)
cellSet keep new cellToCell slot
cellSet keep invert
SETEOF

    sed -i.bak \
        -e 's/^solids4Foam::runApplication setsToZones$/solids4Foam::subsetMesh keep topAndBottom || exit 1/' \
        "${dir}/Allrun"
    rm -f "${dir}/Allrun.bak"
}

# ------------------------------------------------------------
# High-order restart with plastic history on both sides of an interface
# ------------------------------------------------------------
# The inclusion plate, both materials elastoplastic, pulled in steps of 1 s:
# one run goes straight to t = 8, the other stops at t = 6, after points on
# both sides of the interface have yielded, and continues to t = 8. The
# neighbour side of each interface face has its own plastic history, which
# the restart must read back; the two displacements must agree
setup_restart_case() {
    local dir="$1"
    local end_time="$2"

    write_inclusion_plate_case "${dir}" kExactLeastSquares

    # Default solver tolerance: a plastic step does not reach the tight one
    grep -v snes_rtol "${dir}/system/fvSolution" \
        > "${dir}/system/fvSolution.tmp"
    mv "${dir}/system/fvSolution.tmp" "${dir}/system/fvSolution"

    # Second order in space, which the plastic steps converge with, and the
    # fields a restart needs
    awk '
        /polynomialOrder 3;/ { sub(/3;/, "2;") }
        /faceStencilExtraCells 25;/ { sub(/25;/, "10;") }
        { print }
        /solutionAlgorithm/ { print "    restart yes;" }' \
        "${dir}/constant/solidProperties" > "${dir}/constant/solidProperties.tmp"
    mv "${dir}/constant/solidProperties.tmp" "${dir}/constant/solidProperties"

    # Both materials elastoplastic, in plane strain, which the plastic law
    # needs
    awk '
        $1 == "planeStress" { print "planeStress     no;"; next }
        $1 == "type" && $2 == "linearElastic;" {
            print "        type            linearElasticMisesPlastic;"
            next
        }
        { print }
        $1 == "nu" {
            print "        \"file|fileName\" \"$FOAM_CASE/constant/plasticStrainVsYieldStress\";"
            print "        outOfBounds     clamp;"
        }' \
        "${dir}/constant/mechanicalProperties" \
        > "${dir}/constant/mechanicalProperties.tmp"
    mv "${dir}/constant/mechanicalProperties.tmp" \
        "${dir}/constant/mechanicalProperties"

    awk '
        /traction        uniform \(1e6 0 0\);/ {
            print "        tractionSeries"
            print "        {"
            print "            \"fileName|file\" \"$FOAM_CASE/constant/timeVsTraction\";"
            print "            outOfBounds clamp;"
            print "        }"
            next
        }
        { print }' "${dir}/0/D" > "${dir}/0/D.tmp"
    mv "${dir}/0/D.tmp" "${dir}/0/D"

    printf '(\n    (0 1e6)\n    (0.001 2e6)\n)\n' \
        > "${dir}/constant/plasticStrainVsYieldStress"
    printf '(\n    (0 (0 0 0))\n    (10 (1.3e6 0 0))\n)\n' \
        > "${dir}/constant/timeVsTraction"

    sed -i.bak \
        -e 's/^deltaT .*/deltaT          1;/' \
        -e 's/^writeInterval .*/writeInterval   1;/' \
        -e "s/^endTime .*/endTime         ${end_time};/" \
        "${dir}/system/controlDict"
    rm -f "${dir}/system/controlDict.bak"
}

run_restart_arm() {
    local arm="highOrder-restart"
    local cont="${REGRESSION_ROOT}/${arm}-continuous"
    local rest="${REGRESSION_ROOT}/${arm}-restarted"

    setup_restart_case "${cont}" 8
    setup_restart_case "${rest}" 6

    ( cd "${cont}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 ) || true
    ( cd "${rest}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 ) || true

    local d
    for d in "${cont}" "${rest}"; do
        if ! grep -q "^End" "${d}/${SOLVER_LOGFILE}" 2>/dev/null
        then
            echo "FAIL: ${arm}: $(basename "${d}") did not run to completion"
            failures=$((failures + 1))
            return
        fi
    done

    # The neighbour-side plastic history must be on disk, and plastic, or
    # the restart would be exact without it
    local f yielded=false
    for f in "${rest}"/6/*_compactFaceInterfaceNeighbour_epsilonPEq; do
        [[ -f "${f}" ]] || continue
        if awk '
            /^\($/ { inList = 1; next }
            /^\)$/ { inList = 0 }
            inList && $1 + 0 > 1e-12 { found = 1 }
            END { exit !found }' "${f}"
        then
            yielded=true
        fi
    done

    if [[ "${yielded}" == true ]]
    then
        echo "PASS: ${arm}: neighbour-side interface points have yielded" \
            "by t = 6"
    else
        echo "FAIL: ${arm}: no neighbour-side plastic history at t = 6"
        failures=$((failures + 1))
        return
    fi

    sed -i.bak \
        -e 's/^startFrom .*/startFrom       latestTime;/' \
        -e 's/^endTime .*/endTime         8;/' \
        "${rest}/system/controlDict"
    rm -f "${rest}/system/controlDict.bak"

    if ! ( cd "${rest}" && solids4Foam > log.solids4Foam.restart 2>&1 ) \
        || ! grep -q "^End" "${rest}/log.solids4Foam.restart"
    then
        echo "FAIL: ${arm}: the restart did not finish"
        failures=$((failures + 1))
        return
    fi

    local cmp rel max1 max2
    if ! cmp=$(compare_internal_vector_fields \
        "${cont}/8/D" "${rest}/8/D")
    then
        echo "FAIL: ${arm}: could not compare D at t = 8"
        failures=$((failures + 1))
        return
    fi

    read -r rel max1 max2 <<< "${cmp}"

    if awk "BEGIN {exit !(${rel} < ${RESTART_REL_MAX})}"
    then
        printf "PASS: %s: D at t = 8 differs from the uninterrupted run" \
            "${arm}"
        printf " by %.4g\n" "${rel}"
    else
        printf "FAIL: %s: D at t = 8 differs from the uninterrupted run" \
            "${arm}"
        printf " by %.4g\n" "${rel}"
        failures=$((failures + 1))
    fi
}

if [ "$CHECK_ONLY" = false ]; then
    run_parallel_arm interface
    run_parallel_arm simple
    run_one_cell_thick_arm

    # The high-order face quadrature is solved with PETSc
    if [[ -z "${PETSC_DIR:-}" ]]; then
        echo "SKIP: the high-order arms: PETSc is not installed"
    else
        run_high_order_arm movingLeastSquares
        run_high_order_arm kExactLeastSquares
        run_high_order_arm pointLeastSquares
        run_high_order_processor_interface_arm movingLeastSquares
        run_high_order_processor_interface_arm kExactLeastSquares
        run_high_order_processor_interface_arm pointLeastSquares
        for scheme in movingLeastSquares kExactLeastSquares pointLeastSquares
        do
            run_high_order_jacobian_arm "${scheme}"
            run_high_order_jacobian_arm "${scheme}" interface
        done
        run_high_order_boomeramg_arm kExactLeastSquares
        # foam-extend's polyMesh refuses a processor without cells in a 2-D
        # case, as it finds no empty direction there
        if [[ "$(solids4Foam::foamFlavour)" == foamextend ]]; then
            echo "SKIP: the empty-processor arms: foam-extend refuses a" \
                "2-D processor without cells"
        else
            run_high_order_processor_interface_arm movingLeastSquares \
                emptyProcessor
            run_high_order_processor_interface_arm kExactLeastSquares \
                emptyProcessor
        fi
        run_inclusion_plate_arm movingLeastSquares
        run_inclusion_plate_arm kExactLeastSquares
        run_inclusion_plate_arm pointLeastSquares
        run_inclusion_plate_arm kExactLeastSquares slot
        run_restart_arm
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
