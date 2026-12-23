#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

# ============================================================
# Normal viscous term of the wall pressure conditions
# Runs Test-wallNormalViscousTerm, which compares the face evaluation of
# wallNormalMomentum with the exact n & laplacian(u) of a divergence-free
# field on the curved, non-orthogonal, graded wall of an annular sector, in
# 2-D and 3-D and with a variable viscosity, on the wall of an
# axisymmetric wedge and round a convex corner of the wall, on a sequence of
# meshes, and in parallel against serial, and checks that its gain is bounded
# on a bevel two cells wide between sharp edges. See README.md
# ============================================================

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
APP="Test-wallNormalViscousTerm"

# Source solids4Foam scripts. From PATH, as a tutorial's Allrun does, since
# this case is run both in place and from a copy at a different depth
source solids4FoamScripts.sh

echo "============================================================"
echo "Normal viscous term of the wall pressure conditions"
echo "============================================================"

# A skip where the application is not built, and a failure in CI, where it
# always is
solids4Foam::requireTestApp "${APP}" || exit $(( $? - 1 ))

ROOT="${SCRIPT_DIR}/regressionTests"
BLOCK_MESH_DICT="$(solids4Foam::blockMeshDictDir)/blockMeshDict"
rm -rf "${ROOT}"
mkdir -p "${ROOT}"

# To stderr, so that the message is shown also when called inside a command
# substitution
function failed()
{
    {
        echo "FAIL: $1"
        echo "============================================================"
        echo "Regression test FAILED"
        echo "============================================================"
    } >&2
    exit 1
}

# Write the blockMeshDict of an annular sector: the wall r = 1 and the outer
# boundary r = 1.5, with the outer arc rotated by 0.25 rad against the inner
# one (radial cell faces about 30 degrees from the wall normal), graded
# along and away from the wall. Arguments: N (cells along the wall), DIM
function writeBlockMesh()
{
    local N=$1
    local DIM=$2

    awk -v N="${N}" -v DIM="${DIM}" 'BEGIN {
        t0 = 0.3; t1 = 1.3; d = 0.25; ri = 1.0; ro = 1.5
        if (DIM == 2) { z1 = 0.1; nz = 1; zb = "frontAndBack"; zt = "empty" }
        else { z1 = 0.6; nz = N/2; zb = ""; zt = "patch" }
        # x along the wall (theta decreasing), y away from it
        th[0] = t1; rr[0] = ri; th[1] = t0; rr[1] = ri
        th[2] = t0 + d; rr[2] = ro; th[3] = t1 + d; rr[3] = ro
        print "FoamFile\n{\n    version     2.0;\n    format      ascii;"
        print "    class       dictionary;\n    object      blockMeshDict;\n}\n"
        print "vertices\n("
        for (k = 0; k < 2; k++)
            for (i = 0; i < 4; i++)
                printf "    (%.15g %.15g %.15g)\n", rr[i]*cos(th[i]),
                    rr[i]*sin(th[i]), k*z1
        print ");\n\nblocks\n("
        printf "    hex (0 1 2 3 4 5 6 7) (%d %d %d)", N, N/2, nz
        printf " simpleGrading (1.5 2 %s)\n);\n\n", (DIM == 2 ? 1 : 1.3)
        print "edges\n("
        for (k = 0; k < 2; k++)
        {
            tm = 0.5*(t0 + t1)
            printf "    arc %d %d (%.15g %.15g %.15g)\n", 4*k, 4*k + 1,
                ri*cos(tm), ri*sin(tm), k*z1
            printf "    arc %d %d (%.15g %.15g %.15g)\n", 4*k + 3, 4*k + 2,
                ro*cos(tm + d), ro*sin(tm + d), k*z1
        }
        print ");\n\nboundary\n("
        print "    wall\n    {\n        type wall;\n        faces\n        ("
        print "            (0 4 5 1)\n        );\n    }"
        print "    outer\n    {\n        type patch;\n        faces\n        ("
        print "            (3 2 6 7)\n        );\n    }"
        print "    sides\n    {\n        type patch;\n        faces\n        ("
        print "            (0 3 7 4)\n            (1 5 6 2)\n        );\n    }"
        if (DIM == 2)
        {
            print "    frontAndBack\n    {\n        type empty;"
            print "        faces\n        ("
            print "            (0 1 2 3)\n            (4 7 6 5)\n        );\n    }"
        }
        else
        {
            print "    back\n    {\n        type patch;\n        faces\n        ("
            print "            (0 1 2 3)\n        );\n    }"
            print "    front\n    {\n        type patch;\n        faces\n        ("
            print "            (4 7 6 5)\n        );\n    }"
        }
        print ");"
    }' > "${BLOCK_MESH_DICT}"
}

# Write the blockMeshDict of an axisymmetric wedge (5 degrees about the z
# axis) of the annulus 0.5 < r < 1, 0 < z < 1, with the wall z = 0 (normal to
# the axis), graded away from the axis. Argument: N (cells along the wall)
function writeWedgeMesh()
{
    local N=$1

    awk -v N="${N}" 'BEGIN {
        a = 2.5*3.14159265358979/180; ri = 0.5; ro = 1.0
        print "FoamFile\n{\n    version     2.0;\n    format      ascii;"
        print "    class       dictionary;\n    object      blockMeshDict;\n}\n"
        print "vertices\n("
        for (k = 0; k < 2; k++)
        {
            printf "    (%.15g %.15g %d)\n", ri*cos(a), -ri*sin(a), k
            printf "    (%.15g %.15g %d)\n", ro*cos(a), -ro*sin(a), k
            printf "    (%.15g %.15g %d)\n", ro*cos(a), ro*sin(a), k
            printf "    (%.15g %.15g %d)\n", ri*cos(a), ri*sin(a), k
        }
        print ");\n\nblocks\n("
        printf "    hex (0 1 2 3 4 5 6 7) (%d 1 %d)", N, N
        print " simpleGrading (1.5 1 1.3)\n);\n\nedges\n(\n);\n"
        print "boundary\n("
        print "    wall\n    {\n        type wall;\n        faces\n        ("
        print "            (0 3 2 1)\n        );\n    }"
        print "    wedge0\n    {\n        type wedge;\n        faces\n        ("
        print "            (0 1 5 4)\n        );\n    }"
        print "    wedge1\n    {\n        type wedge;\n        faces\n        ("
        print "            (3 7 6 2)\n        );\n    }"
        print "    sides\n    {\n        type patch;\n        faces\n        ("
        print "            (0 4 7 3)\n            (1 2 6 5)\n            (4 5 6 7)"
        print "        );\n    }"
        print ");"
    }' > "${BLOCK_MESH_DICT}"
}

# Write the blockMeshDict of an L-shaped 2-D domain round a convex 90 degree
# corner of the wall: the fluid is [0, 2]^2 without [0, 1]^2, the wall is
# x = 1 (0 < y < 1) and y = 1 (0 < x < 1), all rotated by 0.3 rad and
# shifted. The fluid angle at the corner is 270 degrees, as at the trailing
# corners of the Turek-Hron flag. Argument: N (cells along each wall side)
function writeCornerMesh()
{
    local N=$1

    awk -v N="${N}" 'BEGIN {
        a = 0.3; ca = cos(a); sa = sin(a); x0 = 0.2; y0 = 0.1
        split("0 1 2 0 1 2 1 2", X, " "); split("1 1 1 2 2 2 0 0", Y, " ")
        print "FoamFile\n{\n    version     2.0;\n    format      ascii;"
        print "    class       dictionary;\n    object      blockMeshDict;\n}\n"
        print "vertices\n("
        for (k = 0; k < 2; k++)
            for (i = 1; i <= 8; i++)
                printf "    (%.15g %.15g %.15g)\n", x0 + ca*X[i] - sa*Y[i],
                    y0 + sa*X[i] + ca*Y[i], 0.1*k
        print ");\n\nblocks\n("
        printf "    hex (0 1 4 3 8 9 12 11) (%d %d 1) simpleGrading (1 1.5 1)\n", N, N
        printf "    hex (1 2 5 4 9 10 13 12) (%d %d 1) simpleGrading (1.5 1.5 1)\n", N, N
        printf "    hex (6 7 2 1 14 15 10 9) (%d %d 1) simpleGrading (1.5 1 1)\n", N, N
        print ");\n\nedges\n(\n);\n\nboundary\n("
        print "    wall\n    {\n        type wall;\n        faces\n        ("
        print "            (0 1 9 8)\n            (6 14 9 1)\n        );\n    }"
        print "    outer\n    {\n        type patch;\n        faces\n        ("
        print "            (0 8 11 3)\n            (3 11 12 4)\n            (4 12 13 5)"
        print "            (2 5 13 10)\n            (7 2 10 15)\n            (6 7 15 14)"
        print "        );\n    }"
        print "    frontAndBack\n    {\n        type empty;\n        faces\n        ("
        print "            (0 3 4 1)\n            (1 4 5 2)\n            (6 1 2 7)"
        print "            (8 9 12 11)\n            (9 10 13 12)\n            (14 15 10 9)"
        print "        );\n    }"
        print ");"
    }' > "${BLOCK_MESH_DICT}"
}

# Write the blockMeshDict of a 3-D domain round a ridge of the wall with a
# bevel that is two cells wide: the normals of the two sides are 50 degrees
# from that of the bevel (x direction), so both edges of the bevel are sharp.
# The edges of the bevel are arcs in the planes of the two sides: its width is
# 2/N at the ends and 15 % larger at mid-depth, so that its two columns of
# faces are not quite straight. Argument: N (cells along each side)
function writeBevelMesh()
{
    local N=$1

    awk -v N="${N}" 'BEGIN {
        r = 3.14159265358979/180; z1 = 0.5
        print "FoamFile\n{\n    version     2.0;\n    format      ascii;"
        print "    class       dictionary;\n    object      blockMeshDict;\n}\n"
        print "vertices\n("
        for (k = 0; k < 2; k++)
        {
            w = 1/N
            # Wall: end of side 1, edges of the bevel, end of side 2
            x[1] = -w/sin(40*r)*cos(40*r); y[1] = -w
            x[0] = -1.2*cos(40*r); y[0] = -1.2*sin(40*r)
            x[2] = x[1]; y[2] = w
            x[3] = x[0]; y[3] = -y[0]
            a[0] = -50; a[1] = -25; a[2] = 25; a[3] = 50
            for (j = 0; j < 2; j++)
                for (i = 0; i < 4; i++)
                    printf "    (%.15g %.15g %.15g)\n",
                        x[i] + 0.5*j*cos(a[i]*r), y[i] + 0.5*j*sin(a[i]*r),
                        k*z1
        }
        print ");\n\nblocks\n("
        for (i = 0; i < 3; i++)
            printf "    hex (%d %d %d %d %d %d %d %d) (%d %d %d) %s\n",
                i + 1, i, i + 4, i + 5, i + 9, i + 8, i + 12, i + 13,
                (i == 1 ? 2 : N), N/2, N/2, "simpleGrading (1 1 1)"
        print ");\n\nedges\n("
        w = 1.15/N
        for (i = 1; i < 3; i++)
            printf "    arc %d %d (%.15g %.15g %.15g)\n", i, i + 8,
                -w/sin(40*r)*cos(40*r), (i == 1 ? -w : w), 0.5*z1
        print ");\n\nboundary\n("
        print "    wall\n    {\n        type wall;\n        faces\n        ("
        for (i = 0; i < 3; i++)
            printf "            (%d %d %d %d)\n", i, i + 1, i + 9, i + 8
        print "        );\n    }"
        print "    outer\n    {\n        type patch;\n        faces\n        ("
        for (i = 0; i < 3; i++)
        {
            printf "            (%d %d %d %d)\n", i + 4, i + 12, i + 13, i + 5
            printf "            (%d %d %d %d)\n", i, i + 4, i + 5, i + 1
            printf "            (%d %d %d %d)\n", i + 8, i + 9, i + 13, i + 12
        }
        print "            (0 8 12 4)\n            (3 7 15 11)"
        print "        );\n    }\n);"
    }' > "${BLOCK_MESH_DICT}"
}

# Run one mesh; prints the result line of the application
function runCase()
{
    local NAME=$1
    local N=$2
    local DIM=$3
    local OPTS=$4

    local CASE_DIR="${ROOT}/${NAME}"
    mkdir -p "${CASE_DIR}/constant"
    cp -a "${SCRIPT_DIR}/0" "${SCRIPT_DIR}/system" "${CASE_DIR}/"
    (
        cd "${CASE_DIR}"
        mkdir -p "$(dirname "${BLOCK_MESH_DICT}")"
        if [[ "${DIM}" == "wedge" ]]
        then
            writeWedgeMesh "${N}"
        elif [[ "${DIM}" == "corner" ]]
        then
            writeCornerMesh "${N}"
        elif [[ "${DIM}" == "bevel" ]]
        then
            writeBevelMesh "${N}"
        else
            writeBlockMesh "${N}" "${DIM}"
        fi
        blockMesh > log.blockMesh 2>&1 || failed "blockMesh ${NAME}"
        # shellcheck disable=SC2086
        "${APP}" ${OPTS} > "log.${APP}" 2>&1 || failed "${APP} ${NAME}"
    )
    grep "^wallNormalViscousTerm" "${CASE_DIR}/log.${APP}"
}

# Observed order of the column KEY between two result lines
function order()
{
    local KEY=$1
    local A=$2
    local B=$3

    awk -v key="${KEY}" -v a="${A}" -v b="${B}" 'BEGIN {
        na = split(a, fa, " "); nb = split(b, fb, " ")
        for (i = 1; i < na; i++)
        {
            if (fa[i] == key) { ea = fa[i + 1] }
            if (fa[i] == "h") { ha = fa[i + 1] }
        }
        for (i = 1; i < nb; i++)
        {
            if (fb[i] == key) { eb = fb[i + 1] }
            if (fb[i] == "h") { hb = fb[i + 1] }
        }
        printf "%.3f\n", log(ea/eb)/log(ha/hb)
    }'
}

function value()
{
    local KEY=$1
    local LINE=$2

    awk -v key="${KEY}" -v l="${LINE}" 'BEGIN {
        n = split(l, f, " ")
        for (i = 1; i < n; i++) { if (f[i] == key) { print f[i + 1] } }
    }'
}

CHECKS="${ROOT}/log.checks"
: > "${CHECKS}"

# Check the orders of a series on its two finest meshes: the face term at
# least first order in the L2 and maximum norms (the cell operators: O(1)),
# and the wall pressure increment g/deltaCoeffs at least second order
function checkSeries()
{
    local LABEL=$1
    shift
    local LINES=("$@")
    local n=${#LINES[@]}
    local coarse="${LINES[n-2]}"
    local fine="${LINES[n-1]}"

    {
        echo "${LABEL}"
        printf "%s\n" "${LINES[@]}"
    } >> "${CHECKS}"

    for key in newL2 newLinf newPL2 oldL2 oldPL2
    do
        echo "  order ${key}: $(order "${key}" "${coarse}" "${fine}")" \
            | tee -a "${CHECKS}"
    done
    echo "  old/exact ratio on the finest mesh: $(value oldRatio "${fine}")" \
        | tee -a "${CHECKS}"

    awk -v a="$(order newL2 "${coarse}" "${fine}")" \
        -v b="$(order newPL2 "${coarse}" "${fine}")" \
        -v c="$(order newLinf "${coarse}" "${fine}")" \
        'BEGIN { exit !(a >= 0.8 && b >= 1.8 && c >= 0.8) }' \
        || failed "${LABEL}: face term or wall pressure increment order"

    awk -v r="$(value newRatio "${fine}")" \
        'BEGIN { exit !(r > 0.98 && r < 1.02) }' \
        || failed "${LABEL}: face term not consistent with the exact term"
}

echo "2-D, uniform viscosity"
LINES=()
for N in 10 20 40 80 160
do
    LINES+=("$(runCase "2d-n${N}" "${N}" 2 "")")
done
checkSeries "2-D, uniform viscosity" "${LINES[@]}"
LINES2D=("${LINES[@]}")

echo "2-D, variable viscosity"
LINES=()
for N in 10 20 40 80 160
do
    LINES+=("$(runCase "2dmu-n${N}" "${N}" 2 "-variableMu")")
done
checkSeries "2-D, variable viscosity" "${LINES[@]}"

echo "3-D, uniform viscosity"
LINES=()
for N in 8 16 32 64
do
    LINES+=("$(runCase "3d-n${N}" "${N}" 3 "")")
done
checkSeries "3-D, uniform viscosity" "${LINES[@]}"
LINES3D=("${LINES[@]}")

echo "Axisymmetric (wedge), uniform viscosity"
LINES=()
for N in 10 20 40 80
do
    LINES+=("$(runCase "wedge-n${N}" "${N}" wedge "")")
done
checkSeries "Axisymmetric (wedge), uniform viscosity" "${LINES[@]}"

# Convex 90 degree corner of the wall. The point fits do not mix the faces
# of the two sides: each side has its own one-sided value at the corner, so
# the faces next to the corner (cornerLinf) also converge (mixing the sides
# gives an error there that grows like 1/h)
echo "2-D convex corner"
LINES=()
for N in 10 20 40 80 160
do
    LINES+=("$(runCase "corner-n${N}" "${N}" corner "")")
done
checkSeries "2-D convex corner" "${LINES[@]}"
n=${#LINES[@]}
echo "  order cornerLinf: $(order cornerLinf "${LINES[n-2]}" "${LINES[n-1]}")" \
    | tee -a "${CHECKS}"
awk -v c="$(order cornerLinf "${LINES[n-2]}" "${LINES[n-1]}")" \
    'BEGIN { exit !(c >= 0.8) }' \
    || failed "2-D convex corner: order of the error next to the corner"
LINESCORNER=("${LINES[@]}")

# Ridge of the wall with a bevel two cells wide. The faces of the bevel have
# only one other column of faces on their side of the sharp edges, which does
# not determine the quadratic term across the bevel: its coefficient depends
# on the distortion of the two columns only, and is unbounded as they become
# straight. The term is left out of their fits, so that the gain of the
# evaluation is of order one on every mesh
echo "3-D bevel two cells wide"
echo "3-D bevel two cells wide" >> "${CHECKS}"
for N in 8 16 32 64
do
    LINE="$(runCase "bevel-n${N}" "${N}" bevel "")"
    echo "${LINE}" >> "${CHECKS}"
    echo "  N ${N}: gain $(value gain "${LINE}")" \
        "cornerLinf $(value cornerLinf "${LINE}")" | tee -a "${CHECKS}"
    awk -v g="$(value gain "${LINE}")" 'BEGIN { exit !(g > 0 && g < 10) }' \
        || failed "3-D bevel, N ${N}: gain of the evaluation"
done

# Parallel against serial: the processor boundary crosses the wall. In 2-D
# it is away from the edges of the wall patch; in 3-D it also crosses the
# edges of the patch, and on the corner mesh it passes through the corner
# with the two sides on different processors, and cuts the faces of one side
# next to it. The quadratic fits at the edges and corners use the faces of
# the whole patch, so the results must equal the serial ones (to round-off)
function runParallel()
{
    local CASE_DIR=$1
    (
        cd "${CASE_DIR}"
        decomposePar > log.decomposePar 2>&1 || failed "decomposePar"
        mpirun -np 2 "${APP}" -parallel > "log.${APP}.parallel" 2>&1 \
            || failed "${APP} -parallel"
    )
    grep "^wallNormalViscousTerm" "${CASE_DIR}/log.${APP}.parallel"
}

# Decompose the corner mesh of N cells per side by hand: processor 1 holds
# the block below the corner (the wall side x = 1) and the second and third
# columns of cells from the corner of the block left of it (the wall side
# y = 1), processor 0 the rest, including the cells of that side at the
# corner. blockMesh numbers the cells block by block, with i fastest
function writeCornerDecomposition()
{
    local CASE_DIR=$1
    local N=$2

    awk -v N="${N}" 'BEGIN {
        print "FoamFile\n{\n    version     2.0;\n    format      ascii;"
        print "    class       labelList;\n    object      cellDecomposition;"
        print "}\n"
        print 3*N*N "\n("
        for (j = 0; j < N; j++)
            for (i = 0; i < N; i++)
                print (i == N - 2 || i == N - 3 ? 1 : 0)
        for (c = 0; c < N*N; c++) print 0
        for (c = 0; c < N*N; c++) print 1
        print ")"
    }' > "${CASE_DIR}/constant/cellDecomposition"

    awk '{
        if ($1 == "method") { print "method          manual;" } else { print }
    } END {
        print "\nmanualCoeffs\n{\n    dataFile    \"cellDecomposition\";\n}"
    }' "${CASE_DIR}/system/decomposeParDict" > "${CASE_DIR}/decomposeParDict"
    mv "${CASE_DIR}/decomposeParDict" "${CASE_DIR}/system/decomposeParDict"
}

function compareParallel()
{
    local LABEL=$1
    local SERIAL=$2
    local PARALLEL=$3
    local TOL=$4

    {
        echo "${LABEL}"
        echo "${PARALLEL}"
    } >> "${CHECKS}"
    for key in newL1 newL2 newLinf cornerLinf
    do
        awk -v a="$(value "${key}" "${SERIAL}")" \
            -v b="$(value "${key}" "${PARALLEL}")" -v tol="${TOL}" \
            'BEGIN { d = a - b; if (d < 0) d = -d; exit !(d <= tol*a) }' \
            || failed "${LABEL}: ${key} differs from serial"
    done
    echo "  ${LABEL}: parallel equals serial to ${TOL}" | tee -a "${CHECKS}"
}

if command -v mpirun > /dev/null 2>&1
then
    echo "Parallel against serial"
    compareParallel "2-D parallel" "${LINES2D[1]}" \
        "$(runParallel "${ROOT}/2d-n20")" 1e-8
    compareParallel "3-D parallel" "${LINES3D[1]}" \
        "$(runParallel "${ROOT}/3d-n16")" 1e-8
    writeCornerDecomposition "${ROOT}/corner-n20" 20
    compareParallel "2-D convex corner parallel" "${LINESCORNER[1]}" \
        "$(runParallel "${ROOT}/corner-n20")" 1e-8
else
    echo "SKIP: parallel check (no mpirun)" | tee -a "${CHECKS}"
fi

echo "============================================================"
echo "Regression test PASSED"
echo "============================================================"
