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
# layeredPipeShear regression test
# Runs the default case, E2/E1 = 10, on a coarse mesh with the
# segregated and the PETSc SNES solution algorithms, each on
# one processor and on two, and checks the largest equivalent
# strain and stress, that the shear stress is the only stress
# component in cylindrical coordinates that is loaded, and the
# circumferential displacement, with its sign, against the
# analytical solution.
# ============================================================

# Tangential traction on the outer surface, the traction entry of
# system/tangentialTractionDict, which the case copies
TAU=$(awk '$1 == "traction" { sub(/;.*/, "", $2); print $2; exit }' \
    "${SCRIPT_DIR}/system/tangentialTractionDict")

if [[ -z "${TAU}" ]]; then
    echo "FAIL: Could not read the traction from" \
        "system/tangentialTractionDict"
    exit 1
fi

# The test runs the tutorial mesh with half the block divisions in the radial
# and the circumferential directions, which is 6000 cells in place of 24 000.
# All the values below are for this mesh
N_CELLS=6000

# The largest equivalent strain and stress
REF_EPSILON_EQ=0.00123044408
REF_SIGMA_EQ=27343201.8
LOGGED_REL_ERR_MAX=1e-6

# The stress of every cell in cylindrical components, sigma:Transformed,
# relative to the tangential traction. The cylinder is in pure shear: the
# shear component, xy, reaches 3.95 times the traction and the largest of the
# other five components is 3e-8
SHEAR_STRESS_MIN=1
OTHER_STRESS_MAX=1e-6

# The circumferential displacement, u_theta, which unlike the shear stress
# depends on the materials, against the analytical solution of the README:
# with u_theta = A r + B/r in each material, the shear stress
# mu (du_theta/dr - u_theta/r) = -2 mu B/r^2, and u_theta = 0 at the bore,
# u_theta and the shear stress continuous at the interface and the shear
# stress equal to the traction at the outer surface give
#     u_theta = tau R3^2/(2 mu1) (r/R1^2 - 1/r),          R1 <= r <= R2
#     u_theta = tau R3^2/2 [(1/(mu1 R1^2) - 1/(mu1 R2^2) + 1/(mu2 R2^2)) r
#               - 1/(mu2 r)],                             R2 <= r <= R3
# As the radial displacement is zero and u_theta does not vary around the
# cylinder, the volumetric strain is zero, so u_theta depends on the shear
# moduli only. A positive traction acts in the direction of a right-handed
# rotation about the axis, z, and u_theta = D & (z ^ e_r) takes the same
# direction as positive, so that a traction of the opposite sign gives
# u_theta of the opposite sign. The radii, the materials, E2/E1 = 10, are
# those of system/blockMeshDict and constant/mechanicalProperties.template,
# and the traction is TAU, from system/tangentialTractionDict
R_BORE=0.05
R_INTERFACE=0.07
R_OUTER=0.1
E_INNER=20e9
NU_INNER=0.35
E_OUTER=200e9
NU_OUTER=0.3

# u_theta is taken from the displacement sampled along the radius of
# system/sample, at 45.375 degrees from the x axis, at the outer surface,
# where it depends on both materials, and halfway across the inner material,
# where it depends on the inner material only. Not at the interface: the
# sample there is close to the mean of the two cells next to it, which misses
# the change of slope by more than 1%. On this mesh u_theta differs from the
# analytical solution by 0.12% at the outer surface and 0.17% halfway across
# the inner material, where the README gives 0.03% at the outer surface on the
# tutorial mesh
U_THETA_RADII=(
    "${R_OUTER}"
    0.06
)
SAMPLE_ANGLE=45.375
U_THETA_REL_ERR_MAX=5e-3

SOLVER_LOGFILE="log.solids4Foam"
ALLRUN_LOGFILE="log.Allrun"
MESH_LOGFILE="log.blockMesh"

APPROACHES=(
    segregated
    petscSnes
)

# Each solution algorithm runs on one processor and then on the two of
# system/decomposeParDict, whose boundary cuts across the material interface.
# The parallel runs are held to the same references and tolerances
RUN_MODES=(
    serial
    parallel
)
N_PROCS=2

echo "============================================================"
echo "layeredPipeShear regression test"
echo "Mesh                           : ${N_CELLS} cells"
echo "Run modes                      : serial, parallel (${N_PROCS} processors)"
echo "Max epsilonEq, sigmaEq error   < ${LOGGED_REL_ERR_MAX}"
echo "Shear stress / traction        > ${SHEAR_STRESS_MIN}"
echo "Other stresses / traction      < ${OTHER_STRESS_MAX}"
echo "u_theta relative error         < ${U_THETA_REL_ERR_MAX}"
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

    # Halve the block divisions of the mesh of the copy
    local mesh_dict="${CASE_DIR}/system/blockMeshDict"

    sed -e 's/(20 120 1)/(10 60 1)/' \
        -e 's/(30 120 1)/(15 60 1)/' \
        "${mesh_dict}" > "${mesh_dict}.tmp"
    mv "${mesh_dict}.tmp" "${mesh_dict}"
}

# The last value that the solver logged as "<label> = <value>"
logged_value() {
    { grep "$1" "${CASE_DIR}/${SOLVER_LOGFILE}" 2> /dev/null || true; } \
        | tail -n 1 \
        | awk -F '=' '{print $2}' \
        | tr -d '[:space:]'
}

# From a field of the stress in cylindrical components, as
# "shear<TAB>other": the largest magnitude of the shear component and the
# largest magnitude of the other five components over the cells, relative to
# the traction. The six components of a cell are xx, xy, xz, yy, yz and zz
stress_components() {
    local values

    values=$(solids4Foam::internalFieldValues "$1" 2> /dev/null) || return 1

    awk -v tau="${TAU}" '
    {
        v = ($1 < 0 ? -$1 : $1)
        if (NR % 6 == 2) {
            if (v > shear) { shear = v }
        } else if (v > other) {
            other = v
        }
    }
    END {
        if (NR == 0 || NR % 6 != 0) { exit 1 }
        printf "%.8g\t%.8g\n", shear/tau, other/tau
    }' <<< "${values}"
}

# From the displacement sampled along a radius, a file of rows of the radius
# and the three components of D, as "r<TAB>u_theta<TAB>analytical u_theta" at
# the sample point nearest to the radius of the second argument, which must
# be within 0.1% of it. Rows that are not four numbers are skipped
u_theta_at() {
    awk -v r0="$2" -v angle="${SAMPLE_ANGLE}" -v tau="${TAU}" \
        -v r1="${R_BORE}" -v r2="${R_INTERFACE}" -v r3="${R_OUTER}" \
        -v e1="${E_INNER}" -v nu1="${NU_INNER}" \
        -v e2="${E_OUTER}" -v nu2="${NU_OUTER}" '
    function analytical(r) {
        if (r < r2) {
            return tau*r3^2/(2*mu1)*(r/r1^2 - 1/r)
        }
        return tau*r3^2/2*((1/(mu1*r1^2) - 1/(mu1*r2^2) + 1/(mu2*r2^2))*r \
            - 1/(mu2*r))
    }
    BEGIN {
        mu1 = e1/(2*(1 + nu1))
        mu2 = e2/(2*(1 + nu2))
        a = angle*atan2(0, -1)/180
    }
    BEGIN {
        number = "^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?$"
    }
    NF != 4 || $1 !~ number || $2 !~ number || $3 !~ number \
        || $4 !~ number { next }
    {
        d = $1 - r0
        if (d < 0) { d = -d }
        if (!found || d < best) {
            found = 1
            best = d
            r = $1
            u = -$2*sin(a) + $3*cos(a)
        }
    }
    END {
        if (!found || best > 1e-3*r0) { exit 1 }
        printf "%.10g\t%.10g\t%.10g\n", r, u, analytical(r)
    }' "$1"
}

# PASS if |value - reference| < tolerance*|scale|
check_value() {
    local label="$1" value="$2" reference="$3" scale="$4" tolerance="$5"
    local err

    err=$(awk "BEGIN {d = (${value}) - (${reference}); \
        if (d < 0) d = -d; s = (${scale}); if (s < 0) s = -s; \
        printf \"%.6g\", d/s}")

    if awk "BEGIN {exit !(${err} < ${tolerance})}"; then
        printf "PASS: %s = %.9g (reference %.9g, error %.3g)\n" \
            "${label}" "${value}" "${reference}" "${err}"
    else
        printf "FAIL: %s = %.9g (reference %.9g, error %.3g)\n" \
            "${label}" "${value}" "${reference}" "${err}"
        failures=$((failures + 1))
    fi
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

# check_case <run mode>
check_case() {
    local run_mode="$1"

    # Allrun does not stop when a step fails, and the checks below read
    # results that a failed run may still have written. So the solver must
    # have finished, and no step that solids4Foam::runApplication ran may have
    # failed (solids4Foam::runParallel reports no failure; the End check
    # covers the parallel solver)
    if grep -q "^End[[:space:]]*$" "${CASE_DIR}/${SOLVER_LOGFILE}" \
        2> /dev/null
    then
        echo "PASS: the solver finished"
    else
        echo "FAIL: the solver did not finish; see" \
            "${CASE_DIR}/${SOLVER_LOGFILE}"
        failures=$((failures + 1))
    fi

    if [[ ! -r "${CASE_DIR}/${ALLRUN_LOGFILE}" ]]; then
        echo "FAIL: Could not read ${CASE_DIR}/${ALLRUN_LOGFILE}"
        failures=$((failures + 1))
    elif grep -q "failed with exit code" "${CASE_DIR}/${ALLRUN_LOGFILE}"
    then
        echo "FAIL: a step of Allrun failed; see ${CASE_DIR}/${ALLRUN_LOGFILE}"
        failures=$((failures + 1))
    else
        echo "PASS: every step of Allrun succeeded"
    fi

    # A parallel run is one on the processors of system/decomposeParDict
    if [[ "${run_mode}" == "parallel" ]]; then
        if grep -Eq "^nProcs[[:space:]]*:[[:space:]]*${N_PROCS}[[:space:]]*$" \
            "${CASE_DIR}/${SOLVER_LOGFILE}" 2> /dev/null
        then
            echo "PASS: the solver ran on ${N_PROCS} processors"
        else
            echo "FAIL: the solver did not run on ${N_PROCS} processors"
            failures=$((failures + 1))
        fi
    fi

    # Two materials, each with its own law
    local n_laws
    n_laws=$({ grep -c "Selecting mechanical constitutive law" \
        "${CASE_DIR}/${SOLVER_LOGFILE}" 2> /dev/null || true; })

    if [[ "${n_laws}" == 2 ]]; then
        echo "PASS: the case constructed two mechanical constitutive laws"
    else
        echo "FAIL: the case constructed ${n_laws:-0} mechanical constitutive" \
            "laws, not two"
        failures=$((failures + 1))
    fi

    # The coarse mesh that the references were recorded on
    local n_cells
    n_cells=$({ grep "nCells:" "${CASE_DIR}/${MESH_LOGFILE}" 2> /dev/null \
        || true; } | head -n 1 | awk '{print $2}')

    if [[ "${n_cells}" == "${N_CELLS}" ]]; then
        echo "PASS: the mesh has ${N_CELLS} cells"
    else
        echo "FAIL: the mesh has ${n_cells:-an unknown number of} cells," \
            "not ${N_CELLS}"
        failures=$((failures + 1))
    fi

    # The largest equivalent strain and stress
    local epsilon_eq sigma_eq

    epsilon_eq=$(logged_value "Max epsilonEq")
    sigma_eq=$(logged_value "Max sigmaEq (von Mises stress)")

    if [[ -z "${epsilon_eq}" || -z "${sigma_eq}" ]]; then
        echo "FAIL: Could not find the largest equivalent strain and stress" \
            "in ${SOLVER_LOGFILE}"
        failures=$((failures + 1))
    else
        check_value "Max epsilonEq" "${epsilon_eq}" \
            "${REF_EPSILON_EQ}" "${REF_EPSILON_EQ}" "${LOGGED_REL_ERR_MAX}"
        check_value "Max sigmaEq" "${sigma_eq}" \
            "${REF_SIGMA_EQ}" "${REF_SIGMA_EQ}" "${LOGGED_REL_ERR_MAX}"
    fi

    # The stress in cylindrical components
    local latest_time stress_file result shear other

    latest_time=$(solids4Foam::latestTime "${CASE_DIR}")
    stress_file="${CASE_DIR}/${latest_time}/sigma:Transformed"

    if [[ -z "${latest_time}" || ! -f "${stress_file}" ]]; then
        echo "FAIL: Could not find the stress in cylindrical components"
        failures=$((failures + 1))
    elif ! result=$(stress_components "${stress_file}"); then
        echo "FAIL: Could not read the stress in cylindrical components"
        failures=$((failures + 1))
    else
        IFS=$'\t' read -r shear other <<< "${result}"

        if awk "BEGIN {exit !(${shear} > ${SHEAR_STRESS_MIN} \
            && ${other} < ${OTHER_STRESS_MAX})}"
        then
            printf "PASS: Only the shear stress is loaded: %.6g of the" \
                "${shear}"
        else
            printf "FAIL: Not only the shear stress is loaded: %.6g of the" \
                "${shear}"
            failures=$((failures + 1))
        fi
        printf " traction, against %.3g for the other components\n" "${other}"
    fi

    # The circumferential displacement at the radii of U_THETA_RADII, against
    # the analytical solution, from the displacement sampled at the latest
    # time, which foam-extend writes to postProcessing/sets and the other
    # variants to postProcessing/sample
    local sample_file="" dir file radius r_sample u_theta u_analytical

    for dir in sample sets; do
        file="${CASE_DIR}/postProcessing/${dir}/${latest_time}/line_D.xy"
        if [[ -n "${latest_time}" && -f "${file}" ]]; then
            sample_file="${file}"
            break
        fi
    done

    for radius in "${U_THETA_RADII[@]}"; do
        if [[ -z "${sample_file}" ]]; then
            echo "FAIL: Could not find the sampled displacement, line_D.xy"
            failures=$((failures + 1))
            break
        elif ! result=$(u_theta_at "${sample_file}" "${radius}"); then
            echo "FAIL: Could not read the circumferential displacement at" \
                "r = ${radius} from ${sample_file}"
            failures=$((failures + 1))
        else
            IFS=$'\t' read -r r_sample u_theta u_analytical <<< "${result}"
            check_value "u_theta at r = ${r_sample}" "${u_theta}" \
                "${u_analytical}" "${u_analytical}" "${U_THETA_REL_ERR_MAX}"
        fi
    done
}

failures=0

if [ "$CHECK_ONLY" = false ]; then
    prepare_case

    for approach in "${APPROACHES[@]}"; do
        for run_mode in "${RUN_MODES[@]}"; do
            echo
            echo "------------------------------------------------------------"
            echo "Testing approach: ${approach}, ${run_mode}"
            echo "------------------------------------------------------------"

            # A run that fails is reported by the checks, not by stopping here
            ( cd "${CASE_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
            (
                cd "${CASE_DIR}"
                ./Allrun "${approach}" "${run_mode}" \
                    > "${ALLRUN_LOGFILE}" 2>&1
            ) || true

            if solids4Foam::regressionCaseSkipped \
                "${CASE_DIR}/${ALLRUN_LOGFILE}"
            then
                echo "Skipping ${approach} because it is unavailable in" \
                    "this environment"
                continue
            fi

            check_case "${run_mode}"
        done
    done

    ( cd "${CASE_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
else
    echo "Running in check-only mode: skipping Allclean and Allrun"

    if solids4Foam::regressionCaseSkipped "${CASE_DIR}/${ALLRUN_LOGFILE}"; then
        echo "Skipping regression checks because the tutorial skipped in this environment"
        exit 0
    fi

    # The run mode of the case that was left in place, from what Allrun prints
    run_mode="serial"
    if grep -q "^Running in parallel" "${CASE_DIR}/${ALLRUN_LOGFILE}" \
        2> /dev/null
    then
        run_mode="parallel"
    fi

    check_case "${run_mode}"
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
