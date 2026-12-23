#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"

# Source solids4Foam scripts
source "${SCRIPT_DIR}/../../../../applications/scripts/solids4FoamScripts.sh"

# ============================================================
# leftVentricle regression test
#
# The test runs the first 0.01 s (100 steps, the wall moving from about
# t = 0.003 s) on the coarsest mesh of the study (M1, 39,433 cells) on 2 ranks,
# with the time step and outer tolerance of ./Allrun medium, for
# 1. implicit: the tutorial's set-up (implicit coupling of order 4,
#    solids4Foam, second-order convection with the backflow stabilisation);
# 2. explicit: the same with the explicit coupling of order 4;
# 3. pimpleFoam: the tutorial's set-up solved by stock pimpleFoam, which must
#    give the implicit results;
# 4. upwind: first-order upwind convection without the backflow
#    stabilisation (./Allrun upwind);
# and checks for each:
#   - that every time step up to END_TIME has a volume: Allrun keeps only the
#     coupling rows with a "Converged: volume =" line, and a run with a single
#     row would show no volume change;
#   - that volume is conserved between the 3D and 0D models: the change in
#     the mesh volume against the change in the circulation's volume;
#   - the mitral and aortic patch pressures at t = 0.01 s against reference
#     values.
# Fluid enters through part of the aortic plane at the start of the run, so
# the backflow stabilisation acts in this window.
# ============================================================

# ------------------------------------------------------------
# Regression tolerances and reference values
# ------------------------------------------------------------

END_TIME=0.01
PARALLEL_N_PROCS=2

# Mesh M1 (system/meshDict)
MAX_CELL_SIZE=1.96e-3
FIRST_LAYER=2.94e-4
N_LAYERS=7

# As ./Allrun medium
DELTA_T=1e-4
OUTER_TOLERANCE=1e-8

# Largest |dV_LV + dV_0D| over the run (mL): 2.0e-8 (implicit, pimpleFoam,
# upwind) and 6.5e-8 (explicit) against a volume change of 0.0135 mL by
# t = 0.01 s; ./Allrun medium reaches 7e-7 mL over three cycles
VOLUME_TOL=1e-6

# Patch pressures at t = END_TIME (Pa) and their tolerance. The runs on
# macOS/clang (OpenFOAM-v2412 and v2512) and Linux/GCC (OpenFOAM-v2612) are
# within 4e-5 Pa of the references, and solids4Foam and pimpleFoam agree to
# 2e-7 Pa. The tolerance must stay below the difference between the implicit
# and explicit couplings, 0.011 Pa (mitral) and 0.004 Pa (aortic), so that the
# arms tell the two schemes apart. The two convection set-ups differ by about
# 0.7 Pa
REF_IMPLICIT_PMV=4978.45057006
REF_IMPLICIT_PAV=5011.22840198
REF_EXPLICIT_PMV=4978.43979722
REF_EXPLICIT_PAV=5011.22419989
REF_UPWIND_PMV=4977.71815909
REF_UPWIND_PAV=5011.96608489
PRESSURE_TOL=1e-3

# Log files
ALLRUN_LOGFILE="log.Allrun"

# Data files
COUPLING_FILE="postProcessing/circulationCoupling/0/coupling.dat"
VOLUME_FILE="volumeConservation.dat"

# As its Allrun, the case needs OpenFOAM.com; skip before the case set-up, which
# uses foamDictionary
solids4Foam::caseDoesNotRunWithFoamExtend
solids4Foam::caseDoesNotRunWithOpenFOAMOrg

echo "============================================================"
echo "leftVentricle regression test (M1, t <= ${END_TIME} s, ${PARALLEL_N_PROCS} ranks)"
echo "|dV_LV + dV_0D| < ${VOLUME_TOL} mL, patch pressures within ${PRESSURE_TOL} Pa"
echo "============================================================"
echo

prepare_case() {
    local d="$1"
    rm -rf "${d}"
    mkdir -p "${d}"

    # Copy the inputs only: no results of a previous run of the tutorial
    for item in "${SCRIPT_DIR}"/*; do
        base_item=$(basename "${item}")
        case "${base_item}" in
            regressionTests|postProcessing|processor*|log.*|images|*.png|*.dat)
                continue
                ;;
        esac
        if [[ "${base_item}" != "0" \
           && "${base_item}" =~ ^[0-9.eE+-]+$ ]]; then
            continue
        fi
        cp -a "${item}" "${d}/"
    done
    rm -rf "${d}/constant/polyMesh"

    set_entry "${d}/system/controlDict" endTime "${END_TIME}"
    set_entry "${d}/system/controlDict" writeInterval "${END_TIME}"
    set_entry "${d}/system/controlDict" deltaT "${DELTA_T}"
    set_entry "${d}/system/fvSolution" \
        PIMPLE/residualControl/U/tolerance "${OUTER_TOLERANCE}"
    set_entry "${d}/system/decomposeParDict" numberOfSubdomains "${PARALLEL_N_PROCS}"
    set_entry "${d}/system/meshDict" maxCellSize "${MAX_CELL_SIZE}"
    set_entry "${d}/system/meshDict" boundaryLayers/maxFirstLayerThickness \
        "${FIRST_LAYER}"
    set_entry "${d}/system/meshDict" boundaryLayers/nLayers "${N_LAYERS}"
    for patch in INLET OUTLET; do
        set_entry "${d}/system/meshDict" \
            "boundaryLayers/patchBoundaryLayers/${patch}/maxFirstLayerThickness" \
            "${FIRST_LAYER}"
        set_entry "${d}/system/meshDict" \
            "boundaryLayers/patchBoundaryLayers/${patch}/nLayers" \
            "${N_LAYERS}"
    done
}

set_entry() {
    foamDictionary -entry "$2" -set "$3" "$1" > /dev/null
}

# ------------------------------------------------------------
# Clean & run cases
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

CASES=(implicit explicit pimpleFoam upwind)

if [ "$CHECK_ONLY" = false ]; then
    for c in "${CASES[@]}"; do
        d="${REGRESSION_ROOT}/${c}"
        prepare_case "${d}"
        args=()
        case "${c}" in
            explicit)
                set_entry "${d}/constant/circulationProperties" \
                    coupling/scheme explicit
                ;;
            pimpleFoam|upwind)
                args=("${c}")
                ;;
        esac
        ( cd "${d}" && ./Allrun ${args[@]+"${args[@]}"} \
            > "${ALLRUN_LOGFILE}" 2>&1 ) \
            || true
    done
else
    echo "Running in check-only mode: skipping Allclean and Allrun"
fi

# The case also needs cfMesh: without cartesianMesh, Allrun writes a declared
# skip message, which is the only valid reason to skip the checks
if solids4Foam::regressionCaseSkipped \
    "${REGRESSION_ROOT}/implicit/${ALLRUN_LOGFILE}"
then
    echo "SKIP: no checks were made, because the tutorial skipped in this environment:"
    grep "command not found" "${REGRESSION_ROOT}/implicit/${ALLRUN_LOGFILE}" || true
    exit 0
fi

# ------------------------------------------------------------
# Checks
# ------------------------------------------------------------

failures=0

# The last row of a coupling.dat at t = END_TIME: "<Pmv> <Pav>", or nothing
end_pressures() {
    [[ -f "$1" ]] || return 0
    awk -v tend="${END_TIME}" '
        /^# time/ {
            for (i = 3; i <= NF; i++) {
                if ($i == "LV.inlet.Ppatch") cmv = i - 1
                if ($i == "LV.outlet.Ppatch") cav = i - 1
            }
        }
        /^#/ || NF == 0 { next }
        { d = $1 - tend; if (d < 0) d = -d; if (d < 1e-9) { pmv = $cmv; pav = $cav } }
        END { if (cmv > 0 && cav > 0 && pmv != "") print pmv, pav }
    ' "$1"
}

# check_pressure <label> <value> <reference>
check_pressure() {
    if awk -v v="$2" -v r="$3" -v tol="${PRESSURE_TOL}" \
        'BEGIN { d = v - r; exit !((d < 0 ? -d : d) < tol) }'
    then
        printf "PASS: %s = %s Pa (reference %s)\n" "$1" "$2" "$3"
    else
        printf "FAIL: %s = %s Pa (reference %s)\n" "$1" "$2" "$3"
        failures=$((failures + 1))
    fi
}

for scheme in "${CASES[@]}"; do
    d="${REGRESSION_ROOT}/${scheme}"

    case "${scheme}" in
        implicit|pimpleFoam)
            refPmv=${REF_IMPLICIT_PMV}
            refPav=${REF_IMPLICIT_PAV}
            ;;
        explicit)
            refPmv=${REF_EXPLICIT_PMV}
            refPav=${REF_EXPLICIT_PAV}
            ;;
        upwind)
            refPmv=${REF_UPWIND_PMV}
            refPav=${REF_UPWIND_PAV}
            ;;
    esac

    # Volume conservation over the run (written by Allrun)
    if [[ -s "${d}/${VOLUME_FILE}" ]]; then
        # A volume for each time step k deltaT, k = 1 to END_TIME/deltaT:
        # "<number missing>\t<number of steps>\t<time of the first missing>"
        dt=$(foamDictionary -entry deltaT -value "${d}/system/controlDict")
        samples=$(awk -v dt="${dt}" -v tend="${END_TIME}" '
            !/^#/ && NF {
                k = int($1/dt + 0.5)
                d = $1 - k*dt
                if ((d < 0 ? -d : d) < 1e-6*dt) seen[k] = 1
            }
            END {
                n = int(tend/dt + 0.5)
                for (k = 1; k <= n; k++) {
                    if (!(k in seen)) { m++; if (first == "") first = k*dt }
                }
                printf "%d\t%d\t%s", m, n, first
            }' "${d}/${VOLUME_FILE}")
        read -r nMissing nSteps firstMissing <<< "${samples}"
        if (( nMissing == 0 )); then
            printf "PASS: %s: a volume for each of the %s time steps\n" \
                "${scheme}" "${nSteps}"
        else
            printf "FAIL: %s: no volume for %s of the %s time steps, the" \
                "${scheme}" "${nMissing}" "${nSteps}"
            printf " first at t = %s\n" "${firstMissing}"
            failures=$((failures + 1))
        fi

        err=$(awk '!/^#/ { s = $4 < 0 ? -$4 : $4; if (s > m) m = s; n++ }
                   END { if (n > 0) printf "%.3g", m }' "${d}/${VOLUME_FILE}")
        if [[ -n "${err}" ]] && awk -v e="${err}" -v tol="${VOLUME_TOL}" \
            'BEGIN { exit !(e < tol) }'
        then
            printf "PASS: %s: max |dV_LV + dV_0D| = %s mL\n" "${scheme}" "${err}"
        else
            printf "FAIL: %s: max |dV_LV + dV_0D| = %s mL\n" "${scheme}" "${err}"
            failures=$((failures + 1))
        fi
    else
        echo "FAIL: ${scheme}: no ${VOLUME_FILE} (see ${d}/${ALLRUN_LOGFILE})"
        failures=$((failures + 1))
    fi

    # The patch pressures at the end of the run
    p=$(end_pressures "${d}/${COUPLING_FILE}")
    if [[ -z "${p}" ]]; then
        echo "FAIL: ${scheme}: no row at t = ${END_TIME} in ${COUPLING_FILE}"
        failures=$((failures + 1))
    else
        check_pressure "${scheme}: mitral pressure" "${p%% *}" "${refPmv}"
        check_pressure "${scheme}: aortic pressure" "${p##* }" "${refPav}"
    fi
done

# Clean cases again, keeping them when a check failed
if [[ "$CHECK_ONLY" = false && ${failures} -eq 0 ]]; then
    for scheme in "${CASES[@]}"; do
        ( cd "${REGRESSION_ROOT}/${scheme}" && ./Allclean > /dev/null 2>&1 ) \
            || true
    done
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
