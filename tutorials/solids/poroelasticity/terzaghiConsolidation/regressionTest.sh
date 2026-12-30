#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
FINE_DIR="${REGRESSION_ROOT}/fine"
COARSE_DIR="${REGRESSION_ROOT}/coarse"
SOLIDS4FOAM_SCRIPTS="${SCRIPT_DIR}/../../../../applications/scripts/solids4FoamScripts.sh"

if [[ -f "${SOLIDS4FOAM_SCRIPTS}" ]]; then
    source "${SOLIDS4FOAM_SCRIPTS}"
fi

# GNU sed, for the in-place edits below
solids4Foam::requireGnuSed

# ============================================================
# terzaghiConsolidation regression test
#
# The pore pressure and the displacement against the exact
# solution, on the mesh of the tutorial and on one with half the
# cells and four times the time step. The error falls by a
# factor of four between them: the scheme is second order in
# space and first order in time.
# ============================================================

FINE_CELLS=40
FINE_DELTA_T=0.002
COARSE_CELLS=20
COARSE_DELTA_T=0.008

# The times at which both runs write their fields
CHECK_TIMES=(0.2 0.4)

# Largest errors allowed on the fine mesh, as root mean squares: of the pore
# pressure relative to its initial value, and of the displacement vector
# relative to the exact one, which is vertical. The errors are at most 1.5e-3
# and 1.6e-3
P_ERR_MAX=2e-3
D_ERR_MAX=2e-3

# Smallest ratio allowed between the coarse and fine errors
RATIO_MIN=3.5

SOLVER_LOGFILE="log.solids4Foam"
ALLRUN_LOGFILE="log.Allrun"

echo "============================================================"
echo "terzaghiConsolidation regression test"
echo "Pore pressure error < ${P_ERR_MAX}, displacement error < ${D_ERR_MAX}"
echo "Coarse to fine error ratio > ${RATIO_MIN}"
echo "============================================================"
echo

run_case() {
    local dir="${1:?}"
    local cells="$2"
    local deltaT="$3"

    rm -rf "${dir:?}"
    mkdir -p "${dir}"

    local item base_item
    for item in "${SCRIPT_DIR}"/*; do
        base_item=$(basename "${item}")
        if [[ "${base_item}" == "regressionTests" ]]; then
            continue
        fi
        cp -a "${item}" "${dir}/"
    done

    # Results of an earlier run of the tutorial are copied with it
    ( cd "${dir}" && ./Allclean > /dev/null 2>&1 ) || true

    "${SOLIDS4FOAM_SED}" -i "s|(2 1 ${FINE_CELLS})|(2 1 ${cells})|" \
        "${dir}/system/blockMeshDict"
    solids4Foam::setDictEntry "${dir}/system/controlDict" deltaT "${deltaT}"

    ( cd "${dir}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 ) || true
}

# Print the errors "pressure displacement" at a time, against the exact
# solution
errors_at() {
    local dir="$1"
    local cells="$2"
    local t="$3"

    paste \
        <(solids4Foam::internalFieldValues "${dir}/${t}/porePressure") \
        <(solids4Foam::internalFieldValues "${dir}/${t}/D" | paste - - -) \
        | awk -F '\t' -v n="${cells}" -v t="${t}" '
        BEGIN {
            # Soil and loading of the case
            E = 20e6; nu = 0.3; q = 1e5; H = 1
            k = 1e-3; gammaW = 1e4; porosity = 0.2
            rK = 0.99/2e9 + (1 - 0.99)/1e5

            M = E*(1 - nu)/((1 + nu)*(1 - 2*nu))
            S = porosity*rK
            cv = (k/gammaW)/(1/M + S)
            p0 = q/(1 + S*M)
            pi = 4*atan2(1, 1)
        }
        NF != 4 {bad = 1}
        {
            for (i = 1; i <= NF; i++) if ($i !~ /^[-+0-9.eE]+$/) bad = 1

            # Two cells across the column
            z = (int((NR - 1)/2) + 0.5)*H/n
            p = 0; w = 0
            for (i = 0; i < 100; i++) {
                m = pi/2*(2*i + 1)
                a = exp(-m*m*cv*t/(H*H))
                if (a < 1e-30) break
                p += 2/m*sin(m*(H - z)/H)*a
                w += 2/(m*m)*cos(m*(H - z)/H)*a
            }
            p *= p0
            w = -(q*z - p0*H*w)/M
            sp += ($1 - p)^2; ww += w^2
            sw += $2^2 + $3^2 + ($4 - w)^2
        }
        END {
            if (bad || NR != 2*n) exit 1
            printf "%.4g\t%.4g\n", sqrt(sp/NR)/p0, sqrt(sw/ww)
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
    run_case "${FINE_DIR}" "${FINE_CELLS}" "${FINE_DELTA_T}"
    run_case "${COARSE_DIR}" "${COARSE_CELLS}" "${COARSE_DELTA_T}"
else
    echo "Running in check-only mode: skipping Allrun"
fi

if solids4Foam::regressionCaseSkipped "${FINE_DIR}/${ALLRUN_LOGFILE}"; then
    echo "Skipping regression checks because the tutorial skipped here"
    exit 0
fi

failures=0

for dir in "${FINE_DIR}" "${COARSE_DIR}"; do
    if grep -q "^End" "${dir}/${SOLVER_LOGFILE}" 2>/dev/null; then
        echo "PASS: $(basename "${dir}"): the run reached its end"
    else
        echo "FAIL: $(basename "${dir}"): the run did not reach its end"
        echo "Regression test FAILED"
        exit 1
    fi
done

for t in "${CHECK_TIMES[@]}"; do
    if ! fine=$(errors_at "${FINE_DIR}" "${FINE_CELLS}" "${t}") \
        || ! coarse=$(errors_at "${COARSE_DIR}" "${COARSE_CELLS}" "${t}")
    then
        echo "FAIL: t = ${t}: could not compare the fields with the solution"
        failures=$((failures + 1))
        continue
    fi

    read -r fineP fineD <<< "${fine}"
    read -r coarseP coarseD <<< "${coarse}"

    for check in "pore pressure"$'\t'"${fineP}"$'\t'"${coarseP}"$'\t'"${P_ERR_MAX}" \
        "displacement"$'\t'"${fineD}"$'\t'"${coarseD}"$'\t'"${D_ERR_MAX}"
    do
        read -r name fineErr coarseErr errMax <<< "${check}"
        ratio=$(awk "BEGIN {printf \"%.3g\", ${coarseErr}/${fineErr}}")

        if awk "BEGIN {exit !(${fineErr} < ${errMax} && ${ratio} > ${RATIO_MIN})}"
        then
            result=PASS
        else
            result=FAIL
            failures=$((failures + 1))
        fi
        echo "${result}: t = ${t}: ${name} error ${fineErr}, coarse to fine" \
            "ratio ${ratio}"
    done
done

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
