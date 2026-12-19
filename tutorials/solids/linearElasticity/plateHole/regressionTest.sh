#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
SOLIDS4FOAM_SCRIPTS="${SCRIPT_DIR}/../../../../applications/scripts/solids4FoamScripts.sh"
SOLIDS4FOAM_ROOT_ABS=$(cd "${SCRIPT_DIR}/../../../../" && pwd)

if [[ -f "${SOLIDS4FOAM_SCRIPTS}" ]]; then
    source "${SOLIDS4FOAM_SCRIPTS}"
fi

# GNU sed, for the in-place edits below
solids4Foam::requireGnuSed

# ============================================================
# Plate-with-hole regression tests
# Checks numerical vs analytical solution for the displacement
# (segregated/petscSnes/petscSnesPressure/high-order variants) and
# pressure-displacement
#
# Note that petscSnesPressure and pressureDisplacement* are different things:
# petscSnesPressure is the mixed displacement-pressure form of
# linearGeometryTotalDisplacement (solvePressure yes), whereas
# pressureDisplacement* selects coupledPressureDisplacementSolid, which runs
# on foam-extend only.
# solution options.
# ============================================================

# ------------------------------------------------------------
# Regression tolerances
# ------------------------------------------------------------

DISP_TOL=1e-7
POINT_DISP_TOL=1e-7
STRESS_TOL=2e5

PD_DISP_TOL=3.0e-4
PD_POINT_DISP_TOL=3.0e-4
PD_SIGMA_TOL=2.0e5
PD_P_TOL=9.0e4

SOLVER_LOGFILE="log.solids4Foam"
ALLRUN_LOGFILE="log.Allrun"
PARALLEL_N_PROCS=2

APPROACHES=(
    segregated
    petscSnes
    petscSnesPressure
    highOrder-movingLeastSquares
    highOrder-kExactLeastSquares
    highOrder-pointLeastSquares
    highOrder-movingLeastSquares-parallel
    highOrder-kExactLeastSquares-parallel
    highOrder-pointLeastSquares-parallel
    highOrderFourthOrder
)

PRESSURE_DISPLACEMENT_CASES=(
    "pressureDisplacementCompressible coarse"
    "pressureDisplacementCompressible medium"
    "pressureDisplacementIncompressible coarse"
    "pressureDisplacementIncompressible medium"
)

# ------------------------------------------------------------
# Against the removed legacy mechanicalModel
# ------------------------------------------------------------
# From the last commit that had it (mcl-stage8-coverage, c3a92b3d).
#
# segregated and petscSnesPressure: the final D, as the max and mean component
# magnitude of the field as written. For isotropic linear elasticity a
# deviatoric projection and the declared volumetric split are the same
# operation, so the framework reproduced the legacy D fields to the precision
# written, 2e-12 at most. These are OpenFOAM.com v2512's, the same as
# OpenFOAM.org 9's; foam-extend 4.1 gives a segregated D 3.6e-4 larger at most,
# and the tolerance, 5e-4 of the largest value, covers that. Both norms are
# within the largest pointwise difference, so the bound carries over
declare -A REF_D_MAX=(
    [segregated]=1.05063e-05
    [petscSnesPressure]=1.05169e-05
)
declare -A REF_D_MEAN=(
    [segregated]=2.56367713626666e-06
    [petscSnesPressure]=2.56525614836667e-06
)
REF_D_REL_TOL=5e-4

# The pressure-displacement cases, on foam-extend 4.1, where
# coupledPressureDisplacementSolid runs: DError and pErr maxima, as logged. The
# model runs in linear mode here, where the law is not evaluated and the
# stiffness is the same shear modulus on both paths, so the framework matched
# them to the 1e-6 relative it was held to. These are the legacy values CI
# logged (foam-extend-4.1-PETSc image, mcl-stage8-coverage 652cdb62). A macOS
# foam-extend 4.1 build gave 0.0001275 and 38740.5 for the compressible case,
# up to 40% apart, so this solver's answer here depends on the build, not only
# on round-off, and the values hold for the CI build. The log gives six
# figures; the tolerance, 1e-5 relative, is a few units in the last one
declare -A REF_PD=(
    # case : DError max, pErr max
    [pressureDisplacementCompressible-coarse]="7.748e-05 22215.6"
    [pressureDisplacementIncompressible-coarse]="8.66026e-05 31612.4"
)
REF_PD_REL_TOL=1e-5

# The serial kExactLeastSquares and pointLeastSquares arms use the high-order
# Jacobian (highOrderJacobian true), whose symmetry-face rows have the
# coefficient layout of these cell reconstructions. It preconditions the
# matrix-free solve, so it changes the Krylov iterations, not the answer: a
# correct Jacobian takes about 5 in all, while a wrong symmetry-face layout
# takes about 60, as the compact Jacobian does (OpenFOAM v2512, PETSc 3.22).
# The parallel arms keep the compact Jacobian, as the high-order Jacobian is
# serial-only
HIGH_ORDER_JACOBIAN_KSP_MAX=20

echo "============================================================"
echo "Plate-with-hole regression tests"
echo "DDifference LInf        < ${DISP_TOL}"
echo "pointDDifference LInf   < ${POINT_DISP_TOL}"
echo "Stress component-0 LInf < ${STRESS_TOL}"
echo "Pressure-displacement DError max      < ${PD_DISP_TOL}"
echo "Pressure-displacement pointDError max < ${PD_POINT_DISP_TOL}"
echo "Pressure-displacement sigma*Err max   < ${PD_SIGMA_TOL}"
echo "Pressure-displacement pErr max        < ${PD_P_TOL}"
echo "============================================================"
echo

prepare_case() {
    local case_dir="$1"

    rm -rf "${case_dir}"
    mkdir -p "${case_dir}"

    for item in "${SCRIPT_DIR}"/*; do
        local base_item
        base_item=$(basename "${item}")
        if [[ "${base_item}" == "regressionTests" ]]; then
            continue
        fi
        cp -a "${item}" "${case_dir}/"
    done

    # The regression copy lives deeper than the source tutorial, so the
    # relative SOLIDS4FOAM_ROOT in this local library build no longer points to
    # the repository root.
    if [[ -f "${case_dir}/src/Make/options" ]]; then
        "${SOLIDS4FOAM_SED}" -i.bak \
            "s|^SOLIDS4FOAM_ROOT := .*|SOLIDS4FOAM_ROOT := ${SOLIDS4FOAM_ROOT_ABS}|" \
            "${case_dir}/src/Make/options"
    fi

    sed -E -i.bak \
        "s/^[[:space:]]*numberOfSubdomains[[:space:]]+[0-9]+;/numberOfSubdomains ${PARALLEL_N_PROCS};/" \
        "${case_dir}/system/decomposeParDict"
    rm -f "${case_dir}/system/decomposeParDict.bak"

}

run_case() {
    local case_name="$1"
    shift

    local case_dir="${REGRESSION_ROOT}/${case_name}"
    local requested="$1"

    prepare_case "${case_dir}"

    case "${requested}" in
        highOrder-movingLeastSquares)
            sed -E -i.bak \
                "s/^([[:space:]]*)type[[:space:]]+(movingLeastSquares|kExactLeastSquares|pointLeastSquares);/\\1type movingLeastSquares;/" \
                "${case_dir}/constant/solidProperties.highOrder"
            rm -f "${case_dir}/constant/solidProperties.highOrder.bak"
            set -- highOrder "${@:2}"
            ;;
        highOrder-kExactLeastSquares|highOrder-pointLeastSquares)
            # The high-order Jacobian with a cell reconstruction
            local least_squares_type="${requested#highOrder-}"
            sed -E -i.bak \
                -e "s/^([[:space:]]*)type[[:space:]]+(movingLeastSquares|kExactLeastSquares|pointLeastSquares);/\\1type ${least_squares_type};/" \
                -e "s/^([[:space:]]*)highOrderJacobian[[:space:]]+(true|false);/\\1highOrderJacobian true;/" \
                "${case_dir}/constant/solidProperties.highOrder"
            rm -f "${case_dir}/constant/solidProperties.highOrder.bak"
            set -- highOrder "${@:2}"
            ;;
        highOrder-movingLeastSquares-parallel|highOrder-kExactLeastSquares-parallel|highOrder-pointLeastSquares-parallel)
            local least_squares_type="${requested#highOrder-}"
            least_squares_type="${least_squares_type%-parallel}"
            sed -E -i.bak \
                -e "s/^([[:space:]]*)type[[:space:]]+(movingLeastSquares|kExactLeastSquares|pointLeastSquares);/\\1type ${least_squares_type};/" \
                -e "s/^([[:space:]]*)highOrderJacobian[[:space:]]+(true|false);/\\1highOrderJacobian false;/" \
                "${case_dir}/constant/solidProperties.highOrder"
            rm -f "${case_dir}/constant/solidProperties.highOrder.bak"
            set -- highOrder parallel
            ;;
    esac

    ( cd "${case_dir}" && ./Allclean > /dev/null 2>&1 ) || true
    ( cd "${case_dir}" && ./Allrun "$@" > "${ALLRUN_LOGFILE}" 2>&1 )

    echo "${case_dir}"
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
    rm -rf "${REGRESSION_ROOT}"
    mkdir -p "${REGRESSION_ROOT}"

    for approach in "${APPROACHES[@]}"; do
        run_case "${approach}" "${approach}" > /dev/null
    done

    for case_args in "${PRESSURE_DISPLACEMENT_CASES[@]}"; do
        IFS=' ' read -r approach mesh <<< "${case_args}"
        run_case "${approach}-${mesh}" "${approach}" "${mesh}" > /dev/null
    done
else
    echo "Running in check-only mode: skipping Allclean and Allrun"
fi

extract_disp_linf() {
    local case_dir="$1"
    local field="$2"

    grep -A2 "Writing ${field} field" "${case_dir}/${SOLVER_LOGFILE}" \
        | grep "Norms:" -A1 \
        | tail -n 1 \
        | awk '{print $3}' \
        || true
}

extract_stress_linf_comp0() {
    local case_dir="$1"

    grep -A6 "Writing cellStressDifference field" \
        "${case_dir}/${SOLVER_LOGFILE}" \
        | tail -6 \
        | awk '
            /Component:[[:space:]]*0/ {getline; getline; print $3}
        ' \
        || true
}

extract_log_value() {
    local case_dir="$1"
    local label="$2"

    grep "${label}" "${case_dir}/${SOLVER_LOGFILE}" 2>/dev/null \
        | tail -n 1 \
        | awk '{print $NF}' \
        || true
}

check_less_than() {
    local case_name="$1"
    local label="$2"
    local value="$3"
    local tolerance="$4"

    if [[ -z "${value}" ]]; then
        echo "FAIL: ${case_name}: could not extract ${label}"
        failures=$((failures + 1))
    elif awk "BEGIN {exit !(${value} < ${tolerance})}"; then
        printf "PASS: %s: %s = %.6g\n" "${case_name}" "${label}" "${value}"
    else
        printf "FAIL: %s: %s = %.6g\n" "${case_name}" "${label}" "${value}"
        failures=$((failures + 1))
    fi
}

# Every arm takes its material from the mechanicalConstitutiveLaw framework
check_used_framework() {
    local approach="$1"
    local log="${2}/${SOLVER_LOGFILE}"

    if [[ ! -f "${log}" ]]; then
        echo "FAIL: ${approach}: no solver log to check"
        failures=$((failures + 1))
    elif ! grep -q "Selecting mechanical constitutive law" "${log}"; then
        echo "FAIL: ${approach}: constructed no mechanical constitutive law"
        failures=$((failures + 1))
    fi
}

failures=0

for approach in "${APPROACHES[@]}"; do
    case_dir="${REGRESSION_ROOT}/${approach}"
    if solids4Foam::regressionCaseSkipped "${case_dir}/${ALLRUN_LOGFILE}"; then
        echo "SKIP: ${approach}"
        continue
    fi
    check_used_framework "${approach}" "${case_dir}"
    check_less_than \
        "${approach}" "DDifference LInf" \
        "$(extract_disp_linf "${case_dir}" "DDifference")" \
        "${DISP_TOL}"
    check_less_than \
        "${approach}" "pointDDifference LInf" \
        "$(extract_disp_linf "${case_dir}" "pointDDifference")" \
        "${POINT_DISP_TOL}"
    check_less_than \
        "${approach}" "stress component-0 LInf" \
        "$(extract_stress_linf_comp0 "${case_dir}")" \
        "${STRESS_TOL}"
done

for approach in \
    highOrder-kExactLeastSquares \
    highOrder-pointLeastSquares
do
    case_dir="${REGRESSION_ROOT}/${approach}"

    if solids4Foam::regressionCaseSkipped "${case_dir}/${ALLRUN_LOGFILE}"; then
        continue
    fi

    ksp_its=$(
        grep -o "Linear solve converged due to [A-Z_]* iterations [0-9]*" \
            "${case_dir}/${SOLVER_LOGFILE}" 2>/dev/null \
            | awk '{n += $NF; found = 1} END {if (found) print n}'
    )
    check_less_than \
        "${approach}" "Krylov iterations" "${ksp_its}" \
        "$((HIGH_ORDER_JACOBIAN_KSP_MAX + 1))"
done

# ------------------------------------------------------------
# segregated and petscSnesPressure against the legacy D fields
# ------------------------------------------------------------
# Checking against the analytical tolerances does not do this: both models
# solve this problem well within them, so a framework that disagreed with the
# legacy model would still pass them.
#
# highOrderFourthOrder has no legacy counterpart - it asks for the full
# material tangent, which the legacy model did not have - so it is covered by
# its tolerances only
for approach in segregated petscSnesPressure; do
    case_dir="${REGRESSION_ROOT}/${approach}"

    if solids4Foam::regressionCaseSkipped "${case_dir}/${ALLRUN_LOGFILE}"; then
        echo "SKIP: ${approach} against the reference"
        continue
    fi

    t=$(solids4Foam::latestTime "${case_dir}")

    if ! solids4Foam::checkFieldNorms "${approach} D" "${case_dir}/${t}/D" \
        "${REF_D_MAX[${approach}]}" "${REF_D_MEAN[${approach}]}" \
        "${REF_D_REL_TOL}"
    then
        failures=$((failures + 1))
    fi
done

for case_args in "${PRESSURE_DISPLACEMENT_CASES[@]}"; do
    IFS=' ' read -r approach mesh <<< "${case_args}"
    case_name="${approach}-${mesh}"
    case_dir="${REGRESSION_ROOT}/${case_name}"

    if solids4Foam::regressionCaseSkipped "${case_dir}/${ALLRUN_LOGFILE}"; then
        echo "SKIP: ${case_name}"
        continue
    fi

    if ! grep -q "taking the stiffness from the mechanicalConstitutiveLaw" \
        "${case_dir}/${SOLVER_LOGFILE}" 2>/dev/null
    then
        echo "FAIL: ${case_name}: did not take its stiffness from the framework"
        failures=$((failures + 1))
    fi

    if [[ -n "${REF_PD[${case_name}]:-}" ]]; then
        IFS=' ' read -r ref_derror ref_perr \
            <<< "${REF_PD[${case_name}]}"
        for pair in "DError, max:${ref_derror}" "pErr, max:${ref_perr}"
        do
            label="${pair%%:*}"
            ref_value="${pair##*:}"
            value="$(extract_log_value "${case_dir}" "${label}")"
            if [[ -z "${value}" ]]; then
                echo "FAIL: ${case_name}: could not compare ${label} with the reference"
                failures=$((failures + 1))
            elif awk "BEGIN {d = ${value} - ${ref_value}; \
                exit !(${ref_value} > 0 \
                    && d*d <= (${REF_PD_REL_TOL}*${ref_value})^2)}"
            then
                echo "PASS: ${case_name}: ${label} matches the reference"
            else
                echo "FAIL: ${case_name}: ${label} = ${value}, reference ${ref_value}"
                failures=$((failures + 1))
            fi
        done
    fi

    check_less_than \
        "${case_name}" "DError, max" \
        "$(extract_log_value "${case_dir}" "DError, max")" "${PD_DISP_TOL}"
    check_less_than \
        "${case_name}" "pointDError, max" \
        "$(extract_log_value "${case_dir}" "pointDError, max")" \
        "${PD_POINT_DISP_TOL}"
    check_less_than \
        "${case_name}" "sigmaXXErr, max" \
        "$(extract_log_value "${case_dir}" "sigmaXXErr, max")" \
        "${PD_SIGMA_TOL}"
    check_less_than \
        "${case_name}" "sigmaXYErr, max" \
        "$(extract_log_value "${case_dir}" "sigmaXYErr, max")" \
        "${PD_SIGMA_TOL}"
    check_less_than \
        "${case_name}" "sigmaYYErr, max" \
        "$(extract_log_value "${case_dir}" "sigmaYYErr, max")" \
        "${PD_SIGMA_TOL}"
    check_less_than \
        "${case_name}" "pErr, max" \
        "$(extract_log_value "${case_dir}" "pErr, max")" "${PD_P_TOL}"
done

# ------------------------------------------------------------
# Restarts: petscSnesPressure in serial, petscSnes in parallel
# ------------------------------------------------------------
# linearGeometryTotalDisplacement, run for two steps and continued from the
# first with the predictor off, so it restarts from a non-zero displacement
# and, with solvePressure, pressure. The load does not change between the
# steps, so the second step starts from the converged first one: its initial
# residual is small, and one with the pressure or the displacement left at
# zero is not. The mixed formulation does not run in parallel (its Jacobian
# has no processor-patch coupling yet), so the parallel restart is that of
# the displacement formulation. See solids4Foam::checkSnesRestart for what
# is compared
RESTART_WRITE_TIME=1
RESTART_END_TIME=2
RESTART_NORM_TOL=1e-3
# The fields may differ by what the nonlinear solve leaves. This case uses
# the PETSc default snes_rtol (1e-8); RESTART_FIELD_TOL is that of the other
# restart arms, ten times the loosest SNES relative tolerance among them
# (1e-6). A restart that starts from the wrong state differs by O(1e-2)
RESTART_FIELD_TOL=1e-5
# The fields are written with 17 significant digits, which read a double back
# exactly, so the restart starts from the state of the uninterrupted run. The
# scaled mixed system converges the first step to round-off, and from fields
# rounded to fewer digits the restart has ten times the residual
RESTART_WRITE_PRECISION=17
RESTART_ARMS=(
    "petscSnesPressure serial"
    "petscSnes parallel"
)

run_restart_arm() {
    local approach="$1"
    local mode="$2"
    local full="${REGRESSION_ROOT}/${approach}-restartFull-${mode}"
    local rest="${REGRESSION_ROOT}/${approach}-restart-${mode}"
    local dict="${full}/system/controlDict"
    local props="${full}/constant/solidProperties.${approach}"
    local nprocs=""

    # Cleaned first, as run_case does: a copied solver log would stop the
    # solver from being run
    prepare_case "${full}" || return 1
    ( cd "${full}" && ./Allclean > /dev/null 2>&1 ) || true

    solids4Foam::setDictEntry "${dict}" endTime "${RESTART_END_TIME}" \
        && solids4Foam::setDictEntry "${dict}" writeInterval 1 \
        && solids4Foam::setDictEntry "${dict}" writeFormat ascii \
        && solids4Foam::setDictEntry "${dict}" writePrecision \
            "${RESTART_WRITE_PRECISION}" \
        && solids4Foam::setDictEntry "${props}" restart yes \
            solutionAlgorithm \
        && solids4Foam::setDictEntry "${props}" predictor no \
            solutionAlgorithm \
        || return 1

    if [[ "${mode}" == "parallel" ]]; then
        nprocs="${PARALLEL_N_PROCS}"
        ( cd "${full}" && ./Allrun "${approach}" parallel \
            > "${ALLRUN_LOGFILE}" 2>&1 ) || true
    else
        ( cd "${full}" && ./Allrun "${approach}" \
            > "${ALLRUN_LOGFILE}" 2>&1 ) || true
    fi

    if solids4Foam::regressionCaseSkipped "${full}/${ALLRUN_LOGFILE}"; then
        return 0
    fi

    if ! grep -q "^End" "${full}/${SOLVER_LOGFILE}" 2>/dev/null; then
        echo "FAIL: ${approach} restart ${mode}: the uninterrupted run" \
            "failed"
        return 1
    fi

    solids4Foam::restartCase "${full}" "${rest}" "${RESTART_WRITE_TIME}" \
        ${nprocs}
}

for arm in "${RESTART_ARMS[@]}"; do
    IFS=' ' read -r approach mode <<< "${arm}"
    full="${REGRESSION_ROOT}/${approach}-restartFull-${mode}"
    rest="${REGRESSION_ROOT}/${approach}-restart-${mode}"
    fields=(D)
    if [[ "${approach}" == "petscSnesPressure" ]]; then
        fields=(D p)
    fi

    if [ "$CHECK_ONLY" = false ] && ! run_restart_arm "${approach}" "${mode}"
    then
        failures=$((failures + 1))
        continue
    fi

    if solids4Foam::regressionCaseSkipped "${full}/${ALLRUN_LOGFILE}"; then
        echo "SKIP: ${approach} restart ${mode}"
        continue
    fi

    nfailed=0
    solids4Foam::checkSnesRestart "${approach} restart ${mode}" \
        "${full}" "${rest}" "${RESTART_WRITE_TIME}" "${RESTART_END_TIME}" \
        "${RESTART_END_TIME}" "${RESTART_NORM_TOL}" "${RESTART_FIELD_TOL}" \
        "${fields[@]}" || nfailed=$?
    failures=$((failures + nfailed))
done

# ------------------------------------------------------------
# Parallel high-order alpha-stabilisation Jacobian
# ------------------------------------------------------------
# The analytical alpha-stabilisation Jacobian has terms on processor faces
# that a serial run never assembles, so it is compared here, on the
# decomposed parallel cases, with a finite-difference derivative of the
# residual
for approach in \
    highOrder-movingLeastSquares-parallel \
    highOrder-kExactLeastSquares-parallel \
    highOrder-pointLeastSquares-parallel
do
    case_dir="${REGRESSION_ROOT}/${approach}"

    if solids4Foam::regressionCaseSkipped "${case_dir}/${ALLRUN_LOGFILE}"; then
        echo "SKIP: ${approach}: alpha-stabilisation Jacobian"
        continue
    fi

    jacobian_log="${case_dir}/log.Test-alphaStabJacobian"

    if [ "$CHECK_ONLY" = false ]; then
        app_status=0
        solids4Foam::requireTestApp Test-alphaStabJacobian || app_status=$?

        if (( app_status == 2 )); then
            failures=$((failures + 1))
            continue
        elif (( app_status != 0 )); then
            continue
        fi
    elif [[ ! -f "${jacobian_log}" ]]; then
        echo "SKIP: ${approach}: alpha-stabilisation Jacobian (no log)"
        continue
    fi

    # With --check-only the log of an earlier run is inspected as it is
    if [ "$CHECK_ONLY" = false ]; then
        ( cd "${case_dir}" \
            && solids4Foam::runParallel -o Test-alphaStabJacobian \
            > /dev/null ) || true
    fi

    if grep -q "Overall result: PASSED" "${jacobian_log}" 2>/dev/null; then
        echo "PASS: ${approach}: alpha-stabilisation Jacobian matches the" \
            "finite-difference derivative"
    else
        echo "FAIL: ${approach}: alpha-stabilisation Jacobian"
        grep -E "maximum relative error|result" "${jacobian_log}" \
            2>/dev/null || true
        failures=$((failures + 1))
    fi
done

if [ "$CHECK_ONLY" = false ]; then
    for case_dir in "${REGRESSION_ROOT}"/*; do
        if [[ -d "${case_dir}" ]]; then
            ( cd "${case_dir}" && ./Allclean > /dev/null 2>&1 ) || true
        fi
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
