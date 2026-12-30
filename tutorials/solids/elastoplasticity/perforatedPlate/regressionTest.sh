#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
SOLIDS4FOAM_SCRIPTS="${SCRIPT_DIR}/../../../../applications/scripts/solids4FoamScripts.sh"

# For solids4Foam::foamFlavour, which picks the reference for this fork
source "${SOLIDS4FOAM_SCRIPTS}"

# GNU sed, for the in-place edits below
solids4Foam::requireGnuSed

# This is the regression case whose material is history dependent AND which
# runs the mechanicalConstitutiveLaw framework end to end in a solver, so it is
# where a plastic history error would show up in a real solve rather than in a
# unit check
# ============================================================
# Elastoplastic perforated plate regression test
# Checks strain, stress, and plastic yielding
# ============================================================

# Reference ranges (order-of-magnitude + robustness)
EPSILON_MIN=4.5e-3
EPSILON_MAX=6.0e-3

SIGMA_MIN=1.5e8
SIGMA_MAX=2.2e8

# Yielding integration points. The removed legacy law counted 28-32 here, and
# the framework counts more, as it should: the legacy law reduced over its
# cell field only, where the framework law reports per state and the manager
# gathers the boundary states too. So the same material yielding in the same
# places is 30 cell-centred points and 41 integration points once the boundary
# faces are included, and the legacy band does not apply
YIELD_MIN=38
YIELD_MAX=44

# The final extrema with the leastSquaresS4f gradient on every fork, from the
# tutorial log, per fork. The log gives six figures, so a round-off
# difference on another machine can move the last one; the tolerance, 1e-5
# relative, is a few units in that digit. A plastic history error would show
# here as a difference the unit checks cannot see. OpenFOAM.com and
# OpenFOAM.org gave 0.00547495 and 1.87848e+08 until solidSymmetry took its
# non-orthogonal correction from Cf - Cn (#748): before, the correction was
# zero on these forks, and with it they now agree with foam-extend
case "$(solids4Foam::foamFlavour)" in
    com)
        REF_EPS=0.00547921
        REF_SIG=1.87903e+08
        ;;
    org)
        REF_EPS=0.00547921
        REF_SIG=1.87903e+08
        ;;
    foamextend)
        REF_EPS=0.00547921
        REF_SIG=1.87903e+08
        ;;
esac
REF_REL_TOL=1e-5

# Log files
SOLVER_LOGFILE="log.solids4Foam"
ALLRUN_LOGFILE="log.Allrun"

# The GitHub runners have two cores, and Open MPI will not start more ranks
# than there are slots, so the parallel restarts use two, as the other parallel
# regression tests do. Any number other than one exercises the mapping
PARALLEL_N_PROCS=2

echo "============================================================"
echo "Elastoplastic perforated plate regression test"
echo "Max epsilonEq           in [${EPSILON_MIN}, ${EPSILON_MAX}]"
echo "Max sigmaEq (von Mises) in [${SIGMA_MIN}, ${SIGMA_MAX}]"
echo "Yielding points         in [${YIELD_MIN}, ${YIELD_MAX}]"
echo "epsilonEq and sigmaEq match the reference to ${REF_REL_TOL}"
echo "============================================================"
echo

# A copy of the case in regressionTests/<name>, main unless named
prepare_case() {
    CASE_DIR="${REGRESSION_ROOT}/${1:-main}"

    rm -rf "${CASE_DIR}"
    mkdir -p "${CASE_DIR}"

    for item in "${SCRIPT_DIR}"/*; do
        base_item=$(basename "${item}")
        if [[ "${base_item}" == "regressionTests" ]]; then
            continue
        fi
        cp -a "${item}" "${CASE_DIR}/"
    done

    # restart yes makes the solid model write the kinematic history - the
    # displacement gradient at old time, among others - which a constitutive
    # history is measured against. This law happens not to need it, being
    # written in total strain, but an incremental one does, and a restart arm
    # that does not ask for it is testing a half restart. The main arm asks
    # too, so that the restarts below are compared with a run set up the same.
    # constant/solidProperties links to one of the solidProperties.<approach>
    # files, which ./Allrun <approach> selects, so each of those files is
    # edited, and the link is kept; the petscSnes arm is then set up as the
    # main arm is
    local file
    for file in "${CASE_DIR}"/constant/solidProperties*; do
        if [[ -L "${file}" ]]; then
            continue
        fi

        "${SOLIDS4FOAM_SED}" -i.bak \
            's/^    predictor yes;/    restart yes;\n    predictor yes;/' \
            "${file}"
        rm -f "${file}.bak"

        if ! grep -q 'restart yes' "${file}"; then
            echo "FAIL: could not set restart in ${file##*/}"
            exit 1
        fi
    done

    if ! grep -q 'restart yes' "${CASE_DIR}/constant/solidProperties"; then
        echo "FAIL: could not set restart in solidProperties"
        exit 1
    fi
}

# ------------------------------------------------------------
# Extract helpers
# ------------------------------------------------------------

extract_max_epsilon() {
    grep "Max epsilonEq" "${CASE_DIR}/${SOLVER_LOGFILE}" \
        | awk '{print $NF}' \
        | tail -n 1
}

extract_max_sigma() {
    grep "Max sigmaEq (von Mises stress)" "${CASE_DIR}/${SOLVER_LOGFILE}" \
        | awk '{print $NF}' \
        | tail -n 1
}

extract_yielding_points() {
    # Integration points rather than cells, which is the honest description for
    # a law that may be evaluated on faces or points
    # sed reads all its input: "head -n 1" would close the pipe early, and
    # the resulting SIGPIPE in tail fails the script under pipefail
    grep "Number of yielding integration points" \
        "${CASE_DIR}/${SOLVER_LOGFILE}" \
        | tail -n 101 \
        | sed -n '1{s|.*= *||; s|/.*||; p;}'
}

# Exercise the mechanicalConstitutiveLawManager on this case. It is the only
# tutorial in the regression set whose material is history dependent, so it is
# the only one where a tangent query has any history to disturb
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
            > "log.Test-mechanicalConstitutiveLaw" 2>&1 )
    then
        local n_passed
        n_passed=$(grep -c 'PASS:' \
            "${CASE_DIR}/log.Test-mechanicalConstitutiveLaw" || true)

        if (( n_passed == 0 )); then
            echo "FAIL: mechanicalConstitutiveLaw checks reported no checks"
            return 1
        fi

        echo "PASS: mechanicalConstitutiveLaw checks (${n_passed} checks)"
        return 0
    fi

    echo "FAIL: mechanicalConstitutiveLaw checks"
    grep 'FAIL:' "${CASE_DIR}/log.Test-mechanicalConstitutiveLaw" || true
    return 1
}

# ------------------------------------------------------------
# Run and check the case
# ------------------------------------------------------------

failures=0
result_eps=""
result_sig=""

run_case() {
    prepare_case

    ( cd "${CASE_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
    ( cd "${CASE_DIR}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 )

    if grep -q "Selecting mechanical constitutive law" \
        "${CASE_DIR}/${SOLVER_LOGFILE}"
    then
        echo "PASS: took its material from the framework"
    else
        echo "FAIL: constructed no mechanical constitutive law"
        failures=$((failures + 1))
    fi

    epsilon=$(extract_max_epsilon)
    sigma=$(extract_max_sigma)
    yielding_points=$(extract_yielding_points)

    if [[ -z "${epsilon}" || -z "${sigma}" || -z "${yielding_points}" ]]; then
        echo "FAIL: could not extract one or more quantities"
        failures=$((failures + 1))
        return 0
    fi

    result_eps="${epsilon}"
    result_sig="${sigma}"

    if awk "BEGIN {exit !(${epsilon} >= ${EPSILON_MIN} && ${epsilon} <= ${EPSILON_MAX})}"
    then
        printf "PASS: Max epsilonEq = %.6g\n" "${epsilon}"
    else
        printf "FAIL: Max epsilonEq = %.6g\n" "${epsilon}"
        failures=$((failures + 1))
    fi

    if awk "BEGIN {exit !(${sigma} >= ${SIGMA_MIN} && ${sigma} <= ${SIGMA_MAX})}"
    then
        printf "PASS: Max sigmaEq = %.6g\n" "${sigma}"
    else
        printf "FAIL: Max sigmaEq = %.6g\n" "${sigma}"
        failures=$((failures + 1))
    fi

    if (( yielding_points >= YIELD_MIN && yielding_points <= YIELD_MAX )); then
        printf "PASS: yielding = %d\n" "${yielding_points}"
    else
        printf "FAIL: yielding = %d\n" "${yielding_points}"
        failures=$((failures + 1))
    fi

    if ! run_constitutive_test; then
        failures=$((failures + 1))
    fi

    ( cd "${CASE_DIR}" && ./Allclean > /dev/null 2>&1 ) || true
}

run_case

# The framework must reproduce the legacy result
if [[ -n "${result_eps}" ]]; then
    for q in eps sig; do
        if [[ "${q}" == "eps" ]]; then
            a="${REF_EPS}"; b="${result_eps}"; n="epsilonEq"
        else
            a="${REF_SIG}"; b="${result_sig}"; n="sigmaEq"
        fi

        if awk "BEGIN {exit !(($a - $b)^2 <= (${REF_REL_TOL}*$a)^2)}"; then
            printf "PASS: %s matches the reference (%.8g vs %.8g)\n" \
                "$n" "$b" "$a"
        else
            printf "FAIL: %s differs from the reference (%.8g vs %.8g)\n" \
                "$n" "$b" "$a"
            failures=$((failures + 1))
        fi
    done
else
    echo "FAIL: the main arm produced no result to compare with the reference"
    failures=$((failures + 1))
fi

# ------------------------------------------------------------
# PETSc SNES
# ------------------------------------------------------------
# The same case solved by Newton-Krylov (./Allrun petscSnes): the residual,
# including the plastic return mapping, is evaluated matrix-free and the compact
# approximate Jacobian only preconditions it. The answer must be the segregated
# one, to the same reference tolerance, and the solve must be Newton-like: the
# limits below sit above the measured counts (at most 4 Newton iterations in a
# time step, about 14 Krylov iterations per Newton iteration) and far below
# those of a run without -snes_mf_operator, which converges only linearly
PETSC_SNES_MAX_NEWTON=6
PETSC_SNES_MAX_KRYLOV_PER_NEWTON=25

run_petsc_snes_test() {
    prepare_case "petscSnes"

    local log="${CASE_DIR}/${SOLVER_LOGFILE}"
    local arm_failures=0
    local status=0
    ( cd "${CASE_DIR}" && ./Allrun petscSnes > "${ALLRUN_LOGFILE}" 2>&1 ) \
        || status=$?

    # Allrun decides whether PETSc is installed, and says so when it skips
    if solids4Foam::regressionCaseSkipped "${CASE_DIR}/${ALLRUN_LOGFILE}"
    then
        echo "SKIP: petscSnes (PETSc is not installed)"
        return 0
    fi

    # PETSC_DIR is set, but solids4foam was built without PETSc: a skip in a
    # local build, and a failure in CI, whose images all have PETSc
    if grep -qs "To use PETSc with solids4foam" "${log}"; then
        if [[ "${CI:-}" == "true" || "${GITHUB_ACTIONS:-}" == "true" ]]
        then
            echo "FAIL: petscSnes: solids4foam was built without PETSc"
            return 1
        fi

        echo "SKIP: petscSnes (solids4foam was built without PETSc)"
        return 0
    fi

    if (( status != 0 )); then
        echo "FAIL: petscSnes: the run did not finish"
        grep -m1 "FOAM FATAL" -A4 "${log}" || true
        return 1
    fi

    if grep -q "using PETSc SNES" "${log}"; then
        echo "PASS: petscSnes: solved with PETSc SNES"
    else
        echo "FAIL: petscSnes: did not use PETSc SNES"
        return 1
    fi

    if grep -q "Nonlinear solve did not converge" "${log}"; then
        echo "FAIL: petscSnes: a Newton solve did not converge"
        arm_failures=$((arm_failures + 1))
    fi

    # Newton iterations: the largest in a time step, and their total, from
    # "Nonlinear solve converged due to <reason> iterations <n>"; Krylov
    # iterations from "Linear solve converged due to <reason> iterations <n>"
    # and "Linear solve did not converge due to <reason> iterations <n>", as
    # an unconverged Krylov solve costs its iterations too. The inexact Newton
    # step tolerates one only if Newton still converges, but none is expected
    # here, so one is a failure
    local stats nSolves maxNewton totNewton totKrylov nKrylovFailed
    stats=$(awk '
        /Nonlinear solve converged/ {
            n = $NF + 0; s++; t += n; if (n > m) m = n
        }
        /Linear solve converged/ { k += $NF }
        /Linear solve did not converge/ { k += $NF; f++ }
        END { printf "%d %d %d %d %d\n", s, m, t, k, f }
    ' "${log}")
    # The script splits on newlines and tabs only (IFS above), so set it here
    IFS=' ' read -r nSolves maxNewton totNewton totKrylov nKrylovFailed \
        <<< "${stats}"

    if (( nKrylovFailed > 0 )); then
        echo "FAIL: petscSnes: ${nKrylovFailed} Krylov solves did not converge"
        arm_failures=$((arm_failures + 1))
    fi

    if [[ -z "${totKrylov}" ]] || (( nSolves == 0 || totNewton == 0 )); then
        echo "FAIL: petscSnes: no Newton iterations in the log"
        return 1
    fi

    if (( maxNewton <= PETSC_SNES_MAX_NEWTON )); then
        echo "PASS: petscSnes: at most ${maxNewton} Newton iterations in a" \
            "time step (${totNewton} in ${nSolves} steps)"
    else
        echo "FAIL: petscSnes: ${maxNewton} Newton iterations in a time step" \
            "(limit ${PETSC_SNES_MAX_NEWTON})"
        arm_failures=$((arm_failures + 1))
    fi

    if awk "BEGIN {exit !(${totKrylov} <= \
        ${PETSC_SNES_MAX_KRYLOV_PER_NEWTON}*${totNewton})}"
    then
        printf "PASS: petscSnes: %.1f Krylov iterations per Newton iteration\n" \
            "$(awk "BEGIN {print ${totKrylov}/${totNewton}}")"
    else
        printf "FAIL: petscSnes: %.1f Krylov iterations per Newton iteration" \
            "$(awk "BEGIN {print ${totKrylov}/${totNewton}}")"
        echo " (limit ${PETSC_SNES_MAX_KRYLOV_PER_NEWTON})"
        arm_failures=$((arm_failures + 1))
    fi

    local eps sig yielding
    eps=$(extract_max_epsilon)
    sig=$(extract_max_sigma)
    yielding=$(extract_yielding_points)

    if [[ -z "${eps}" || -z "${sig}" || -z "${yielding}" ]]; then
        echo "FAIL: petscSnes: could not extract one or more quantities"
        return 1
    fi

    if (( yielding >= YIELD_MIN && yielding <= YIELD_MAX )); then
        printf "PASS: petscSnes: yielding = %d\n" "${yielding}"
    else
        printf "FAIL: petscSnes: yielding = %d\n" "${yielding}"
        arm_failures=$((arm_failures + 1))
    fi

    local q a b n
    for q in eps sig; do
        if [[ "${q}" == "eps" ]]; then
            a="${REF_EPS}"; b="${eps}"; n="epsilonEq"
        else
            a="${REF_SIG}"; b="${sig}"; n="sigmaEq"
        fi

        if awk "BEGIN {exit !(($a - $b)^2 <= (${REF_REL_TOL}*$a)^2)}"; then
            printf "PASS: petscSnes: %s matches the reference (%.8g vs %.8g)\n" \
                "$n" "$b" "$a"
        else
            printf "FAIL: petscSnes: %s differs from the reference (%.8g vs %.8g)\n" \
                "$n" "$b" "$a"
            arm_failures=$((arm_failures + 1))
        fi
    done

    ( cd "${CASE_DIR}" && ./Allclean > /dev/null 2>&1 ) || true

    (( arm_failures == 0 ))
}

if ! run_petsc_snes_test; then
    failures=$((failures + 1))
fi

# ------------------------------------------------------------
# Restart
# ------------------------------------------------------------
# Three things are checked here, and the second is the one that gives the
# first its meaning.
#
#   1. A run stopped and continued reaches the same answer as one that ran
#      straight through. Without the state IO this case is wrong by 2e-2 in
#      max epsilonEq, and wrong *quietly*: it runs to completion and prints a
#      plausible number. That is the failure being guarded against.
#
#   2. Deleting one state file makes the continuation stop with an error. A
#      restart that cannot find the history it needs must refuse, because
#      falling back to the cold start defaults is exactly the silent wrongness
#      of point 1 wearing a different hat.
#
#   3. The state is actually written. A test of reading proves nothing if
#      nothing was written and both arms are reading the same absence.
#
# The material must have yielded before the restart point or none of this is
# being tested: restarting an elastic case is exact even with no state IO at
# all, since the history being restored is zero either way. t = 10 is chosen
# for that reason, and check 3 asserts the yielding rather than assuming it
prepare_written_traction_series_for_restart() {
    local time_dir="$1"
    local field_file

    # The shared input uses the regex "fileName|file" because OpenFOAM.com
    # expects fileName and foam-extend expects file. foam-extend writes the
    # matched entry back as fileName, which it then cannot read on restart.
    if [[ "${WM_PROJECT:-}" == "foam" ]]; then
        for field_file in "${time_dir}"/D*; do
            [[ -f "${field_file}" ]] || continue
            if grep -q 'fileName' "${field_file}"; then
                "${SOLIDS4FOAM_SED}" -i.bak 's/fileName/file/' "${field_file}"
                rm -f "${field_file}.bak"
            fi
        done
    fi
}

run_restart_test() {
    local base="${REGRESSION_ROOT}/restart"

    prepare_case "restart"
    CASE_DIR="${base}"

    "${SOLIDS4FOAM_SED}" -i.bak 's/^writePrecision  6;/writePrecision  14;/' \
        "${CASE_DIR}/system/controlDict"
    "${SOLIDS4FOAM_SED}" -i.bak 's/^endTime         20;/endTime         10;/' \
        "${CASE_DIR}/system/controlDict"
    rm -f "${CASE_DIR}/system/controlDict.bak"

    ( cd "${CASE_DIR}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 )
    prepare_written_traction_series_for_restart "${CASE_DIR}/10"

    # 3. the state must be on disk, and the material must have yielded
    local state_file
    state_file=$(ls "${CASE_DIR}"/10/*IntegrationPointTopology_epsilonPEq 2>/dev/null | head -n 1)

    if [[ -z "${state_file}" ]]; then
        echo "FAIL: restart: no constitutive state was written at t = 10"
        return 1
    fi
    echo "PASS: restart: constitutive state written"

    if awk 'NR > 20 && $1 + 0 > 1e-12 {found = 1} END {exit !found}' \
        "${state_file}"
    then
        echo "PASS: restart: material has yielded before the restart point"
    else
        echo "FAIL: restart: no plastic history at t = 10, so this test is"
        echo "      vacuous - an elastic restart is exact without any state IO"
        return 1
    fi

    # 2. the negative control: without the history, refuse
    local guard_dir="${REGRESSION_ROOT}/restartMissing"
    rm -rf "${guard_dir}"
    cp -a "${CASE_DIR}" "${guard_dir}"
    rm -f "${guard_dir}"/10/*IntegrationPointTopology_epsilonP
    "${SOLIDS4FOAM_SED}" -i.bak \
        's/^startFrom       startTime;/startFrom       latestTime;/; s/^endTime         10;/endTime         20;/' \
        "${guard_dir}/system/controlDict"
    rm -f "${guard_dir}/system/controlDict.bak"

    if ( cd "${guard_dir}" && solids4Foam > log.solids4Foam 2>&1 ); then
        echo "FAIL: restart: continued without its history instead of refusing"
        return 1
    fi

    if grep -q "is not there" "${guard_dir}/log.solids4Foam"; then
        echo "PASS: restart: refuses when the history is missing"
    else
        echo "FAIL: restart: stopped, but not for the missing state"
        return 1
    fi

    # 2b. the negative control for the time state (#740): without
    # 10/uniform/time the time index would restart from zero and the run
    # would continue as a new one, so solids4Foam must refuse. The check only
    # applies to a time that holds old-time fields of a restart (*_0)
    if ! ls "${CASE_DIR}"/10/*_0 > /dev/null 2>&1; then
        echo "FAIL: restart: no old-time fields at t = 10, so the time-state"
        echo "      check would not apply and its test would be vacuous"
        return 1
    fi

    local no_time_dir="${REGRESSION_ROOT}/restartNoTimeState"
    rm -rf "${no_time_dir}"
    cp -a "${CASE_DIR}" "${no_time_dir}"
    rm -f "${no_time_dir}/10/uniform/time"
    "${SOLIDS4FOAM_SED}" -i.bak \
        's/^startFrom       startTime;/startFrom       latestTime;/; s/^endTime         10;/endTime         20;/' \
        "${no_time_dir}/system/controlDict"
    rm -f "${no_time_dir}/system/controlDict.bak"

    if ( cd "${no_time_dir}" && solids4Foam > log.solids4Foam 2>&1 ); then
        echo "FAIL: restart: continued without its time state instead of"
        echo "      refusing"
        return 1
    fi

    if grep -q "uniform/time is missing" "${no_time_dir}/log.solids4Foam"; then
        echo "PASS: restart: refuses when the time state is missing"
    else
        echo "FAIL: restart: stopped, but not for the missing time state"
        return 1
    fi

    # 1. the restart itself
    "${SOLIDS4FOAM_SED}" -i.bak \
        's/^startFrom       startTime;/startFrom       latestTime;/; s/^endTime         10;/endTime         20;/' \
        "${CASE_DIR}/system/controlDict"
    rm -f "${CASE_DIR}/system/controlDict.bak"

    mv "${CASE_DIR}/${SOLVER_LOGFILE}" "${CASE_DIR}/log.solids4Foam.firstLeg"

    if ! ( cd "${CASE_DIR}" && solids4Foam > "${SOLVER_LOGFILE}" 2>&1 ); then
        echo "FAIL: restart: the continued run did not finish"
        return 1
    fi

    local eps sig
    eps=$(extract_max_epsilon)
    sig=$(extract_max_sigma)

    if [[ -z "${eps}" || -z "${sig}" || -z "${result_eps}" ]]; then
        echo "SKIP: restart: needs the main arm to have run"
        return 0
    fi

    # The tolerance sits between the two things it has to tell apart: a
    # correct restart, which lands within 1e-8 here, and one that lost its
    # history, which is wrong by 2e-2. The remaining 1e-8 is not this
    # framework's: the removed legacy model restarted to the same 1e-8 here,
    # because the solver stops on a residual measured relative to its first
    # one and a restarted step does not start from the same guess
    local a b
    a="${result_eps}"; b="${eps}"

    if awk "BEGIN {exit !(($a - $b)^2 <= (1e-6*$a)^2)}"; then
        printf "PASS: restart reproduces the uninterrupted run (%.8g vs %.8g)\n" \
            "$a" "$b"
    else
        printf "FAIL: restart differs from the uninterrupted run (%.8g vs %.8g)\n" \
            "$a" "$b"
        return 1
    fi

    return 0
}

if ! run_restart_test; then
    failures=$((failures + 1))
fi

# ------------------------------------------------------------
# Restart on a different decomposition
# ------------------------------------------------------------
# decomposePar does not copy the constitutive state into the processor
# directories - it has no idea what these files are, and there is no hook by
# which a library can teach it. So a decomposed run goes back to the
# undecomposed case for the state and distributes it itself, using the
# cellProcAddressing that decomposePar already writes.
#
# This runs serially to t = 10, decomposes onto two processors, and continues
# there. The answer has to be the uninterrupted serial one, because a change of
# decomposition is not supposed to be a change of problem
run_parallel_restart_test() {
    if ! command -v mpirun > /dev/null 2>&1; then
        echo "SKIP: parallel restart (no mpirun)"
        return 0
    fi

    local d="${REGRESSION_ROOT}/parallel"

    prepare_case "parallel"
    CASE_DIR="${d}"

    "${SOLIDS4FOAM_SED}" -i.bak 's/^writePrecision  6;/writePrecision  14;/; s/^endTime         20;/endTime         10;/' \
        "${d}/system/controlDict"
    rm -f "${d}/system/controlDict.bak"

    ( cd "${d}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 )
    prepare_written_traction_series_for_restart "${d}/10"

    cat > "${d}/system/decomposeParDict" << EOD
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains ${PARALLEL_N_PROCS};
method scotch;
EOD

    "${SOLIDS4FOAM_SED}" -i.bak \
        's/^startFrom       startTime;/startFrom       latestTime;/; s/^endTime         10;/endTime         20;/' \
        "${d}/system/controlDict"
    rm -f "${d}/system/controlDict.bak"

    # Not a skip: mpirun was found above, so decomposePar is installed too and
    # failing here is a real fault - a malformed dictionary, a compatibility
    # regression, or the case not being set up as this test assumes
    local decompose_args=(-time 10)
    if [[ "${WM_PROJECT:-}" == "foam" ]]; then
        decompose_args=()
    fi

    if ! ( cd "${d}" \
        && decomposePar ${decompose_args[@]+"${decompose_args[@]}"} \
            > log.decomposePar 2>&1 )
    then
        echo "FAIL: parallel restart (decomposePar failed)"
        echo "      (see ${d}/log.decomposePar)"
        return 1
    fi

    # The premise of the whole test: decomposePar leaves the state behind. If
    # some future version starts copying it, this test would quietly become a
    # test of something else
    if ls "${d}"/processor0/10/*IntegrationPointTopology_epsilonP > /dev/null 2>&1; then
        echo "FAIL: parallel restart: decomposePar copied the state, so this"
        echo "      test is no longer exercising the mapping it was written for"
        return 1
    fi
    echo "PASS: parallel restart: state is not in the processor directories"

    # The time state missing from the processor directories, as after
    # decomposing a time region by region (decomposePar -region does not copy
    # <time>/uniform), must stop the parallel run (#740). On OpenFOAM the
    # master reads the time state for every processor, so it is removed from
    # all of them
    local no_time_par="${REGRESSION_ROOT}/parallelNoTimeState"
    rm -rf "${no_time_par}"
    cp -a "${d}" "${no_time_par}"
    rm -rf "${no_time_par}"/processor*/10/uniform

    if ( cd "${no_time_par}" \
        && mpirun -np "${PARALLEL_N_PROCS}" solids4Foam -parallel \
            > log.par 2>&1 )
    then
        echo "FAIL: parallel restart: continued without the time state"
        echo "      instead of refusing"
        return 1
    fi

    if grep -q "uniform/time is missing" "${no_time_par}/log.par"; then
        echo "PASS: parallel restart: refuses when the processor directories"
        echo "      lack the time state"
    else
        echo "FAIL: parallel restart: stopped, but not for the missing time"
        echo "      state"
        return 1
    fi

    if ! ( cd "${d}" && mpirun -np "${PARALLEL_N_PROCS}" solids4Foam -parallel > log.par 2>&1 ); then
        echo "FAIL: parallel restart did not run"
        grep -m2 "FOAM FATAL" -A3 "${d}/log.par" || true
        return 1
    fi

    if grep -q "Mapped .* from the undecomposed case" "${d}/log.par"; then
        echo "PASS: parallel restart mapped the state from the serial case"
    else
        echo "FAIL: parallel restart ran without mapping any state"
        return 1
    fi

    local eps
    eps=$(grep "Max epsilonEq" "${d}/log.par" | awk '{print $NF}' | tail -n 1)

    if [[ -z "${eps}" || -z "${result_eps}" ]]; then
        echo "SKIP: parallel restart needs the main arm to have run"
        return 0
    fi

    local a="${result_eps}"

    if awk "BEGIN {exit !(($a - $eps)^2 <= (1e-6*$a)^2)}"; then
        printf "PASS: restart on %s processors matches the serial run (%.8g vs %.8g)\n" \
            "${PARALLEL_N_PROCS}" "$a" "$eps"
    else
        printf "FAIL: restart on %s processors differs (%.8g vs %.8g)\n" \
            "${PARALLEL_N_PROCS}" "$a" "$eps"
        return 1
    fi

    return 0
}

if ! run_parallel_restart_test; then
    failures=$((failures + 1))
fi

# ------------------------------------------------------------
# Restart with the high-order face quadrature
# ------------------------------------------------------------
# The high-order discretisation keeps the plastic history at the face
# quadrature points, in a topology that is created at the first stress
# evaluation, after the time has been advanced. A restart must still read that
# history from the time it started at. The case is the PETSc SNES one with the
# high-order residual, in steps of 1 s: one run goes straight to t = 10, the
# other stops at t = 8, after the plate has yielded, and continues to t = 10,
# yielding further. The two displacements must agree to the solver tolerance
HIGH_ORDER_RESTART_REL_TOL=1e-6

setup_high_order_restart_case() {
    local d="$1"
    local end_time="$2"

    ln -nsf solidProperties.highOrder "${d}/constant/solidProperties"
    ln -nsf fvSolution.petscSnes "${d}/system/fvSolution"

    # The PETSc SNES coefficients, with the high-order residual
    "${SOLIDS4FOAM_SED}" \
        's|^    solutionAlgorithm PETScSNES;|&\
\
    highOrderCoeffs\
    {\
        highOrderJacobian false;\
        highOrderResidual true;\
\
        displacement\
        {\
            type movingLeastSquares;\
            polynomialOrder 2;\
            faceStencilExtraCells 10;\
            weightFunctionCoeffs\
            {\
                type radiallySymmetricExponential;\
                k 6;\
            }\
            calcConditionNumber false;\
        }\
    }\
\
    stabilisation\
    {\
        momentum\
        {\
            type        alpha;\
            scaleFactor 0.1;\
        }\
    }|' \
        "${d}/constant/solidProperties.petscSnes" \
        > "${d}/constant/solidProperties.highOrder" || return 1

    if ! grep -q "highOrderResidual true" \
        "${d}/constant/solidProperties.highOrder" \
        || ! grep -q "restart yes" "${d}/constant/solidProperties.highOrder"
    then
        echo "FAIL: high-order restart: could not set up solidProperties"
        return 1
    fi

    "${SOLIDS4FOAM_SED}" -i \
        -e 's/^deltaT .*/deltaT          1;/' \
        -e 's/^writeInterval .*/writeInterval   1;/' \
        -e "s/^endTime .*/endTime         ${end_time};/" \
        -e 's/^writePrecision .*/writePrecision  14;/' \
        "${d}/system/controlDict" || return 1

    if ! grep -q "^endTime         ${end_time};" "${d}/system/controlDict"
    then
        echo "FAIL: high-order restart: could not set the end time"
        return 1
    fi

    (
        cd "${d}" || exit 1
        solids4Foam::convertCaseFormat . > log.convert 2>&1
        blockMesh > log.blockMesh 2>&1
    ) || { echo "FAIL: high-order restart: blockMesh failed in ${d##*/}"; \
        return 1; }
}

run_high_order_restart_test() {
    # The high-order face quadrature does not exist on foam-extend, and is
    # solved with PETSc
    if [[ "$(solids4Foam::foamFlavour)" == foamextend ]]; then
        echo "SKIP: high-order restart (no high order on foam-extend)"
        return 0
    elif [[ -z "${PETSC_DIR:-}" ]]; then
        echo "SKIP: high-order restart (PETSc is not installed)"
        return 0
    fi

    local cont="${REGRESSION_ROOT}/highOrderContinuous"
    local rest="${REGRESSION_ROOT}/highOrderRestarted"

    prepare_case "highOrderContinuous"
    prepare_case "highOrderRestarted"
    CASE_DIR="${REGRESSION_ROOT}/main"

    setup_high_order_restart_case "${cont}" 10 || return 1
    setup_high_order_restart_case "${rest}" 8 || return 1

    ( cd "${cont}" && solids4Foam > "${SOLVER_LOGFILE}" 2>&1 ) || true

    if grep -qs "To use PETSc with solids4foam" "${cont}/${SOLVER_LOGFILE}"
    then
        if [[ "${CI:-}" == "true" || "${GITHUB_ACTIONS:-}" == "true" ]]
        then
            echo "FAIL: high-order restart: solids4foam was built without PETSc"
            return 1
        fi

        echo "SKIP: high-order restart (solids4foam was built without PETSc)"
        return 0
    fi

    if ! grep -q "^End" "${cont}/${SOLVER_LOGFILE}"; then
        echo "FAIL: high-order restart: the uninterrupted run did not finish"
        grep -m1 "FOAM FATAL" -A4 "${cont}/${SOLVER_LOGFILE}" || true
        return 1
    fi

    if ! grep -q "Selecting least-squares reconstruction scheme" \
        "${cont}/${SOLVER_LOGFILE}"
    then
        echo "FAIL: high-order restart: the run did not use the high-order" \
            "residual"
        return 1
    fi

    if ! ( cd "${rest}" && solids4Foam > log.solids4Foam.firstLeg 2>&1 )
    then
        echo "FAIL: high-order restart: the first leg did not finish"
        grep -m1 "FOAM FATAL" -A4 "${rest}/log.solids4Foam.firstLeg" || true
        return 1
    fi

    prepare_written_traction_series_for_restart "${rest}/8"

    # The face quadrature history must be on disk, and plastic, or the
    # restart below would be exact without it. Only the entries of the list
    # are looked at, not its size
    local state_file
    state_file=$(ls "${rest}"/8/*_compactFace_epsilonPEq 2>/dev/null \
        | head -n 1) || state_file=""

    if [[ -z "${state_file}" ]]; then
        echo "FAIL: high-order restart: no face quadrature state at t = 8"
        return 1
    fi

    if awk '
        /^\($/ { inList = 1; next }
        /^\)$/ { inList = 0 }
        inList && $1 + 0 > 1e-12 { found = 1 }
        END { exit !found }' "${state_file}"
    then
        echo "PASS: high-order restart: the face quadrature points have" \
            "yielded by t = 8"
    else
        echo "FAIL: high-order restart: no plastic history at the face" \
            "quadrature points at t = 8"
        return 1
    fi

    "${SOLIDS4FOAM_SED}" -i \
        -e 's/^startFrom .*/startFrom       latestTime;/' \
        -e 's/^endTime .*/endTime         10;/' \
        "${rest}/system/controlDict"

    if ! ( cd "${rest}" && solids4Foam > "${SOLVER_LOGFILE}" 2>&1 ); then
        echo "FAIL: high-order restart: the restart did not finish"
        grep -m1 "FOAM FATAL" -A4 "${rest}/${SOLVER_LOGFILE}" || true
        return 1
    fi

    solids4Foam::compareFieldFiles "high-order restart: D at t = 10" \
        "${cont}/10/D" "${rest}/10/D" "${HIGH_ORDER_RESTART_REL_TOL}"
}

if ! run_high_order_restart_test; then
    failures=$((failures + 1))
fi

# ------------------------------------------------------------
# Restart after reconstructPar
# ------------------------------------------------------------
# The other direction, and the commoner workflow: run in parallel, reconstruct,
# continue in serial. reconstructPar knows no more about the constitutive state
# than decomposePar did, so it stays in the processor directories and the
# serial run puts it back together from there, guided by the locations each
# processor wrote in the undecomposed mesh's numbering
run_reconstructed_restart_test() {
    if ! command -v mpirun > /dev/null 2>&1; then
        echo "SKIP: reconstructed restart (no mpirun)"
        return 0
    fi

    # foam-extend's reconstructPar writes the gradient of a patch that one
    # processor holds none of as a scalar, uniform 0, whatever the field's type,
    # and the traction patch here is such a patch. The reconstructed D then
    # cannot be read, which is a fault of the tool and not of anything this
    # test is about
    if [[ "${WM_PROJECT:-}" == "foam" ]]; then
        echo "SKIP: reconstructed restart (foam-extend's reconstructPar)"
        return 0
    fi

    local d="${REGRESSION_ROOT}/reconstructed"

    prepare_case "reconstructed"
    CASE_DIR="${d}"

    "${SOLIDS4FOAM_SED}" -i.bak 's/^writePrecision  6;/writePrecision  14;/; s/^endTime         20;/endTime         10;/' \
        "${d}/system/controlDict"
    rm -f "${d}/system/controlDict.bak"

    cat > "${d}/system/decomposeParDict" << EOD
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains ${PARALLEL_N_PROCS};
method scotch;
EOD

    ( cd "${d}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 ) || true
    rm -rf "${d}"/processor* "${d}"/[1-9]*

    # As above: reaching here means mpirun exists, so a blockMesh or
    # decomposePar failure is a fault rather than an absent tool
    if ! ( cd "${d}" && blockMesh > log.blockMesh 2>&1 \
        && decomposePar > log.decomposePar 2>&1 )
    then
        echo "FAIL: reconstructed restart (blockMesh or decomposePar failed)"
        echo "      (see ${d}/log.blockMesh and ${d}/log.decomposePar)"
        return 1
    fi

    if ! ( cd "${d}" && mpirun -np "${PARALLEL_N_PROCS}" solids4Foam -parallel > log.par1 2>&1 )
    then
        echo "FAIL: reconstructed restart: the parallel leg did not run"
        return 1
    fi

    if ! ( cd "${d}" && reconstructPar -latestTime > log.recon 2>&1 ); then
        echo "FAIL: reconstructed restart: reconstructPar did not run"
        return 1
    fi

    # The premise: reconstructPar leaves the state in the processor
    # directories. If it ever starts gathering it, this stops testing the
    # gather and nobody would notice
    if ls "${d}"/10/*IntegrationPointTopology_epsilonP > /dev/null 2>&1; then
        echo "FAIL: reconstructed restart: reconstructPar gathered the state,"
        echo "      so this test no longer exercises what it was written for"
        return 1
    fi
    echo "PASS: reconstructed restart: state stays in the processor directories"

    "${SOLIDS4FOAM_SED}" -i.bak \
        's/^startFrom       startTime;/startFrom       latestTime;/; s/^endTime         10;/endTime         20;/' \
        "${d}/system/controlDict"
    rm -f "${d}/system/controlDict.bak"

    if ! ( cd "${d}" && solids4Foam > "${SOLVER_LOGFILE}" 2>&1 ); then
        echo "FAIL: reconstructed restart did not run"
        grep -m1 "FOAM FATAL" -A4 "${d}/${SOLVER_LOGFILE}" || true
        return 1
    fi

    if grep -q "processor directories" "${d}/${SOLVER_LOGFILE}"; then
        echo "PASS: reconstructed restart gathered the state from the pieces"
    else
        echo "FAIL: reconstructed restart ran without gathering any state"
        return 1
    fi

    local eps
    eps=$(extract_max_epsilon)

    if [[ -z "${eps}" || -z "${result_eps}" ]]; then
        echo "SKIP: reconstructed restart needs the main arm"
        return 0
    fi

    local a="${result_eps}"

    if awk "BEGIN {exit !(($a - $eps)^2 <= (1e-6*$a)^2)}"; then
        printf "PASS: restart after reconstructPar matches the serial run (%.8g vs %.8g)\n" \
            "$a" "$eps"
    else
        printf "FAIL: restart after reconstructPar differs (%.8g vs %.8g)\n" \
            "$a" "$eps"
        return 1
    fi

    return 0
}

if ! run_reconstructed_restart_test; then
    failures=$((failures + 1))
fi

# ------------------------------------------------------------
# Total-Lagrangian restarts
# ------------------------------------------------------------
# nonLinearGeometryTotalLagrangianTotalDisplacement with restart yes reads the
# implicit stiffness of the original run, impK and interpolate(impK), on a
# restart instead of computing it (#797). Two things are checked here, with a
# finite-strain plastic law whose increment is measured from the old-time
# deformation gradient, run with the segregated algorithm and the predictor:
#
#   1. A serial restart reproduces the uninterrupted run. The old times of F,
#      Finv and J were created by the calculation of impK, which a restart
#      skips, so the first step after it took its increment from the
#      predicted F instead of from the F of the restart time.
#
#   2. A restart decomposed with decomposePar reproduces it as well, and keeps
#      interpolate(impK) positive. decomposePar of OpenFOAM.org and foam-extend
#      negates every surfaceScalarField on the processor faces it flips, as it
#      takes it for a flux.
#
# One uninterrupted run is the reference, and its time 10 is where both
# restarts start from. The quantity compared is the maximum equivalent stress
# at t = 20, after unloading: the residual stress of the plastic history
# (this model does not report epsilonEq). A correct restart reproduces it to
# about 1e-9 here
prepare_total_lagrangian_case() {
    prepare_case "$1"

    "${SOLIDS4FOAM_SED}" -i.bak \
        -e 's/^solidModel     linearGeometryTotalDisplacement;/solidModel     nonLinearGeometryTotalLagrangianTotalDisplacement;/' \
        -e 's/^linearGeometryTotalDisplacementCoeffs/nonLinearGeometryTotalLagrangianTotalDisplacementCoeffs/' \
        "${CASE_DIR}/constant/solidProperties.segregated"
    "${SOLIDS4FOAM_SED}" -i.bak \
        's/^\( *type *\)linearElasticMisesPlastic;/\1neoHookeanElasticMisesPlastic;/' \
        "${CASE_DIR}/constant/mechanicalProperties"
    "${SOLIDS4FOAM_SED}" -i.bak 's/^writePrecision  6;/writePrecision  14;/' \
        "${CASE_DIR}/system/controlDict"
    rm -f "${CASE_DIR}"/constant/*.bak "${CASE_DIR}"/system/*.bak

    if ! grep -q "^solidModel *nonLinearGeometryTotalLagrangianTotalDisplacement;" \
            "${CASE_DIR}/constant/solidProperties" \
        || ! grep -q "neoHookeanElasticMisesPlastic;" \
            "${CASE_DIR}/constant/mechanicalProperties"
    then
        echo "FAIL: total Lagrangian: could not set up the case"
        exit 1
    fi
}

# A copy of the reference case, set to continue from its time 10: the times
# written after it are removed, and those before it, which a restart does not
# read
copy_total_lagrangian_restart() {
    local from="$1" to="$2" t

    rm -rf "${to}"
    cp -a "${from}" "${to}"
    rm -rf "${to}"/log.*
    for t in "${to}"/[1-9]*; do
        if [[ "${t##*/}" != 10 ]]; then
            rm -rf "${t}"
        fi
    done
    "${SOLIDS4FOAM_SED}" -i.bak \
        's/^startFrom       startTime;/startFrom       latestTime;/' \
        "${to}/system/controlDict"
    rm -f "${to}/system/controlDict.bak"
}

compare_with_reference() {
    local name="$1" a="$2" b="$3"

    if [[ -z "${b}" ]]; then
        echo "FAIL: total Lagrangian: ${name}: no result"
        return 1
    fi

    if awk "BEGIN {exit !(($a - $b)^2 <= (1e-6*$a)^2)}"; then
        printf "PASS: total Lagrangian: %s reproduces the uninterrupted run (%.8g vs %.8g)\n" \
            "${name}" "$a" "$b"
    else
        printf "FAIL: total Lagrangian: %s differs from the uninterrupted run (%.8g vs %.8g)\n" \
            "${name}" "$a" "$b"
        return 1
    fi
}

run_total_lagrangian_restart_test() {
    local ref="${REGRESSION_ROOT}/totalLagrangian"
    local arm_failures=0

    prepare_total_lagrangian_case "totalLagrangian"

    if ! ( cd "${ref}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 ) \
        || [[ ! -d "${ref}/20" ]]
    then
        echo "FAIL: total Lagrangian: the uninterrupted run did not finish"
        grep -m1 "FOAM FATAL" -A4 "${ref}/${SOLVER_LOGFILE}" || true
        return 1
    fi
    prepare_written_traction_series_for_restart "${ref}/10"

    local a
    a=$(grep "Max sigmaEq (von Mises stress)" "${ref}/${SOLVER_LOGFILE}" | awk '{print $NF}' \
        | tail -n 1)

    if [[ ! -f "${ref}/10/impK" || ! -f "${ref}/10/interpolate(impK)" ]]
    then
        echo "FAIL: total Lagrangian: impK was not written at t = 10, so the"
        echo "      restarts below would not read it"
        return 1
    fi

    # 1. serial
    local d="${REGRESSION_ROOT}/totalLagrangianRestart"
    copy_total_lagrangian_restart "${ref}" "${d}"

    if ( cd "${d}" && solids4Foam > "${SOLVER_LOGFILE}" 2>&1 ); then
        if ! grep -q "Reading interpolate(impK) of the start time" \
            "${d}/${SOLVER_LOGFILE}"
        then
            echo "FAIL: total Lagrangian: the restart did not read impK"
            arm_failures=$((arm_failures + 1))
        fi

        # The impK read is registered, and so written again for the next
        # restart
        if [[ ! -f "${d}/20/impK" ]]; then
            echo "FAIL: total Lagrangian: the restart did not write impK"
            arm_failures=$((arm_failures + 1))
        fi

        compare_with_reference "restart" "$a" \
            "$(grep "Max sigmaEq (von Mises stress)" "${d}/${SOLVER_LOGFILE}" \
                | awk '{print $NF}' | tail -n 1)" \
            || arm_failures=$((arm_failures + 1))
    else
        echo "FAIL: total Lagrangian: the restart did not finish"
        arm_failures=$((arm_failures + 1))
    fi

    # 2. decomposed
    if ! command -v mpirun > /dev/null 2>&1; then
        echo "SKIP: total Lagrangian: parallel restart (no mpirun)"
        (( arm_failures == 0 ))
        return
    fi

    d="${REGRESSION_ROOT}/totalLagrangianParallel"
    copy_total_lagrangian_restart "${ref}" "${d}"

    cat > "${d}/system/decomposeParDict" << EOD
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains ${PARALLEL_N_PROCS};
method scotch;
EOD

    local decompose_args=(-time 10)
    if [[ "${WM_PROJECT:-}" == "foam" ]]; then
        decompose_args=()
    fi

    if ! ( cd "${d}" \
        && decomposePar ${decompose_args[@]+"${decompose_args[@]}"} \
            > log.decomposePar 2>&1 )
    then
        echo "FAIL: total Lagrangian: decomposePar failed"
        echo "      (see ${d}/log.decomposePar)"
        return 1
    fi

    if ! ( cd "${d}" && mpirun -np "${PARALLEL_N_PROCS}" solids4Foam -parallel \
        > log.par 2>&1 )
    then
        echo "FAIL: total Lagrangian: the parallel restart did not finish"
        grep -m1 "FOAM FATAL" -A4 "${d}/log.par" || true
        return 1
    fi

    # The frozen field is written as it was read, so a negative value written
    # at t = 20 is one that was read at t = 10
    local f negative=0
    for f in "${d}"/processor*/20/"interpolate(impK)"; do
        if [[ ! -f "${f}" ]]; then
            echo "FAIL: total Lagrangian: ${f#"${d}/"} was not written"
            return 1
        fi
        # The dimensions are the only negative numbers of a correct file
        if awk '!/^dimensions/ && /(^|[ (])-[0-9]/ {found = 1}
            END {exit !found}' "${f}"
        then
            negative=1
        fi
    done

    if (( negative == 0 )); then
        echo "PASS: total Lagrangian: interpolate(impK) is positive after"
        echo "      decomposePar"
    else
        echo "FAIL: total Lagrangian: interpolate(impK) has negative values"
        echo "      after decomposePar"
        arm_failures=$((arm_failures + 1))
    fi

    compare_with_reference "restart on ${PARALLEL_N_PROCS} processors" "$a" \
        "$(grep "Max sigmaEq (von Mises stress)" "${d}/log.par" | awk '{print $NF}' \
            | tail -n 1)" \
        || arm_failures=$((arm_failures + 1))

    (( arm_failures == 0 ))
}

if ! run_total_lagrangian_restart_test; then
    failures=$((failures + 1))
fi

echo
if (( failures == 0 ))
then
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
