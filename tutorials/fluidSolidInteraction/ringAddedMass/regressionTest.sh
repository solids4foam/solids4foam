#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "${SCRIPT_DIR}/../../../applications/scripts/solids4FoamScripts.sh"
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"

# ============================================================
# ringAddedMass FSI regression test
# ============================================================

# Shortened regression horizon: about 1.05 wet periods (104 time-steps), which
# contains two zero crossings of the ovalling displacement
REG_END_TIME=3.64

# Exact half period of the wet ring, pi/omega, for the tutorial's fluid density
# (see verification/reference/ringAddedMass_verification_references.json)
EXACT_HALF_PERIOD=1.740964

# Regression tolerances
HALF_PERIOD_EXACT_TOL=0.01    # relative difference from the exact half period
HALF_PERIOD_TOL=2e-4          # relative difference from the reference
DISP_TOL=2e-6                 # final displacement absolute difference (m)

# The movingWallPressure variant (IQN-ILS with movingWallPressure on the
# interface of this enclosed fluid domain, #721) is checked against the
# undamped ring instead: the ratio of the second to the first displacement
# peak must be one. With zeroGradient, IQN-ILS loses 0.57% of the amplitude
# in this half period; with movingWallPressure the loss is 4e-5 (v2512).
# Its half period is compared with the v2512 value 1.743270 s to 1e-3, which
# covers the variation of the IQN-ILS reference between OpenFOAM variants
MWP_HALF_PERIOD=1.743270
MWP_HALF_PERIOD_TOL=1e-3
AMPLITUDE_RATIO_TOL=1e-3      # |second/first peak - 1|

# Reference values at REG_END_TIME. The final displacement is sensitive to
# small implementation differences between OpenFOAM variants, so use values
# from each CI reference platform where required.
ref_half_period() {
    if [[ "${WM_PROJECT:-}" == "foam" ]]; then
        case "$1" in
            iqnils) echo 1.7411818 ;;
            robin) echo 1.7436173 ;;
        esac
        return
    fi
    case "$1" in
        iqnils) echo 1.7420511 ;;
        robin) echo 1.7432661 ;;
    esac
}

ref_final_ux() {
    if [[ "${WM_PROJECT:-}" == "foam" ]]; then
        case "$1" in
            iqnils) echo 0.000155080 ;;
            robin) echo 0.000112373 ;;
        esac
        return
    fi
    if [[ "${WM_PROJECT_VERSION:-}" == "9" ]]; then
        case "$1" in
            iqnils) echo 0.00015324009 ;;
            robin) echo 0.0001129127 ;;
        esac
        return
    fi
    case "$1" in
        iqnils) echo 0.000121865 ;;
        robin) echo 0.000120717 ;;
    esac
}

VARIANTS=(iqnils robin movingWallPressure)

ALLRUN_LOGFILE="log.Allrun"
DISP_FILE="postProcessing/0/solidPointDisplacement_pointDispX.dat"

echo "============================================================"
echo "ringAddedMass FSI regression test"
echo "Regression end time               = ${REG_END_TIME}"
echo "Half period vs exact tolerance    < ${HALF_PERIOD_EXACT_TOL}"
echo "Half period vs reference tolerance < ${HALF_PERIOD_TOL}"
echo "Final displacement tolerance      < ${DISP_TOL}"
echo "Peak ratio tolerance (movingWallPressure) < ${AMPLITUDE_RATIO_TOL}"
echo "============================================================"
echo

prepare_case() {
    local case_dir="$1"

    rm -rf "${case_dir}"
    mkdir -p "${case_dir}"

    for item in "${SCRIPT_DIR}"/*; do
        base_item=$(basename "${item}")
        if [[ "${base_item}" == "regressionTests" \
           || "${base_item}" == "verification" ]]; then
            continue
        fi
        cp -a "${item}" "${case_dir}/"
    done

    # Copy the record of a selected case variant too, so that the Allclean of
    # the copy can restore the default variant
    if [[ -f "${SCRIPT_DIR}/.solids4FoamCaseVariant" ]]; then
        cp -a "${SCRIPT_DIR}/.solids4FoamCaseVariant" "${case_dir}/"
    fi

    "${SOLIDS4FOAM_SED}" -i \
        "s/^\(endTime[[:space:]]*\).*/\1${REG_END_TIME};/" \
        "${case_dir}/system/controlDict"
}

run_case() {
    local case_dir="$1"
    local variant="$2"
    (
        cd "${case_dir}"
        ./Allclean > /dev/null 2>&1 || true
        ./Allrun "${variant}" > "${ALLRUN_LOGFILE}" 2>&1
    )
}

abs() {
    awk -v x="$1" 'BEGIN {print (x < 0 ? -x : x)}'
}

latest_numeric_time() {
    awk '($1 + 0) == $1 { time = $1 } END { if (time != "") print time }' "$1"
}

final_ux() {
    awk '($1 + 0) == $1 { ux = $2 } END { if (ux != "") print ux }' "$1"
}

# Difference between the first two zero-crossing times of u_x, i.e. half a
# period, from linear interpolation between the samples. The ring starts from
# its undeformed shape, so the first crossing is after half a period
half_period() {
    awk '
    ($1 + 0) == $1 {
        if (n > 0 && ux * $2 < 0) {
            crossing[++k] = t + ux / (ux - $2) * ($1 - t)
        }
        t = $1
        ux = $2
        n++
    }
    END {
        if (k >= 2) printf "%.8g\n", crossing[2] - crossing[1]
    }' "$1"
}

# Ratio of the second to the first peak of |u_x|: the largest sample of each
# of the first two lobes, both closed by a zero crossing, refined with a
# parabola through it and its neighbours
amplitude_ratio() {
    awk '
    ($1 + 0) == $1 && $2 != 0 {
        n++
        u[n] = $2
        if (n == 1 || u[n-1]*u[n] < 0) {
            lobe++
        }
        a = (u[n] < 0 ? -u[n] : u[n])
        if (a > amax[lobe]) {
            amax[lobe] = a
            imax[lobe] = n
        }
    }
    END {
        if (lobe < 3) {
            exit
        }
        for (k = 1; k <= 2; k++) {
            i = imax[k]
            if (i < 2) {
                exit
            }
            a = amax[k]
            am = (u[i-1] < 0 ? -u[i-1] : u[i-1])
            ap = (u[i+1] < 0 ? -u[i+1] : u[i+1])
            peak[k] = a - (ap - am)^2/(8*(am - 2*a + ap))
        }
        printf "%.8g\n", peak[2]/peak[1]
    }' "$1"
}

# Ensure GNU sed is available and resolved into SOLIDS4FOAM_SED
solids4Foam::requireGnuSed

failures=0

for variant in "${VARIANTS[@]}"; do
    case_dir="${REGRESSION_ROOT}/${variant}"
    echo "Running ${variant}"
    prepare_case "${case_dir}"
    run_case "${case_dir}" "${variant}"

    # A skip is only valid if the tutorial declared one in the Allrun log
    if solids4Foam::regressionCaseSkipped "${case_dir}/${ALLRUN_LOGFILE}"; then
        echo "Skipping regression checks because the tutorial skipped in this environment"
        exit 0
    fi

    solver_log="${case_dir}/log.solids4Foam"
    if [[ ! -f "${solver_log}" ]] \
        || grep -q "FOAM FATAL" "${solver_log}" \
        || grep -q "Continuity error cannot be removed" "${solver_log}" \
        || ! grep -q "^End" "${solver_log}"; then
        echo "FAIL (${variant}): the solver did not run to completion"
        echo "      (see ${case_dir}/${ALLRUN_LOGFILE})"
        failures=$((failures + 1))
        continue
    fi

    disp_file="${case_dir}/${DISP_FILE}"
    if [[ ! -f "${disp_file}" ]]; then
        echo "FAIL (${variant}): displacement output is missing"
        echo "      (see ${case_dir}/${ALLRUN_LOGFILE})"
        failures=$((failures + 1))
        continue
    fi

    end_time=$(latest_numeric_time "${disp_file}" || true)
    if [[ -z "${end_time}" ]] \
        || ! awk "BEGIN {exit !(${end_time} + 1e-9 >= ${REG_END_TIME})}"; then
        echo "FAIL (${variant}): the displacement history stops at"
        echo "      t = ${end_time:-none}, short of ${REG_END_TIME}"
        failures=$((failures + 1))
        continue
    fi

    half=$(half_period "${disp_file}")
    ux=$(final_ux "${disp_file}")
    if [[ -z "${half}" || -z "${ux}" ]]; then
        echo "FAIL (${variant}): could not extract the half period"
        failures=$((failures + 1))
        continue
    fi

    if [[ "${variant}" == "movingWallPressure" ]]; then
        ratio=$(amplitude_ratio "${disp_file}")
        if [[ -z "${ratio}" ]]; then
            echo "FAIL (${variant}): could not extract two displacement peaks"
            failures=$((failures + 1))
            continue
        fi
        exact_diff=$(abs \
            "$(awk "BEGIN {print ${half}/${EXACT_HALF_PERIOD} - 1}")")
        ref_diff=$(abs "$(awk "BEGIN {print ${half}/${MWP_HALF_PERIOD} - 1}")")
        ratio_diff=$(abs "$(awk "BEGIN {print ${ratio} - 1}")")

        if awk "BEGIN {exit !(${exact_diff} < ${HALF_PERIOD_EXACT_TOL} \
            && ${ref_diff} < ${MWP_HALF_PERIOD_TOL})}"; then
            printf "PASS (%s): half period = %.6g s (exact %.2g, ref %.2g)\n" \
                "${variant}" "${half}" "${exact_diff}" "${ref_diff}"
        else
            printf "FAIL (%s): half period = %.8g s, exact %.6g s (%.2g),\n" \
                "${variant}" "${half}" "${EXACT_HALF_PERIOD}" "${exact_diff}"
            printf "      reference %.7g s (%.2g)\n" \
                "${MWP_HALF_PERIOD}" "${ref_diff}"
            failures=$((failures + 1))
        fi

        if awk "BEGIN {exit !(${ratio_diff} < ${AMPLITUDE_RATIO_TOL})}"; then
            printf "PASS (%s): peak ratio = %.6g (|ratio - 1| = %.2g)\n" \
                "${variant}" "${ratio}" "${ratio_diff}"
        else
            printf "FAIL (%s): peak ratio = %.6g, |ratio - 1| = %.2g > %g\n" \
                "${variant}" "${ratio}" "${ratio_diff}" "${AMPLITUDE_RATIO_TOL}"
            failures=$((failures + 1))
        fi
        echo
        continue
    fi

    ref_half=$(ref_half_period "${variant}")
    ref_ux=$(ref_final_ux "${variant}")
    exact_diff=$(abs "$(awk "BEGIN {print ${half}/${EXACT_HALF_PERIOD} - 1}")")
    ref_diff=$(abs "$(awk "BEGIN {print ${half}/${ref_half} - 1}")")
    ux_diff=$(abs "$(awk "BEGIN {print ${ux} - ${ref_ux}}")")

    if awk "BEGIN {exit !(${exact_diff} < ${HALF_PERIOD_EXACT_TOL})}"; then
        printf "PASS (%s): half period = %.6g s, exact %.6g s (%.2g)\n" \
            "${variant}" "${half}" "${EXACT_HALF_PERIOD}" "${exact_diff}"
    else
        printf "FAIL (%s): half period = %.6g s, exact %.6g s (%.2g)\n" \
            "${variant}" "${half}" "${EXACT_HALF_PERIOD}" "${exact_diff}"
        failures=$((failures + 1))
    fi

    if awk "BEGIN {exit !(${ref_diff} < ${HALF_PERIOD_TOL})}"; then
        printf "PASS (%s): half period matches the reference (%.2g)\n" \
            "${variant}" "${ref_diff}"
    else
        printf "FAIL (%s): half period = %.8g s, reference %.8g s (%.2g)\n" \
            "${variant}" "${half}" "${ref_half}" "${ref_diff}"
        failures=$((failures + 1))
    fi

    if awk "BEGIN {exit !(${ux_diff} < ${DISP_TOL})}"; then
        printf "PASS (%s): final u_x = %.6g m (diff %.2g)\n" \
            "${variant}" "${ux}" "${ux_diff}"
    else
        printf "FAIL (%s): final u_x = %.6g m, reference %.6g m (diff %.2g)\n" \
            "${variant}" "${ux}" "${ref_ux}" "${ux_diff}"
        failures=$((failures + 1))
    fi
    echo
done

# ------------------------------------------------------------
# Quasi-monolithic Newton coupling (./Allrun monolithic), which needs
# OpenFOAM.com and PETSc. Its velocity solid has the standard second-order
# residual only, whose half period on this coarse mesh is 17% below the exact
# one (as for IQN-ILS with ./Allrun standard: 1.44178 s), so the arms are
# held to the recorded v2512 values instead:
#   - monolithic: the conformal interface (directMap);
#   - monolithicNonConformal: 32 instead of 48 solid faces around the
#     interface, with interfaceTransferMethod AMI;
#   - monolithicParallel: the non-conformal case on two processors,
#     decomposed with decomposeParMonolithic, against the serial run;
#   - monolithicRestart: the conformal case restarted from half-way, with
#     'restart yes' in both solid models, against the uninterrupted run;
#   - separatePressureTransfer yes must be refused.
# ------------------------------------------------------------
MONO_HALF_PERIOD=1.4429498
MONO_FINAL_UX=0.00034025106
MONO_NC_HALF_PERIOD=1.3356494
MONO_NC_FINAL_UX=0.00024025046
MONO_HALF_PERIOD_TOL=2e-4     # relative
MONO_DISP_TOL=2e-7            # absolute (m), about 1e-3 of the amplitude
MONO_PARALLEL_TOL=1e-6        # relative to the largest |u_x|
MONO_RESTART_TOL=1e-6         # relative to the largest |u_x|
MONO_RESTART_TIME=1.82        # 52 of the 104 steps

# Largest |difference| of u_x between two histories at common times, relative
# to the largest |u_x| of the first; empty if they share fewer than 10 times
history_difference() {
    awk '
    FNR == 1 { file++ }
    ($1 + 0) == $1 {
        key = sprintf("%.6f", $1)
        if (file == 1) {
            ref[key] = $2
            a = ($2 < 0 ? -$2 : $2)
            if (a > amax) amax = a
        } else if (key in ref) {
            d = $2 - ref[key]
            d = (d < 0 ? -d : d)
            if (d > dmax) dmax = d
            n++
        }
    }
    END { if (n >= 10 && amax > 0) printf "%.3e\n", dmax/amax }' "$1" "$2"
}

solver_ok() {
    local log="$1"
    [[ -f "${log}" ]] && ! grep -q "FOAM FATAL" "${log}" \
        && grep -q "^End" "${log}"
}

check_monolithic_history() {
    local variant="$1" disp_file="$2" ref_half="$3" ref_ux="$4"
    local half ux ref_diff ux_diff
    half=$(half_period "${disp_file}")
    ux=$(final_ux "${disp_file}")
    if [[ -z "${half}" || -z "${ux}" ]]; then
        echo "FAIL (${variant}): could not extract the half period"
        failures=$((failures + 1))
        return
    fi
    ref_diff=$(abs "$(awk "BEGIN {print ${half}/${ref_half} - 1}")")
    ux_diff=$(abs "$(awk "BEGIN {print ${ux} - ${ref_ux}}")")
    if awk "BEGIN {exit !(${ref_diff} < ${MONO_HALF_PERIOD_TOL})}"; then
        printf "PASS (%s): half period = %.6g s, reference %.6g s (%.2g)\n" \
            "${variant}" "${half}" "${ref_half}" "${ref_diff}"
    else
        printf "FAIL (%s): half period = %.6g s, reference %.6g s (%.2g)\n" \
            "${variant}" "${half}" "${ref_half}" "${ref_diff}"
        failures=$((failures + 1))
    fi
    if awk "BEGIN {exit !(${ux_diff} < ${MONO_DISP_TOL})}"; then
        printf "PASS (%s): final u_x = %.6g m (diff %.2g)\n" \
            "${variant}" "${ux}" "${ux_diff}"
    else
        printf "FAIL (%s): final u_x = %.6g m, reference %.6g m (diff %.2g)\n" \
            "${variant}" "${ux}" "${ref_ux}" "${ux_diff}"
        failures=$((failures + 1))
    fi
}

# Non-conformal interface: fewer solid faces around the interface, and AMI
make_non_conformal() {
    local case_dir="$1"
    "${SOLIDS4FOAM_SED}" -i -E \
        "s/(hex[[:space:]]+\([^)]*\)[[:space:]]+\([[:space:]]*[0-9]+[[:space:]]+)[0-9]+/\132/" \
        "${case_dir}/system/solid/blockMeshDict"
    "${SOLIDS4FOAM_SED}" -i -E \
        "s/^([[:space:]]*interfaceTransferMethod[[:space:]]+)[A-Za-z]+;/\1AMI;/" \
        "${case_dir}/constant/fsiProperties.monolithic"
    "${SOLIDS4FOAM_SED}" -i -E \
        "s/^([[:space:]]*nonConformal[[:space:]]+)[A-Za-z]+;/\1yes;/" \
        "${case_dir}/system/decomposeParDict.monolithic"
    grep -Eq "\(4 32 1\)" "${case_dir}/system/solid/blockMeshDict" \
        && grep -Eq "interfaceTransferMethod[[:space:]]+AMI;" \
            "${case_dir}/constant/fsiProperties.monolithic" \
        && grep -Eq "nonConformal[[:space:]]+yes;" \
            "${case_dir}/system/decomposeParDict.monolithic"
}

run_monolithic_arm() {
    local variant="$1" case_dir="$2"
    shift 2
    echo "Running ${variant}"
    run_case_args "${case_dir}" "$@"
    if ! solver_ok "${case_dir}/log.solids4Foam"; then
        echo "FAIL (${variant}): the solver did not run to completion"
        echo "      (see ${case_dir}/${ALLRUN_LOGFILE})"
        failures=$((failures + 1))
        return 1
    fi
}

run_case_args() {
    local case_dir="$1"
    shift
    (
        cd "${case_dir}"
        ./Allclean > /dev/null 2>&1 || true
        ./Allrun "$@" > "${ALLRUN_LOGFILE}" 2>&1
    ) || true
}

if [[ "${WM_PROJECT_VERSION:-}" == v* && -n "${PETSC_DIR:-}" ]]; then
    # Conformal, serial
    mono_dir="${REGRESSION_ROOT}/monolithic"
    prepare_case "${mono_dir}"
    if run_monolithic_arm monolithic "${mono_dir}" monolithic; then
        check_monolithic_history monolithic "${mono_dir}/${DISP_FILE}" \
            "${MONO_HALF_PERIOD}" "${MONO_FINAL_UX}"
    fi
    echo

    # Non-conformal, serial and parallel
    nc_dir="${REGRESSION_ROOT}/monolithicNonConformal"
    prepare_case "${nc_dir}"
    if ! make_non_conformal "${nc_dir}"; then
        echo "FAIL (monolithicNonConformal): could not set up the case"
        failures=$((failures + 1))
    elif run_monolithic_arm monolithicNonConformal "${nc_dir}" monolithic
    then
        check_monolithic_history monolithicNonConformal \
            "${nc_dir}/${DISP_FILE}" "${MONO_NC_HALF_PERIOD}" \
            "${MONO_NC_FINAL_UX}"
    fi
    echo

    if command -v mpirun > /dev/null 2>&1; then
        par_dir="${REGRESSION_ROOT}/monolithicParallel"
        prepare_case "${par_dir}"
        if ! make_non_conformal "${par_dir}"; then
            echo "FAIL (monolithicParallel): could not set up the case"
            failures=$((failures + 1))
        elif run_monolithic_arm monolithicParallel "${par_dir}" \
            monolithic parallel
        then
            if ! grep -q "are not conformal" \
                "${par_dir}/log.decomposeParMonolithic"
            then
                echo "FAIL (monolithicParallel): decomposeParMonolithic did" \
                    "not pair the non-conformal interface"
                failures=$((failures + 1))
            fi
            diff_par=$(history_difference "${nc_dir}/${DISP_FILE}" \
                "${par_dir}/${DISP_FILE}" 2> /dev/null || true)
            if [[ -n "${diff_par}" ]] \
                && awk "BEGIN {exit !(${diff_par} < ${MONO_PARALLEL_TOL})}"
            then
                echo "PASS (monolithicParallel): u_x history matches the" \
                    "serial run (${diff_par} of its largest value)"
            else
                echo "FAIL (monolithicParallel): u_x history differs from" \
                    "the serial run (${diff_par:-no common times})"
                failures=$((failures + 1))
            fi
        fi
        echo
    else
        echo "SKIP (monolithicParallel): mpirun is not available"
        echo
    fi

    # Restart from half-way, against the uninterrupted run. Both solid models
    # write the fields a restart needs
    rst_dir="${REGRESSION_ROOT}/monolithicRestart"
    prepare_case "${rst_dir}"
    for props in "${rst_dir}/constant/solid/solidProperties.monolithic" \
        "${rst_dir}/constant/fluid/solidProperties.monolithic"
    do
        "${SOLIDS4FOAM_SED}" -i -E \
            '/Coeffs"?[[:space:]]*$/{n;s/\{/{\n    restart yes;/}' "${props}"
    done
    "${SOLIDS4FOAM_SED}" -i \
        -e "s/^\(writeInterval[[:space:]]*\).*/\152;/" \
        -e "s/^\(writePrecision[[:space:]]*\).*/\116;/" \
        "${rst_dir}/system/controlDict"
    if [[ $(cat "${rst_dir}"/constant/*/solidProperties.monolithic \
        | grep -c "restart yes;") -ne 2 ]]
    then
        echo "FAIL (monolithicRestart): could not set 'restart yes'"
        failures=$((failures + 1))
    elif run_monolithic_arm monolithicRestart "${rst_dir}" monolithic; then
        (
            cd "${rst_dir}"
            rm -rf 3.64
            "${SOLIDS4FOAM_SED}" -i \
                "s/^\(startFrom[[:space:]]*\).*/\1latestTime;/" \
                system/controlDict
            solids4Foam > log.solids4Foam.restart 2>&1
        ) || true
        restart_file="${rst_dir}/postProcessing/${MONO_RESTART_TIME}"
        restart_file="${restart_file}/solidPointDisplacement_pointDispX.dat"
        if ! solver_ok "${rst_dir}/log.solids4Foam.restart" \
            || [[ ! -f "${restart_file}" ]]
        then
            echo "FAIL (monolithicRestart): the restarted run did not" \
                "complete (see ${rst_dir}/log.solids4Foam.restart)"
            failures=$((failures + 1))
        else
            diff_rst=$(history_difference "${rst_dir}/${DISP_FILE}" \
                "${restart_file}" 2> /dev/null || true)
            if [[ -n "${diff_rst}" ]] \
                && awk "BEGIN {exit !(${diff_rst} < ${MONO_RESTART_TOL})}"
            then
                echo "PASS (monolithicRestart): the restarted u_x history" \
                    "matches the uninterrupted run (${diff_rst} of its" \
                    "largest value)"
            else
                echo "FAIL (monolithicRestart): the restarted u_x history" \
                    "differs (${diff_rst:-no common times})"
                failures=$((failures + 1))
            fi
        fi
    fi
    echo

    # separatePressureTransfer is not supported, and must be refused
    spt_dir="${REGRESSION_ROOT}/monolithicSeparatePressureTransfer"
    prepare_case "${spt_dir}"
    "${SOLIDS4FOAM_SED}" -i \
        "s/^\([[:space:]]*coupled[[:space:]]*yes;\)/\1\n    separatePressureTransfer yes;/" \
        "${spt_dir}/constant/fsiProperties.monolithic"
    echo "Running monolithicSeparatePressureTransfer"
    run_case_args "${spt_dir}" monolithic
    if grep -q "separatePressureTransfer is not supported" \
        "${spt_dir}/log.solids4Foam" 2> /dev/null
    then
        echo "PASS (monolithicSeparatePressureTransfer): refused"
    else
        echo "FAIL (monolithicSeparatePressureTransfer): not refused"
        failures=$((failures + 1))
    fi
    echo

    # The interface velocity must be a plain fixedValue: newMovingWallVelocity,
    # which the partitioned couplings use and which is derived from
    # fixedValue, would set its own values and decouple the fluid from the
    # solid velocity, and must be refused
    nmw_dir="${REGRESSION_ROOT}/monolithicNewMovingWallVelocity"
    prepare_case "${nmw_dir}"
    "${SOLIDS4FOAM_SED}" -i \
        "/^    interface$/,/^    }/s/^\([[:space:]]*type[[:space:]]*\)fixedValue;/\1newMovingWallVelocity;/" \
        "${nmw_dir}/0/fluid/U.monolithic"
    echo "Running monolithicNewMovingWallVelocity"
    if ! grep -q "newMovingWallVelocity;" "${nmw_dir}/0/fluid/U.monolithic"
    then
        echo "FAIL (monolithicNewMovingWallVelocity): could not set up the case"
        failures=$((failures + 1))
    else
        run_case_args "${nmw_dir}" monolithic
        if grep -q "is 'newMovingWallVelocity', but the quasi-monolithic" \
            "${nmw_dir}/log.solids4Foam" 2> /dev/null
        then
            echo "PASS (monolithicNewMovingWallVelocity): refused"
        else
            echo "FAIL (monolithicNewMovingWallVelocity): not refused"
            failures=$((failures + 1))
        fi
    fi
    echo
else
    echo "Skipping the monolithic arms: they need OpenFOAM.com and PETSc"
    echo
fi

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
