#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
source "${SCRIPT_DIR}/../../../../applications/scripts/solids4FoamScripts.sh"

# Check one full oscillation for BDF2, trapezoidal Newmark and Bossak-Newmark.
# The coarse-mesh peak is close to 2.725 m for all three schemes on v2512.
# The BDF2 peaks on foam-extend-4.1 (CI, December 2026) and OpenFOAM-9 are
# 2.7212 and 2.7556 m.
# Keep the existing cross-version amplitude band; the operator check also
# verifies the selected scheme and its physical/weighted accelerations.
PEAK_MIN=2.70
PEAK_MAX=2.78
END_TIME=0.65
SCHEMES=(bdf2 newmark bossak)
CHECK_ONLY=false

for arg in "$@"; do
    case "$arg" in
        --check-only|--no-run) CHECK_ONLY=true ;;
        *) echo "Unknown argument: $arg"; exit 1 ;;
    esac
done

prepare_case() {
    local case_dir="$1"
    rm -rf "$case_dir"
    mkdir -p "$case_dir"
    cp -a "${SCRIPT_DIR}/0" "${SCRIPT_DIR}/constant" \
        "${SCRIPT_DIR}/system" "${SCRIPT_DIR}/reference" \
        "${SCRIPT_DIR}/Allrun" "${SCRIPT_DIR}/Allclean" \
        "${SCRIPT_DIR}/plot.gnuplot" "$case_dir/"
}

failures=0
# The bdf2 peak, kept for the velocity arm below: Test-fvcD2dt2, run in the
# case after the solver, rewrites the function-object output on foam-extend,
# so the file cannot be read again afterwards
bdf2_peak=""
for scheme in "${SCHEMES[@]}"; do
    case_dir="${REGRESSION_ROOT}/${scheme}"
    echo "============================================================"
    echo "cantileverVibration: ${scheme} (PETSc SNES)"
    echo "Peak tip displacement magnitude in [${PEAK_MIN}, ${PEAK_MAX}] m"

    if [ "$CHECK_ONLY" = false ]; then
        prepare_case "$case_dir"
        if ! (cd "$case_dir" && ./Allclean > /dev/null 2>&1 \
            && ./Allrun petscSnes "$scheme" > log.Allrun 2>&1)
        then
            echo "FAIL: Allrun failed; see ${case_dir}/log.Allrun"
            failures=$((failures + 1))
            continue
        fi
    fi

    if solids4Foam::regressionCaseSkipped "${case_dir}/log.Allrun"; then
        echo "Skipping regression checks: tutorial skipped in this environment"
        exit 0
    fi

    solver_log="${case_dir}/log.solids4Foam"
    if [[ ! -f "$solver_log" ]] \
        || grep -Eq 'FOAM FATAL|^ERROR$|\[stack trace\]' "$solver_log" \
        || ! grep -q '^End' "$solver_log"
    then
        echo "FAIL: solids4Foam did not complete; see ${solver_log}"
        failures=$((failures + 1))
        continue
    fi

    disp_file="${case_dir}/postProcessing/0/solidPointDisplacement_pointDisp.dat"
    if [[ ! -s "$disp_file" ]]; then
        echo "FAIL: Missing point displacement output"
        failures=$((failures + 1))
        continue
    fi

    if ! awk -v end="$END_TIME" '
        !/^#/ && NF >= 5 {t = $1; n++}
        END {exit !(n && t >= end - 1e-10)}' "$disp_file"
    then
        echo "FAIL: Displacement history does not reach ${END_TIME} s"
        failures=$((failures + 1))
        continue
    fi

    peak=$(awk '!/^#/ && NF >= 5 {if (!n++ || $5 > m) m = $5}
        END {if (n) print m}' "$disp_file")
    if awk -v peak="$peak" -v low="$PEAK_MIN" -v high="$PEAK_MAX" \
        'BEGIN {exit !(peak >= low && peak <= high)}'
    then
        echo "PASS: Peak tip displacement = ${peak} m"
    else
        echo "FAIL: Peak tip displacement = ${peak} m"
        failures=$((failures + 1))
    fi
    if [[ "$scheme" == bdf2 ]]; then
        bdf2_peak="$peak"
    fi

    # Use the same mesh and scheme dictionaries for the operator-level test.
    # Its manufactured displacement does not read or change the solver fields.
    if [ "$CHECK_ONLY" = false ]; then
        if ! (cd "$case_dir" && Test-fvcD2dt2 > log.Test-fvcD2dt2 2>&1); then
            echo "FAIL: Test-fvcD2dt2; see ${case_dir}/log.Test-fvcD2dt2"
            failures=$((failures + 1))
            continue
        fi
    fi
    case "$scheme" in
        bdf2) selected='Selected d2dt2 scheme: backward' ;;
        newmark) selected='Selected d2dt2 scheme: NewmarkBeta beta=0.25 gamma=0.5 alphaM=0' ;;
        bossak) selected='Selected d2dt2 scheme: NewmarkBeta beta=0.3025 gamma=0.6 alphaM=-0.1' ;;
    esac
    if grep -Fxq "$selected" "${case_dir}/log.Test-fvcD2dt2" \
        && grep -q '^Test-fvcD2dt2: PASSED' "${case_dir}/log.Test-fvcD2dt2"
    then
        echo "PASS: ${scheme} inertia and physical-acceleration checks"
    else
        echo "FAIL: Missing operator-test success or incorrect time scheme"
        failures=$((failures + 1))
    fi

    # newmark selects NewmarkBeta in d2dt2Schemes only, so the linear
    # predictor reports that it uses the ddtSchemes default; bossak also has
    # the optional matching ddtSchemes entry, so it does not
    predictor_note='uses the ddtSchemes scheme backward'
    case "$scheme" in
        newmark)
            if grep -Fq "$predictor_note" "$solver_log"; then
                echo "PASS: d2dt2Schemes-only NewmarkBeta accepted"
            else
                echo "FAIL: Missing the ddtSchemes predictor note"
                failures=$((failures + 1))
            fi
            ;;
        bossak)
            if ! grep -Fq "$predictor_note" "$solver_log"; then
                echo "PASS: Matching ddtSchemes NewmarkBeta entry accepted"
            else
                echo "FAIL: The matching ddtSchemes entry was not used"
                failures=$((failures + 1))
            fi
            ;;
    esac
done

# A NewmarkBeta ddtSchemes entry whose coefficients differ from d2dt2Schemes
# must stop with a fatal error, as the two would advance the same stored
# state. Test-fvcD2dt2 calls fvm::d2dt2, which makes the check, on the bossak
# mesh with trapezoidal coefficients in ddtSchemes
mismatch_dir="${REGRESSION_ROOT}/mismatch"
mismatch_log="${mismatch_dir}/log.Test-fvcD2dt2"
echo "============================================================"
echo "cantileverVibration: mismatched NewmarkBeta coefficients"

if [ "$CHECK_ONLY" = false ]; then
    rm -rf "$mismatch_dir"
    mkdir -p "$mismatch_dir/system"
    cp -a "${REGRESSION_ROOT}/bossak/constant" "$mismatch_dir/"
    cp -a "${SCRIPT_DIR}/system/controlDict" \
        "${SCRIPT_DIR}/system/fvSolution.petscSnes" "$mismatch_dir/system/"
    mv "$mismatch_dir/system/fvSolution.petscSnes" \
        "$mismatch_dir/system/fvSolution"
    awk '
        /^ddtSchemes/ {inDdt = 1}
        inDdt && /NewmarkBeta/ {sub(/NewmarkBeta.*;/, "NewmarkBeta 0.25 0.5;")}
        inDdt && /^}/ {inDdt = 0}
        {print}' "${SCRIPT_DIR}/system/fvSchemes.bossak" \
        > "$mismatch_dir/system/fvSchemes"

    if (cd "$mismatch_dir" && Test-fvcD2dt2 > log.Test-fvcD2dt2 2>&1); then
        echo "FAIL: Test-fvcD2dt2 ran with mismatched coefficients"
        failures=$((failures + 1))
    fi
fi

if [[ -f "$mismatch_log" ]] \
    && grep -q 'selects it with different coefficients' "$mismatch_log"
then
    echo "PASS: Mismatched coefficients stop with a fatal error"
else
    echo "FAIL: No mismatched-coefficient error; see ${mismatch_log}"
    failures=$((failures + 1))
fi

# ------------------------------------------------------------
# The velocity-based solid model
# ------------------------------------------------------------
# nonLinearGeometryTotalLagrangianVelocity (./Allrun velocity) solves for the
# velocity with the BDF2 (backward) ddt scheme and evaluates the stress at the
# new time. Its peak tip displacement must lie in the same band as the
# displacement formulations above, and within VELOCITY_REL_TOL of the bdf2
# displacement-based run
VELOCITY_REL_TOL=0.01

run_velocity_test() {
    local case_dir="${REGRESSION_ROOT}/velocity"
    echo "============================================================"
    echo "cantileverVibration: velocity-based solid model (PETSc SNES)"

    if [ "$CHECK_ONLY" = false ]; then
        prepare_case "$case_dir" || return 1
        if ! (cd "$case_dir" && ./Allclean > /dev/null 2>&1 \
            && ./Allrun velocity bdf2 > log.Allrun 2>&1)
        then
            echo "FAIL: Allrun failed; see ${case_dir}/log.Allrun"
            return 1
        fi
    fi

    if solids4Foam::regressionCaseSkipped "${case_dir}/log.Allrun"; then
        echo "SKIP: velocity (tutorial skipped in this environment)"
        return 0
    fi

    local solver_log="${case_dir}/log.solids4Foam"
    if [[ ! -f "$solver_log" ]] \
        || grep -Eq 'FOAM FATAL|^ERROR$|\[stack trace\]' "$solver_log" \
        || ! grep -q '^End' "$solver_log"
    then
        echo "FAIL: velocity: solids4Foam did not complete; see ${solver_log}"
        return 1
    fi

    if ! grep -q 'nonLinearGeometryTotalLagrangianVelocity' "$solver_log"
    then
        echo "FAIL: velocity: the velocity solid model was not selected"
        return 1
    fi

    local disp_file="${case_dir}/postProcessing/0/solidPointDisplacement_pointDisp.dat"
    if [[ ! -s "$disp_file" ]]; then
        echo "FAIL: velocity: missing point displacement output"
        return 1
    fi

    if ! awk -v end="$END_TIME" '
        !/^#/ && NF >= 5 {t = $1; n++}
        END {exit !(n && t >= end - 1e-10)}' "$disp_file"
    then
        echo "FAIL: velocity: displacement history does not reach ${END_TIME} s"
        return 1
    fi

    local peak
    peak=$(awk '!/^#/ && NF >= 5 {if (!n++ || $5 > m) m = $5}
        END {if (n) print m}' "$disp_file")
    if awk -v peak="$peak" -v low="$PEAK_MIN" -v high="$PEAK_MAX" \
        'BEGIN {exit !(peak >= low && peak <= high)}'
    then
        echo "PASS: velocity: peak tip displacement = ${peak} m"
    else
        echo "FAIL: velocity: peak tip displacement = ${peak} m"
        return 1
    fi

    # Compare with the bdf2 peak recorded in the loop above. On
    # foam-extend-4.1 the two histories agree to all printed digits (2.7212 m),
    # as there the backward d2dt2 of the displacement formulation and the
    # BDF2 velocity-displacement update give the same discrete scheme; on
    # OpenFOAM-v2512 they differ by 0.13% (2.72121 vs 2.72472 m)
    if [[ -z "$bdf2_peak" ]]; then
        echo "FAIL: velocity: no bdf2 peak to compare with"
        return 1
    fi
    if awk -v a="$peak" -v b="$bdf2_peak" -v tol="$VELOCITY_REL_TOL" \
        'BEGIN {exit !((a - b)^2 <= (tol*b)^2)}'
    then
        echo "PASS: velocity: peak within ${VELOCITY_REL_TOL} of bdf2 (${peak} vs ${bdf2_peak} m)"
    else
        echo "FAIL: velocity: peak differs from bdf2 (${peak} vs ${bdf2_peak} m)"
        return 1
    fi

    return 0
}

if ! run_velocity_test; then
    failures=$((failures + 1))
fi

# ------------------------------------------------------------
# The velocity-based solid model: time refinement, parallel and restart
# ------------------------------------------------------------
# Short runs from the velocity arm's set-up, all with ASCII output at 14
# digits:
# - time refinement: the tip displacement at VELOCITY_REFINE_END from the
#   velocity and the bdf2 displacement formulations, with VELOCITY_DT and
#   half of it. Both converge to the same solution, so the gap between them
#   must shrink by at least VELOCITY_GAP_RATIO when the time-step is halved.
#   With the load applied suddenly, the tip at this time converges at about
#   first order on these steps for both formulations (v2512: gaps of 0.039
#   and 0.018 m), so this does not measure the order of the scheme;
# - parallel: two subdomains must give the serial D to VELOCITY_FIELD_TOL;
# - restart: a run continued from VELOCITY_RESTART_TIME with 'restart yes'
#   must resume after it, read back the implicit stiffness the uninterrupted
#   run was frozen with, start its first step from the same initial SNES
#   residual and end with the same D, to VELOCITY_FIELD_TOL
VELOCITY_DT=0.005
VELOCITY_REFINE_END=0.1
VELOCITY_GAP_RATIO=1.5
VELOCITY_SHORT_END=0.04
VELOCITY_RESTART_TIME=0.02
VELOCITY_RESTART_FIRST_STEP=0.025
VELOCITY_NORM_TOL=1e-3
VELOCITY_FIELD_TOL=1e-6
VELOCITY_N_PROCS=2

# Set "key value;", the first entry of the key, in a dictionary, whatever
# spaces or tabs separate them; with a fourth argument, add the entry after
# that key when there is none. Fails when there was nothing to set
set_entry() {
    local file="$1" key="$2" value="$3" after="${4:-}" tmp
    tmp=$(mktemp) || return 1
    if ! awk -v key="$key" -v value="$value" -v after="$after" '
        function entryKey(line,    rest, w) {
            rest = line
            sub(/^[ \t]*/, "", rest)
            if (index(rest, ";") == 0) return ""
            split(rest, w, /[ \t;]+/)
            return w[1]
        }
        function indent(line) {
            match(line, /^[ \t]*/)
            return substr(line, 1, RLENGTH)
        }
        {lines[NR] = $0}
        END {
            for (i = 1; i <= NR && !set; i++) {
                if (entryKey(lines[i]) == key) {
                    lines[i] = indent(lines[i]) key " " value ";"
                    set = 1
                }
            }
            for (i = 1; i <= NR && !set && after != ""; i++) {
                if (entryKey(lines[i]) == after) {
                    lines[i] = lines[i] "\n" indent(lines[i]) key " " value ";"
                    set = 1
                }
            }
            for (i = 1; i <= NR; i++) print lines[i]
            exit !set
        }' "$file" > "$tmp"
    then
        rm -f "$tmp"
        echo "FAIL: could not set ${key} in ${file}"
        return 1
    fi
    cat "$tmp" > "$file" && rm -f "$tmp"
}

# Run the velocity arm, or with a fifth argument the petscSnes (bdf2) arm,
# to the given end time with the given time-step, with 'restart yes' and the
# predictor off
run_velocity_short() {
    local case_dir="$1" end="$2" dt="$3" write="$4"
    local approach="${5:-velocity}"
    local dict="${case_dir}/system/controlDict"
    local props="${case_dir}/constant/solidProperties.${approach}"

    prepare_case "$case_dir" || return 1
    set_entry "$dict" endTime "$end" \
        && set_entry "$dict" deltaT "$dt" \
        && set_entry "$dict" writeInterval "$write" \
        && set_entry "$dict" writeFormat ascii \
        && set_entry "$dict" writePrecision 14 \
        && set_entry "$props" restart yes solutionAlgorithm \
        && set_entry "$props" predictor no solutionAlgorithm \
        || return 1

    if ! (cd "$case_dir" && ./Allclean > /dev/null 2>&1 \
        && ./Allrun "$approach" bdf2 > log.Allrun 2>&1) \
        || ! grep -q '^End' "${case_dir}/log.solids4Foam" 2>/dev/null
    then
        echo "FAIL: ${approach} run failed; see ${case_dir}/log.Allrun"
        return 1
    fi
}

# Largest component difference of the internal D of two cases at a time,
# relative to the largest component of the first; fails on a missing field
# or a zero one
compare_d() {
    local label="$1" a="$2/$4/D" b="$3/$4/D" va vb result
    if [[ ! -f "$a" || ! -f "$b" ]] \
        || ! va=$(solids4Foam::internalFieldValues "$a") \
        || ! vb=$(solids4Foam::internalFieldValues "$b")
    then
        echo "FAIL: ${label}: missing D at $4"
        return 1
    fi
    result=$(paste <(echo "$va") <(echo "$vb") | awk -F '\t' '
        function isNumber(v) {
            return v ~ /^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?$/
        }
        NF != 2 || !isNumber($1) || !isNumber($2) {bad = 1}
        {a = ($1 < 0 ? -$1 : $1); if (a > m) m = a
         d = $1 - $2; if (d < 0) d = -d; if (d > e) e = d}
        END {if (!bad && m > 0) printf "%.6g %.6g", e/m, m}')
    if [[ -z "$result" ]]; then
        echo "FAIL: ${label}: the D fields differ in size, are zero or hold" \
            "a value that is not a finite number"
        return 1
    fi
    local rel max
    IFS=' ' read -r rel max <<< "$result"
    if awk -v r="$rel" -v tol="$VELOCITY_FIELD_TOL" 'BEGIN {exit !(r <= tol)}'
    then
        echo "PASS: ${label}: D matches to ${rel} of its largest value ${max}"
    else
        echo "FAIL: ${label}: D differs by ${rel} of its largest value ${max}"
        return 1
    fi
}

# The initial SNES residual of the step at the given time
first_snes_norm() {
    awk -v t="$2" '
        $1 == "Time" && $2 == "=" && NF == 3 {
            d = $3 - t; found = (d*d <= 1e-18*(1 + t*t))
        }
        found && /SNES Function norm/ {print $NF; exit}' "$1"
}

run_velocity_refinement() {
    local root="${REGRESSION_ROOT}/velocityRefinement" dt i approach
    local -a tips=()

    for i in 0 1; do
        dt=$(awk -v d="$VELOCITY_DT" -v i="$i" 'BEGIN {printf "%.10g", d/2^i}')
        for approach in velocity petscSnes; do
            if [ "$CHECK_ONLY" = false ]; then
                run_velocity_short "${root}/${approach}${i}" \
                    "$VELOCITY_REFINE_END" "$dt" "$VELOCITY_REFINE_END" \
                    "$approach" || return 1
            fi
            # The tip at the last sample, which must be at the end time
            tips+=("$(awk -v end="$VELOCITY_REFINE_END" '
                !/^#/ && NF >= 5 {t = $1; m = $5}
                END {if ((t - end)^2 <= 1e-18) print m}' \
                "${root}/${approach}${i}/postProcessing/0/solidPointDisplacement_pointDisp.dat" \
                2>/dev/null)")
        done
    done

    # The gaps between the formulations with VELOCITY_DT and half of it
    local gaps
    gaps=$(awk -v a="${tips[0]}" -v b="${tips[1]}" -v c="${tips[2]}" \
        -v d="${tips[3]}" '
        BEGIN {
            g0 = a - b; g1 = c - d
            if (g0 < 0) g0 = -g0; if (g1 < 0) g1 = -g1
            if (a != "" && b != "" && c != "" && d != "") print g0, g1
        }')
    if [[ -z "$gaps" ]]; then
        echo "FAIL: velocity refinement: tip displacements '${tips[*]}'"
        return 1
    fi
    local gap0 gap1
    IFS=' ' read -r gap0 gap1 <<< "$gaps"

    # On foam-extend-4.1 the two formulations give the same discrete scheme
    # (see the velocity arm above), so there is no gap to shrink
    if awk -v g0="$gap0" -v g1="$gap1" -v a="${tips[0]}" \
        'BEGIN {t = 1e-8*(a < 0 ? -a : a); exit !(g0 <= t && g1 <= t)}'
    then
        echo "PASS: velocity refinement: the formulations agree at both" \
            "time-steps (gaps ${gap0} and ${gap1} m)"
        return 0
    fi

    if awk -v g0="$gap0" -v g1="$gap1" -v r="$VELOCITY_GAP_RATIO" \
        'BEGIN {exit !(g0 > 0 && g1*r <= g0)}'
    then
        echo "PASS: velocity refinement: the gap to bdf2 shrinks from" \
            "${gap0} to ${gap1} m when the time-step is halved"
    else
        echo "FAIL: velocity refinement: the gap to bdf2 goes from" \
            "${gap0} to ${gap1} m when the time-step is halved"
        return 1
    fi
}


run_velocity_parallel() {
    local serial="${REGRESSION_ROOT}/velocitySerial"
    local parallel="${REGRESSION_ROOT}/velocityParallel"

    if [ "$CHECK_ONLY" = false ]; then
        # The serial run of the restart check, with the mesh and the
        # selected dictionaries, run again from 0 on two subdomains
        rm -rf "$parallel" && cp -a "$serial" "$parallel" || return 1
        rm -rf "$parallel"/log.* "${parallel}/postProcessing"
        local dir
        for dir in "$parallel"/[0-9]*; do
            [[ "${dir##*/}" == 0 ]] || rm -rf "$dir"
        done
        cat > "${parallel}/system/decomposeParDict" <<DICT
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      decomposeParDict;
}

numberOfSubdomains ${VELOCITY_N_PROCS};

method          simple;

simpleCoeffs
{
    n           (1 1 ${VELOCITY_N_PROCS});
    delta       0.001;
}
DICT
        if ! (
            cd "$parallel" || exit 1
            set +u
            solids4Foam::runApplication decomposePar > /dev/null \
                && solids4Foam::runParallel solids4Foam > /dev/null \
                && grep -q '^End' log.solids4Foam \
                && solids4Foam::runApplication reconstructPar > /dev/null
        )
        then
            echo "FAIL: velocity parallel: the run failed; see ${parallel}"
            return 1
        fi
    fi

    compare_d "velocity parallel" "$serial" "$parallel" "$VELOCITY_SHORT_END"
}

run_velocity_restart() {
    local full="${REGRESSION_ROOT}/velocitySerial"
    local rest="${REGRESSION_ROOT}/velocityRestart"

    if [ "$CHECK_ONLY" = false ]; then
        # Also the serial run of the parallel check
        run_velocity_short "$full" "$VELOCITY_SHORT_END" "$VELOCITY_DT" \
            "$VELOCITY_DT" || return 1

        rm -rf "$rest" && cp -a "$full" "$rest" || return 1
        rm -rf "$rest"/log.solids4Foam "${rest}/postProcessing"
        local dir name
        for dir in "$rest"/[0-9]*; do
            name="${dir##*/}"
            if awk -v t="$name" -v r="$VELOCITY_RESTART_TIME" \
                'BEGIN {exit !(t > r + 1e-9)}'
            then
                rm -rf "$dir"
            fi
        done
        set_entry "${rest}/system/controlDict" startFrom latestTime \
            || return 1
        if ! (cd "$rest" && solids4Foam > log.solids4Foam 2>&1); then
            echo "FAIL: velocity restart: the restarted run failed; see" \
                "${rest}/log.solids4Foam"
            return 1
        fi
    fi

    local failed=0 first a b
    first=$(awk '$1 == "Time" && $2 == "=" && NF == 3 {print $3; exit}' \
        "${rest}/log.solids4Foam" 2>/dev/null)
    if awk -v a="$first" -v b="$VELOCITY_RESTART_FIRST_STEP" \
        'BEGIN {exit !(a != "" && (a - b)^2 <= 1e-18)}'
    then
        echo "PASS: velocity restart: resumed at ${first}"
    else
        echo "FAIL: velocity restart: resumed at '${first}', not" \
            "${VELOCITY_RESTART_FIRST_STEP}"
        failed=1
    fi

    if grep -q 'Reading impK of the start time' "${rest}/log.solids4Foam" \
        && grep -q 'Reading interpolate(impK) of the start time' \
            "${rest}/log.solids4Foam"
    then
        echo "PASS: velocity restart: read the frozen implicit stiffness"
    else
        echo "FAIL: velocity restart: did not read impK and interpolate(impK)"
        failed=1
    fi

    a=$(first_snes_norm "${full}/log.solids4Foam" \
        "$VELOCITY_RESTART_FIRST_STEP")
    b=$(first_snes_norm "${rest}/log.solids4Foam" \
        "$VELOCITY_RESTART_FIRST_STEP")
    if [[ "$a" =~ ^[0-9.eE+-]+$ && "$b" =~ ^[0-9.eE+-]+$ ]] \
        && awk -v a="$a" -v b="$b" -v tol="$VELOCITY_NORM_TOL" \
            'BEGIN {exit !(a > 0 && (a - b)^2 <= (tol*a)^2)}'
    then
        echo "PASS: velocity restart: initial SNES residual ${b} vs ${a}"
    else
        echo "FAIL: velocity restart: initial SNES residual '${b}' vs '${a}'"
        failed=1
    fi

    compare_d "velocity restart" "$full" "$rest" "$VELOCITY_SHORT_END" \
        || failed=1

    return "$failed"
}

if solids4Foam::regressionCaseSkipped \
    "${REGRESSION_ROOT}/velocity/log.Allrun"
then
    echo "SKIP: velocity refinement, parallel and restart"
else
    run_velocity_refinement || failures=$((failures + 1))
    run_velocity_restart || failures=$((failures + 1))
    run_velocity_parallel || failures=$((failures + 1))
fi

if (( failures == 0 )); then
    echo "Regression test PASSED"
else
    echo "Regression test FAILED (${failures} checks)"
    exit 1
fi
