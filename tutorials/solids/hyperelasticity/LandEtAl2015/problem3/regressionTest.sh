#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"
CASE_DIR="${REGRESSION_ROOT}/main"
SOLIDS4FOAM_SCRIPTS="${SCRIPT_DIR}/../../../../../applications/scripts/solids4FoamScripts.sh"

if [[ -f "${SOLIDS4FOAM_SCRIPTS}" ]]; then
    source "${SOLIDS4FOAM_SCRIPTS}"
fi

# GNU sed, for the in-place edits below
solids4Foam::requireGnuSed

# ============================================================
# Land et al. (2015) problem 3 regression test
#
# The benchmark measures how far a point on the tissue moves under an active
# tension that ramps over the run. What makes this case worth having is that
# it is the only tutorial whose material is anisotropic about a fibre
# direction: the fibre field is built by setFibreField before the solver runs,
# and the constitutive law reads it.
#
# This is the only case that exercises a fibre direction as prescribed state
# of the mechanicalConstitutiveLaw framework, and the only one where a
# composite law adds an active stress to a passive one. It is checked against
# its own reference and against the answer of the removed legacy
# mechanicalModel, which it deliberately does not reproduce exactly.
# ============================================================

MAG_D_MIN=8.0e-4
MAG_D_MAX=9.0e-4

# The final probe |D| of the removed legacy mechanicalModel, from the last
# commit that had it (mcl-stage8-coverage, c3a92b3d), on OpenFOAM.com v2512,
# the one fork this case runs on. See below for why the framework is near it
# rather than on it
REF_MAG_D=8.515121585e-4

ALLRUN_LOGFILE="log.Allrun"
SOLVER_LOGFILE="log.solids4Foam"
DISP_FILE="postProcessing/0/solidPointDisplacement_pointDisp.dat"

echo "============================================================"
echo "Land et al. (2015) problem 3 regression test"
echo "Final probe |D| in [${MAG_D_MIN}, ${MAG_D_MAX}] m"
echo "============================================================"
echo

# The reader of the probe files (probeZ.awk, used by Allrun) on small
# fixtures: the valid files give the final Dz, and an empty, blank, short,
# nonnumeric or malformed file is refused instead of being read as zero
check_probe_reader() {
    local reader="$1" dir name out rc nRead=0 nRefused=0 ok=0
    dir=$(mktemp -d)

    printf '%s\n' '# Time Dx Dy Dz magD' '' '0.5 0 0 0.001 0.001' \
        '1 0 0 0.0027 0.0027' '' > "${dir}/valid"
    printf '1 0 0 -2.5e-3 2.5e-3' > "${dir}/noFinalNewline"
    : > "${dir}/empty"
    printf '# Time Dx Dy Dz magD\n\n\n' > "${dir}/blank"
    printf '1 0 0 0.001 0.001\n2 0 0\n' > "${dir}/shortRow"
    printf '1 0 0 nan nan\n' > "${dir}/nan"
    printf '1 0 0 abc 0.001\n2 0 0 0.002 0.002\n' > "${dir}/malformed"
    printf '1 0 0 0.001 0.001\r\n' > "${dir}/crlf"

    for pair in "valid 3.7000" "noFinalNewline -1.5000"; do
        IFS=' ' read -r name expected <<< "${pair}"
        rc=0
        out=$(awk -v z0=1 -f "${reader}" "${dir}/${name}" 2>/dev/null) || rc=$?
        if (( rc == 0 )) && [[ "${out}" == "${expected}" ]]; then
            nRead=$((nRead + 1))
        else
            echo "FAIL: probeZ.awk read ${name} as '${out}' (exit ${rc}),"\
                "expected ${expected}"
            ok=1
        fi
    done

    for name in empty blank shortRow nan malformed crlf missing; do
        rc=0
        out=$(awk -v z0=1 -f "${reader}" "${dir}/${name}" 2>/dev/null) || rc=$?
        if (( rc != 0 )) && [[ -z "${out}" ]]; then
            nRefused=$((nRefused + 1))
        else
            echo "FAIL: probeZ.awk accepted ${name} as '${out}'"
            ok=1
        fi
    done

    rm -rf "${dir}"

    if (( ok == 0 )); then
        echo "PASS: probe reader: ${nRead} valid files read," \
            "${nRefused} invalid files refused"
    fi

    return ${ok}
}

if ! check_probe_reader "${SCRIPT_DIR}/probeZ.awk"; then
    echo "Regression test FAILED (probe reader)"
    exit 1
fi

# problem1 holds an identical copy of the reader. Alltest runs a copy of
# this case on its own, so problem1 is also looked for in the solids4foam tree
# that provides solids4FoamScripts.sh
OTHER_READER="${SCRIPT_DIR}/../problem1/probeZ.awk"
if [[ ! -f "${OTHER_READER}" ]] \
&& SCRIPTS_PATH=$(command -v solids4FoamScripts.sh 2>/dev/null); then
    OTHER_READER="$(dirname "${SCRIPTS_PATH}")/../../tutorials/solids/"
    OTHER_READER+="hyperelasticity/LandEtAl2015/problem1/probeZ.awk"
fi
if [[ ! -f "${OTHER_READER}" ]]; then
    echo "SKIP: problem1/probeZ.awk is not present to compare"
elif cmp -s "${SCRIPT_DIR}/probeZ.awk" "${OTHER_READER}"; then
    echo "PASS: problem1 and problem3 have the same probeZ.awk"
else
    echo "Regression test FAILED (problem1/probeZ.awk differs from" \
        "problem3/probeZ.awk)"
    exit 1
fi
echo

# Copy the tutorial, without its regression cases, into the empty directory
# $1 and clean the copy: Allrun refuses a case that has already been run, so
# the logs and results of an ordinary tutorial run must not be carried over
copy_clean_case() {
    local dest="$1"
    local item

    for item in "${SCRIPT_DIR}"/*; do
        [[ "$(basename "${item}")" == "regressionTests" ]] && continue
        cp -a "${item}" "${dest}/" || return 1
    done
    ( cd "${dest}" && ./Allclean > /dev/null 2>&1 ) || return 1
}

prepare_case() {
    rm -rf "${CASE_DIR}"
    mkdir -p "${CASE_DIR}"
    copy_clean_case "${CASE_DIR}"
}

prepare_case
"${SOLIDS4FOAM_SED}" -i 's/^writePrecision.*/writePrecision  14;/' "${CASE_DIR}/system/controlDict"
( cd "${CASE_DIR}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 ) || true

if solids4Foam::regressionCaseSkipped "${CASE_DIR}/${ALLRUN_LOGFILE}"; then
    echo "Skipping regression checks because the tutorial skipped here"
    exit 0
fi

# Not a skip. regressionCaseSkipped() above already reports the environments
# this case is not expected to run in - an unsupported fork, or PETSc missing.
# Reaching here without a displacement history means the case was expected to
# run and did not: a failure in meshing, a utility, a dictionary or the solver
# itself. Treating that as a skip passed the whole regression, framework arms
# included, on a machine where everything is installed
if [[ ! -f "${CASE_DIR}/${DISP_FILE}" ]]; then
    echo "FAIL: no displacement history, and the tutorial did not report a skip"
    echo "      (see ${CASE_DIR}/${ALLRUN_LOGFILE})"
    exit 1
fi

failures=0

# The fibre field has to exist and point somewhere, or this case is an
# isotropic one wearing an anisotropic law and the port it exists to check
# would be checked against nothing
if [[ ! -f "${CASE_DIR}/0/f0" ]]; then
    echo "FAIL: setFibreField produced no fibre field"
    failures=$((failures + 1))
# Any component away from zero means a direction was actually set
elif solids4Foam::internalFieldValues "${CASE_DIR}/0/f0" \
    | awk '{v = ($1 < 0 ? -$1 : $1); if (v > 1e-8) set = 1} END {exit !set}'
then
    echo "PASS: the fibre field is set"
else
    echo "FAIL: the fibre field is everywhere zero"
    failures=$((failures + 1))
fi

magD=$(awk 'END {print $5}' "${CASE_DIR}/${DISP_FILE}")

if [[ -z "${magD}" ]]; then
    echo "FAIL: could not read the final probe displacement"
    failures=$((failures + 1))
elif awk "BEGIN {exit !(${magD} >= ${MAG_D_MIN} && ${magD} <= ${MAG_D_MAX})}"; then
    printf "PASS: final probe |D| = %.6g\n" "${magD}"
else
    printf "FAIL: final probe |D| = %.6g\n" "${magD}"
    failures=$((failures + 1))
fi

# ------------------------------------------------------------
# The displacement formulation against its reference and the legacy model
# ------------------------------------------------------------
check_displacement_formulation() {
    if ! grep -q "Selecting mechanical constitutive law" \
        "${CASE_DIR}/${SOLVER_LOGFILE}"
    then
        echo "FAIL: the case constructed no mechanical constitutive law"
        return 1
    fi

    # The framework laws' own checks, which include the one that matters for
    # this case: a law declaring it can separate its isochoric stress from its
    # volumetric response is taken at its word by any mixed formulation, and
    # this is what tests the word. GuccioneElastic declares it
    local testApp=0
    solids4Foam::requireTestApp Test-mechanicalConstitutiveLaw || testApp=$?

    # A failure in CI, where the application is always built
    if (( testApp == 2 )); then
        return 1
    fi

    if (( testApp == 0 )); then
        if ( cd "${CASE_DIR}" && Test-mechanicalConstitutiveLaw > log.unit 2>&1 )
        then
            # This law's split is honest but not dilation invariant: the
            # active tension is a Cauchy stress that is not derived from any
            # potential, and it scales with a superposed dilation. So the
            # check that would otherwise apply is deliberately not applied,
            # and what is asserted is that it said so for that reason rather
            # than quietly not running. GuccioneElastic's own split is
            # checked where it is used on its own
            if grep -q "not derived from a potential" "${CASE_DIR}/log.unit"
            then
                echo "PASS: the split check correctly stood aside"
            else
                echo "FAIL: the split check did not report why it stood aside"
                return 1
            fi
        else
            echo "FAIL: the law checks did not pass"
            grep -m2 "FAIL:" "${CASE_DIR}/log.unit" || true
            return 1
        fi
    fi

    local b="${magD}"

    # The framework does NOT reproduce legacy here, deliberately, and this is
    # the one place in the suite where that is true.
    #
    # The legacy GuccioneElastic built Q from the full Green-Lagrange strain,
    # so its energy was coupled: the deviatoric stress varied with volume
    # change. The ported law builds Q from the isochoric strain, so shape and
    # volume are separate, which is what lets a mixed displacement-pressure
    # formulation replace the volumetric part and still describe the same
    # material. Both reduce to the published model in the incompressible limit
    # it was defined for; away from that limit they are different materials and
    # the difference here is 4e-4.
    #
    # So this checks two things instead of one: that the framework value has
    # not drifted, and that it stays near legacy - near enough that the two are
    # recognisably the same problem, far enough that the reformulation is
    # visible rather than lost
    local ref=8.5119442158e-4

    if ! awk "BEGIN {exit !((${b} - ${ref})^2 <= (1e-6*${ref})^2)}"; then
        printf "FAIL: moved from the reference (%.10g vs %.10g)\n" \
            "${b}" "${ref}"
        return 1
    fi
    printf "PASS: matches the reference (%.10g)\n" "${b}"

    if awk "BEGIN {exit !((${REF_MAG_D} - ${b})^2 <= (1e-3*${REF_MAG_D})^2)}"
    then
        printf "PASS: near the reference, differing by the reformulation (%.10g vs %.10g)\n" \
            "${b}" "${REF_MAG_D}"
        return 0
    fi

    printf "FAIL: differs from the reference by more than the reformulation explains (%.10g vs %.10g)\n" \
        "${b}" "${REF_MAG_D}"
    return 1
}

if [[ -n "${magD}" ]] && ! check_displacement_formulation; then
    failures=$((failures + 1))
fi

# ------------------------------------------------------------
# The mixed displacement-pressure arm, on the framework
# ------------------------------------------------------------
# This is the arm the volumetric split exists for. It checks that the framework
# follows the declared split path, uses the deviatoric implicit stiffness, and
# retains its established result. It deliberately does not compare against a
# legacy mixed arm: the old and new Guccione implementations differ, so that
# comparison would not isolate the effect of the split.
run_mixed_framework() {
    local d="${REGRESSION_ROOT}/pressure"

    rm -rf "${d}"; mkdir -p "${d}"
    copy_clean_case "${d}" || return 1
    "${SOLIDS4FOAM_SED}" -i 's/^writePrecision.*/writePrecision  14;/' "${d}/system/controlDict"

    ( cd "${d}" && ./Allrun pressure > "${ALLRUN_LOGFILE}" 2>&1 ) || true

    if solids4Foam::regressionCaseSkipped "${d}/${ALLRUN_LOGFILE}"; then
        echo "SKIP: mixed framework arm (the tutorial skipped here)"
        return 0
    fi

    if ! grep -q "Selecting mechanical constitutive law" \
        "${d}/${SOLVER_LOGFILE}"
    then
        echo "FAIL: the mixed arm constructed no mechanical constitutive law"
        return 1
    fi

    # The implicit stiffness must be the deviatoric surrogate. With the full
    # one the bulk modulus - a near-incompressibility penalty two orders above
    # the shear modulus here - makes the Laplacian surrogate so stiff that the
    # linear solve does not converge at all, which is what used to happen
    if ! grep -q "scalarDeviatoric" "${d}/${SOLVER_LOGFILE}"; then
        echo "FAIL: the mixed arm did not ask for a deviatoric implicit stiffness"
        return 1
    fi
    # The run has to have finished. Checking only the last line of the
    # displacement history does not: a solver that stopped early still leaves
    # a last line, and the reference would be compared against whatever time
    # it reached. So the end time is required explicitly, and the solver must
    # not have reported a convergence failure
    if ! grep -q "^End" "${d}/${SOLVER_LOGFILE}"; then
        echo "FAIL: the mixed arm did not run to completion"
        return 1
    fi

    # Linear DIVERGED_ITS messages are allowed inside a converged Newton solve;
    # only the nonlinear outcome and normal solver end matter.
    if grep -qE "Nonlinear solve did not converge|SNES convergence error" \
        "${d}/${SOLVER_LOGFILE}"
    then
        echo "FAIL: the mixed arm did not converge"
        return 1
    fi

    local m t
    m=$(awk 'END {print $5}' "${d}/${DISP_FILE}" 2>/dev/null)
    t=$(awk 'END {print $1}' "${d}/${DISP_FILE}" 2>/dev/null)

    if [[ -z "${m}" ]]; then
        echo "FAIL: the mixed arm produced no displacement history"
        return 1
    fi

    if ! awk "BEGIN {exit !((${t} - 1.0)^2 <= 1e-12)}"; then
        printf "FAIL: the mixed arm stopped at t = %s, not the end time\n" \
            "${t}"
        return 1
    fi
    echo "PASS: the mixed arm solved a pressure on the framework"

    local mref=1.15475e-3

    if ! awk "BEGIN {exit !((${m} - ${mref})^2 <= (2e-3*${mref})^2)}"; then
        printf "FAIL: mixed arm moved from its reference (%.10g vs %.10g)\n" \
            "${mref}" "${m}"
        return 1
    fi
    printf "PASS: mixed arm matches its reference (%.10g)\n" "${m}"

    return 0
}

if ! run_mixed_framework; then
    failures=$((failures + 1))
fi

# ------------------------------------------------------------
# The mixed arm restarted
# ------------------------------------------------------------
# nonLinearGeometryTotalLagrangianTotalDisplacement with a pressure, run for
# three steps, with the predictor off, and continued from the second, so it
# restarts from a non-zero displacement and pressure with two old times for
# the backward scheme. See solids4Foam::checkSnesRestart for what is compared
RESTART_WRITE_TIME=0.02
RESTART_END_TIME=0.03
RESTART_NORM_TOL=1e-3
# The fields may differ by what the nonlinear solve leaves: snes_rtol is
# 1e-6 here, and on Linux CI the final D of a restart differed by 1.3e-6 of
# its largest value. RESTART_FIELD_TOL is ten times the SNES relative
# tolerance; a restart that starts from the wrong state differs by O(1e-2)
RESTART_FIELD_TOL=1e-5

run_mixed_restart() {
    local full="${REGRESSION_ROOT}/pressureRestartFull"
    local rest="${REGRESSION_ROOT}/pressureRestart"
    local dict="${full}/system/controlDict"
    local props="${full}/constant/solidProperties.pressure"

    # Called under 'if !', where set -e does not apply: every step returns on
    # failure. Cleaned first: a copied solver log would stop the solver from
    # being run
    rm -rf "${full}" && mkdir -p "${full}" || return 1
    copy_clean_case "${full}" || return 1

    solids4Foam::setDictEntry "${dict}" endTime "${RESTART_END_TIME}" \
        && solids4Foam::setDictEntry "${dict}" writeInterval 0.01 \
        && solids4Foam::setDictEntry "${dict}" writeFormat ascii \
        && solids4Foam::setDictEntry "${dict}" writePrecision 14 \
        && solids4Foam::setDictEntry "${props}" restart yes \
            solutionAlgorithm \
        && solids4Foam::setDictEntry "${props}" predictor no \
            solutionAlgorithm \
        || return 1

    ( cd "${full}" && ./Allrun pressure > "${ALLRUN_LOGFILE}" 2>&1 ) || true

    if solids4Foam::regressionCaseSkipped "${full}/${ALLRUN_LOGFILE}"; then
        echo "SKIP: mixed restart (the tutorial skipped here)"
        return 0
    fi

    if ! grep -q "^End" "${full}/${SOLVER_LOGFILE}" 2>/dev/null; then
        echo "FAIL: mixed restart: the uninterrupted run failed"
        return 1
    fi

    solids4Foam::restartCase "${full}" "${rest}" "${RESTART_WRITE_TIME}" \
        || return 1

    local nfailed=0
    solids4Foam::checkSnesRestart "mixed restart" "${full}" "${rest}" \
        "${RESTART_WRITE_TIME}" "${RESTART_END_TIME}" "${RESTART_END_TIME}" \
        "${RESTART_NORM_TOL}" "${RESTART_FIELD_TOL}" D p || nfailed=$?

    return "${nfailed}"
}

if ! run_mixed_restart; then
    failures=$((failures + 1))
fi

# ------------------------------------------------------------
# The active tension from a field
# ------------------------------------------------------------
# Every tutorial gives electroMechanicalLaw a constant activeTension, so this
# is the only run of the field path: the constant and rampTime are removed,
# which turns activeTensionFromField on by default, and Ta is read through
# inputCaseDirectories from a side case holding the same ramp at every time
# step. The case is dynamic, so only an identical load history gives the
# same answer, and the final probe |D| must then match the constant run
run_field_framework() {
    local d="${REGRESSION_ROOT}/field"

    rm -rf "${d}"; mkdir -p "${d}"
    copy_clean_case "${d}" || return 1
    "${SOLIDS4FOAM_SED}" -i 's/^writePrecision.*/writePrecision  14;/' "${d}/system/controlDict"

    # Drop the constant and its ramp, and name the side case for Ta
    "${SOLIDS4FOAM_SED}" -i \
        -e '/^ *activeTension /d' \
        -e '/^ *rampTime /d' \
        -e 's/^\( *\)passiveMechanicalLaw$/\1inputCaseDirectories { Ta "TaCase"; }\n\1passiveMechanicalLaw/' \
        "${d}/constant/mechanicalProperties"

    # The side case shares the mesh and settings, and holds Ta = 60 kPa*t
    # at every time step, as the constant 60 kPa ramped over 1 s
    mkdir -p "${d}/TaCase/constant"
    ln -s ../system "${d}/TaCase/system"
    ln -s ../../constant/polyMesh "${d}/TaCase/constant/polyMesh"
    local i t
    for (( i = 0; i <= 100; i++ )); do
        t=$(awk "BEGIN {printf \"%g\", ${i}/100}")
        mkdir -p "${d}/TaCase/${t}"
        cat > "${d}/TaCase/${t}/Ta" <<EOF
FoamFile
{
    version     2.0;
    format      ascii;
    class       volScalarField;
    object      Ta;
}
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform $(awk "BEGIN {printf \"%.17g\", 60.0e3*${i}/100}");
boundaryField
{
    ".*"
    {
        type            calculated;
        value           \$internalField;
    }
}
EOF
    done

    ( cd "${d}" && ./Allrun > "${ALLRUN_LOGFILE}" 2>&1 ) || true

    if solids4Foam::regressionCaseSkipped "${d}/${ALLRUN_LOGFILE}"; then
        echo "SKIP: field arm (the tutorial skipped here)"
        return 0
    fi

    if ! grep -q "from field Ta" "${d}/${SOLVER_LOGFILE}"; then
        echo "FAIL: the field arm did not read the active tension from Ta"
        return 1
    fi

    if ! grep -q "^End" "${d}/${SOLVER_LOGFILE}"; then
        echo "FAIL: the field arm did not run to completion"
        return 1
    fi

    local m
    m=$(awk 'END {print $5}' "${d}/${DISP_FILE}" 2>/dev/null)

    if [[ -z "${m}" ]]; then
        echo "FAIL: the field arm produced no displacement history"
        return 1
    fi

    if ! awk "BEGIN {exit !((${m} - ${magD})^2 <= (1e-6*${magD})^2)}"; then
        printf "FAIL: field arm differs from the constant run (%.10g vs %.10g)\n" \
            "${m}" "${magD}"
        return 1
    fi
    printf "PASS: field arm matches the constant run (%.10g)\n" "${m}"

    return 0
}

if [[ -n "${magD}" ]] && ! run_field_framework; then
    failures=$((failures + 1))
fi

# ------------------------------------------------------------
# The published mixed configuration (./Allrun petscSnesPressure)
# ------------------------------------------------------------
# The analytic fibre definition of the benchmark (setFibreField, method
# analyticLand2015), a bulk modulus of 160 MPa, quasi-static load steps, the
# mixed formulation and the generalised even-order Laplacian pressure
# stabilisation with m = 2. To keep the test quick, it runs the first 10 of
# the 100 load steps (endTime 0.1, 16 s against 104 s for the full run). There
# the apices of the default mesh (1 620 cells) have moved up by 1.49751 mm
# (endocardium) and 1.30615 mm (epicardium) (OpenFOAM v2512 Linux, with
# PETSc). Every load step must converge with no failed linear solve, and both
# apex displacements must stay within 0.2 % of the recorded values, as for the
# other mixed arms. The full run, ./Allrun petscSnesPressure, gives the apices
# quoted in the README
PUBLISHED_END_TIME=0.1
ENDO_APEX_DZ_REF=1.49751
EPI_APEX_DZ_REF=1.30615
APEX_REL_TOL=2e-3

# The transmural coordinate t of every cell must be the root of the ellipsoid
# equation g(C, t) = 0 of setFibreField's analyticLand2015 method, in [0, 1],
# with no point clamped to a surface. Unlike the tangency of the fibres, which
# holds by construction for any t, this checks t itself. Prints the largest
# |g| and returns nonzero on failure
check_analytic_t() {
    local d="$1"
    local dict="${d}/system/setFibreFieldDict"

    ( cd "${d}" && postProcess -func writeCellCentres -time 0 \
        > log.writeCellCentres 2>&1 ) || return 1
    [[ -f "${d}/0/C" && -f "${d}/0/t" ]] || return 1

    local nClamped
    nClamped=$(awk -F': ' '/points clamped to a surface/ {print $2}' \
        "${d}/log.setFibreField")
    [[ "${nClamped}" == "0" ]] || return 1

    awk -v dict="${dict}" '
        BEGIN {
            while ((getline line < dict) > 0) {
                n = split(line, w, /[ \t;]+/)
                if (w[1] ~ /^r(Short|Long)(Endo|Epi)$/) r[w[1]] = w[2] + 0
            }
            if (!(r["rShortEndo"] > 0 && r["rShortEpi"] > 0 \
                && r["rLongEndo"] > 0 && r["rLongEpi"] > 0)) exit 2
        }
        FNR == 1 { file++; state = 0; k = 0 }
        state == 0 && /^internalField/ { state = 1; next }
        state == 1 && /^\(/ { state = 2; next }
        state == 2 && /^\)/ { state = 3; next }
        state == 2 {
            k++
            if (file == 1) {
                gsub(/[()]/, "")
                x[k] = $1; y[k] = $2; z[k] = $3
            } else {
                t[k] = $1 + 0
            }
            nCells[file] = k
        }
        END {
            if (nCells[1] < 1 || nCells[1] != nCells[2]) exit 2
            maxG = 0
            for (i = 1; i <= nCells[1]; i++) {
                if (t[i] < 0 || t[i] > 1) exit 1
                rs = r["rShortEndo"] + (r["rShortEpi"] - r["rShortEndo"])*t[i]
                rl = r["rLongEndo"] + (r["rLongEpi"] - r["rLongEndo"])*t[i]
                g = (x[i]^2 + y[i]^2)/rs^2 + z[i]^2/rl^2 - 1
                if (g < 0) g = -g
                if (g > maxG) maxG = g
            }
            printf "%.3g\n", maxG
            exit !(maxG <= 1e-9)
        }
    ' "${d}/0/C" "${d}/0/t"
}

run_published_mixed() {
    local d="${REGRESSION_ROOT}/petscSnesPressure"

    rm -rf "${d}"; mkdir -p "${d}"
    copy_clean_case "${d}" || return 1
    "${SOLIDS4FOAM_SED}" -i 's/^writePrecision.*/writePrecision  14;/' \
        "${d}/system/controlDict.petscSnesPressure"
    solids4Foam::setDictEntry "${d}/system/controlDict.petscSnesPressure" \
        endTime "${PUBLISHED_END_TIME}"

    ( cd "${d}" && ./Allrun petscSnesPressure > "${ALLRUN_LOGFILE}" 2>&1 ) || true

    if solids4Foam::regressionCaseSkipped "${d}/${ALLRUN_LOGFILE}"; then
        echo "SKIP: published mixed arm (the tutorial skipped here)"
        return 0
    fi

    # The fibre field must be the analytic one, a unit vector tangent to the
    # ellipsoids
    if ! grep -q "Analytic Land et al. (2015) fibre field" \
        "${d}/log.setFibreField" 2>/dev/null
    then
        echo "FAIL: the published mixed arm did not use the analytic fibre field"
        return 1
    fi
    local fn
    fn=$(awk -F'= ' '/max \|f \. n\|/ {print $2}' "${d}/log.setFibreField")
    if [[ -z "${fn}" ]] || ! awk "BEGIN {exit !(${fn} <= 1e-12)}"; then
        echo "FAIL: the analytic fibres are not tangent to the ellipsoids (${fn})"
        return 1
    fi
    echo "PASS: analytic fibre field (max |f . n| = ${fn})"

    local maxG
    if ! maxG=$(check_analytic_t "${d}"); then
        echo "FAIL: t is not the root of the ellipsoid equation in [0, 1]," \
            "or a point was clamped (max |g(C, t)| = ${maxG:-unknown})"
        return 1
    fi
    echo "PASS: t is the ellipsoid root in every cell (max |g| = ${maxG})"

    if ! grep -q "Mixed system pressure scale (volume average of impK)" \
        "${d}/${SOLVER_LOGFILE}"
    then
        echo "FAIL: the published mixed arm did not scale the mixed system"
        return 1
    fi

    if ! grep -q "^End" "${d}/${SOLVER_LOGFILE}"; then
        echo "FAIL: the published mixed arm did not run to completion"
        return 1
    fi

    # Every load step converged, and no linear solve failed
    if grep -qE "Nonlinear solve did not converge|SNES convergence error" \
        "${d}/${SOLVER_LOGFILE}"
    then
        echo "FAIL: a load step of the published mixed arm did not converge"
        return 1
    fi
    local nfail
    nfail=$(grep -c "Linear solve did not converge" "${d}/${SOLVER_LOGFILE}" || true)
    if (( nfail > 0 )); then
        echo "FAIL: ${nfail} failed linear solve(s) in the published mixed arm"
        return 1
    fi
    echo "PASS: every load step converged, with no failed linear solve"

    # The apex probes, read as Allrun reads them
    local endoZ epiZ ok=0 entry name z z0 ref val
    local probe="${d}/postProcessing/0/solidPointDisplacement"
    if ! endoZ=$(awk -v z0=-17 -f "${d}/probeZ.awk" "${probe}_endoApex.dat") \
    || ! epiZ=$(awk -v z0=-20 -f "${d}/probeZ.awk" "${probe}_epiApex.dat")
    then
        echo "FAIL: missing or unreadable apex displacement history"
        return 1
    fi
    # The apex displacements, from the deformed z and the initial z
    for entry in "endocardial ${endoZ} -17 ${ENDO_APEX_DZ_REF}" \
                 "epicardial ${epiZ} -20 ${EPI_APEX_DZ_REF}"; do
        IFS=' ' read -r name z z0 ref <<< "${entry}"
        val=$(awk "BEGIN {printf \"%.5f\", ${z} - (${z0})}")
        if awk "BEGIN {exit !((${val} - ${ref})^2 <= (${APEX_REL_TOL}*${ref})^2)}"
        then
            printf "PASS: %s apex displacement at t = %s: %s mm" \
                "${name}" "${PUBLISHED_END_TIME}" "${val}"
            printf " (reference %s mm)\n" "${ref}"
        else
            printf "FAIL: %s apex displacement at t = %s: %s mm" \
                "${name}" "${PUBLISHED_END_TIME}" "${val}"
            printf " (reference %s mm)\n" "${ref}"
            ok=1
        fi
    done

    # The mid-wall line was sampled
    if ! ls "${d}"/postProcessing/sampleMidLine/*/midLine_D.xy > /dev/null 2>&1
    then
        echo "FAIL: the mid-wall line was not sampled"
        return 1
    fi

    return ${ok}
}

if ! run_published_mixed; then
    failures=$((failures + 1))
fi

# ------------------------------------------------------------
# A failed step of the published mixed configuration
# ------------------------------------------------------------
# With an epicardial radius smaller than the endocardial one, setFibreField
# refuses the dictionary. ./Allrun petscSnesPressure must then exit nonzero,
# name setFibreField, and neither launch the solver nor post-process
run_published_mixed_failure() {
    local d="${REGRESSION_ROOT}/petscSnesPressureFailure"

    rm -rf "${d}"; mkdir -p "${d}"
    copy_clean_case "${d}" || return 1
    "${SOLIDS4FOAM_SED}" -i 's/^\( *rShortEpi \+\).*/\10.005;/' \
        "${d}/system/setFibreFieldDict.petscSnesPressure"

    local rc=0
    ( cd "${d}" && ./Allrun petscSnesPressure > "${ALLRUN_LOGFILE}" 2>&1 ) \
        || rc=$?

    if solids4Foam::regressionCaseSkipped "${d}/${ALLRUN_LOGFILE}"; then
        echo "SKIP: published mixed failure arm (the tutorial skipped here)"
        return 0
    fi

    local ok=0
    if (( rc == 0 )); then
        echo "FAIL: ./Allrun petscSnesPressure exited 0 after setFibreField" \
            "failed"
        ok=1
    fi
    if ! grep -q "^setFibreField failed" "${d}/${ALLRUN_LOGFILE}"; then
        echo "FAIL: ./Allrun petscSnesPressure did not name setFibreField"
        ok=1
    fi
    if [[ -e "${d}/${SOLVER_LOGFILE}" ]] \
    || grep -q "Running solids4Foam" "${d}/${ALLRUN_LOGFILE}"
    then
        echo "FAIL: the solver was launched after setFibreField failed"
        ok=1
    fi
    if grep -q "Deformed endocardial apex" "${d}/${ALLRUN_LOGFILE}" \
    || [[ -e "${d}/postProcessing" || -e "${d}/log.postProcess" ]]
    then
        echo "FAIL: a failed run was post-processed"
        ok=1
    fi
    if (( ok == 0 )); then
        printf "PASS: failed setFibreField stops ./Allrun (exit %d): %s\n" \
            "${rc}" "$(grep "^setFibreField failed" "${d}/${ALLRUN_LOGFILE}")"
    fi

    return ${ok}
}

if ! run_published_mixed_failure; then
    failures=$((failures + 1))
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
