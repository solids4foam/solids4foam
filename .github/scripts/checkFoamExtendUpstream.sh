#!/bin/bash
# Judge the results of ./Alltest on foam-extend-4.1-upstream, a later foam-extend
# source than the v4.1 release: see .docker/base/README.md. Run in the solids4foam
# directory after Alltest, which must have run with S4F_FAILED_RUNS and
# S4F_TEST_RESULTS set to failedRuns and testResults in that directory. The exit
# code is 0 only if every test passed, except
# the expected failures below, and no program ended with an unexpected non-zero
# exit code.
#
# foam-extend deletes the mesh objects in the destructor of its polyMesh, where
# it calls a function of an fvMesh that no longer exists. solids4foam deletes
# them before, but foam-extend's own "sample" utility does not, and ends with a
# segmentation fault after it has written its results and "End".

# The regression tests that fail because Allrun or regressionTest.sh stops at
# the exit code of sample. Remove a case when this script reports that it passes
EXPECTED_FAILURES=(
    "solids/hyperelasticity/cylindricalPressureVessel"
    "solids/linearElasticity/pressurisedCylinder"
    "solids/multiMaterial/layeredPipeShear"
)

# The runs that a test starts to check that they stop with a FOAM FATAL error
EXPECTED_STOPS=(
    "solids/elastoplasticity/perforatedPlate/regressionTests/parallelNoTimeState"
    "solids/linearElasticity/patchTest/regressionTests/notFiniteResidual"
    "solids/linearElasticity/patchTest/regressionTests/notFiniteSolution"
    "solids/multiMaterial/layeredPipe/regressionTests/oneCellThick"
)

REGRESSION=tutorialsTest-regression
SMOKE=tutorialsTest
FAILED_RUNS=failedRuns
TEST_RESULTS=testResults

nErrors=0

error()
{
    echo "::error::$*"
    nErrors=$((nErrors + 1))
}

# Print "<kind> <log>" for the programs that ended with a non-zero exit code
# below the given directories. The kind is "end" for a crash after the program
# had printed End, "fatal" for a FOAM FATAL error, and "run" otherwise. The runs
# are those that runApplication and runParallel recorded in FAILED_RUNS, and
# those whose logs still exist and hold a message of mpirun
failed_runs()
{
    {
        for dir in "$@"
        do
            sed -n -E "s#^([a-z]+) [0-9]+ ${PWD}/(${dir}/.*)#\\1 \\2#p" \
                "${FAILED_RUNS}"
        done

        find "$@" -type f -name 'log.*' ! -name 'log.Allrun*' -exec awk '
            function report()
            {
                if (error)
                {
                    print (fatal ? "fatal" : ended ? "end" : "run"), file
                }
            }
            FNR == 1 { report(); file = FILENAME; ended = fatal = error = 0 }
            /^[[:space:]]*End[[:space:]]*$/ { ended = 1 }
            /FOAM FATAL/ { fatal = 1 }
            /^ERROR$|exited on signal|non-zero exit code|MPI_ABORT was invoked/ {
                error = 1
            }
            END { report() }
        ' {} +
    } | sort -u
}

# Is the crash of sample at its end the only reason that the test failed?
only_sample_failed()
{
    local runs dir="${REGRESSION}/$1" log="${REGRESSION}/${1//\//_}.log"
    mkdir -p "${dir}"
    runs="$(failed_runs "${dir}")"

    [[ -n "${runs}" ]] \
        && ! grep -qv '^end .*/log\.sample[^/]*$' <<< "${runs}" \
        && ! grep -E '^[[:space:]]*FAIL' "${log}" \
            | grep -qv 'step of Allrun failed'
}

# is_in <value> <list>
is_in()
{
    local value="$1" item
    shift
    for item in "$@"
    do
        [[ "${item}" == "${value}" ]] && return 0
    done
    return 1
}


# Alltest writes TEST_RESULTS when it has finished all the tests. FAILED_RUNS
# exists if any program failed, and some do so on purpose

for file in "${TEST_RESULTS}" "${FAILED_RUNS}"
do
    if [[ ! -s "${file}" ]]
    then
        error "${file} does not exist: Alltest did not finish, or was run" \
            "without the variable for this file"
        touch "${file}"
    fi
done


# The tests that failed

while IFS=$'\t' read -r kind result text
do
    testCase="${text%%: *}"

    if [[ "${kind}" == regression ]] \
        && is_in "${testCase}" "${EXPECTED_FAILURES[@]}"
    then
        if [[ "${result}" != FAIL ]]
        then
            echo "::warning::${testCase} no longer fails (${result}): remove" \
                "it from EXPECTED_FAILURES in ${BASH_SOURCE[0]}"
            continue
        elif only_sample_failed "${testCase}"
        then
            echo "Expected failure: ${testCase}: only sample crashed, at its" \
                "end"
            continue
        fi
    fi

    if [[ "${result}" == FAIL ]]
    then
        error "${kind} test failed: ${text}"
    fi
done < "${TEST_RESULTS}"


# The programs that ended with a non-zero exit code, also in tests that passed

nSample=0
while read -r kind log
do
    dir="${log%/*}"
    if [[ "${kind}" == end && "${log##*/}" == log.sample* ]]
    then
        nSample=$((nSample + 1))
    elif [[ "${kind}" == end ]]
    then
        error "Non-zero exit code at the end of a run: ${log}"
    elif [[ "${kind}" == fatal ]] \
        && is_in "${dir#"${REGRESSION}"/}" "${EXPECTED_STOPS[@]}"
    then
        echo "Expected stop: ${log}"
    else
        error "Non-zero exit code: ${log}"
    fi
done < <(failed_runs "${REGRESSION}" "${SMOKE}")

# Those that a script runs without runApplication: the shell reports a crash
while read -r n file
do
    error "The shell reports ${n} crashes in ${file}"
done < <(
    grep -rE --include='*.log' --include='log.Allrun*' \
        'Segmentation fault|Bus error' "${REGRESSION}" "${SMOKE}" \
        | grep -v 'solids4FoamScripts.sh: line' | cut -d: -f1 | sort | uniq -c
)

if (( nSample > 0 ))
then
    echo "sample crashed at its end, as expected, in ${nSample} runs"
else
    echo "::warning::sample no longer crashes at its end: remove its" \
        "exception from ${BASH_SOURCE[0]}"
fi

if (( nErrors > 0 ))
then
    echo "FAILED: ${nErrors} errors"
    exit 1
fi

echo "PASSED"
