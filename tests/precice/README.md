# preCICE coupling tests

solids4foam can be coupled to OpenFOAM fluid solvers, and to other solvers,
through [preCICE](https://precice.org). The coupling is provided by the generic
[OpenFOAM preCICE adapter](https://github.com/precice/openfoam-adapter), loaded
as a function object; there is no preCICE code in solids4foam itself.

The cases that exercise this live upstream in
[precice/tutorials](https://github.com/precice/tutorials), not in this
repository. The tests here clone that repository at a pinned commit, run the
registered participant combinations, and compare the results against stored
reference values.

The preCICE team already run these cases in their own system tests, but those
pin a *released* solids4foam Docker image, so they cannot catch a regression
introduced on a branch. These tests are deliberate redundancy on top of that,
giving per-branch coverage ahead of a release.

## Running locally

You need preCICE and the OpenFOAM preCICE adapter installed, with
`libpreciceAdapterFunctionObject.so` in `$FOAM_USER_LIBBIN`. See the
[preCICE quickstart](https://precice.org/quickstart.html) and the
[adapter documentation](https://precice.org/adapter-openfoam-overview.html).

```bash
./tests/precice/Alltest-precice              # all registered cases
./tests/precice/Alltest-precice perpendicular-flap   # one case
./tests/precice/Alltest-precice --keep       # reuse an existing tutorials clone
```

If preCICE or the adapter is missing, the script prints a message and exits
successfully, so it is safe to run anywhere.

The tutorials clone and all logs are written to `../tutorialsTest-precice`,
alongside the `../tutorialsTest` and `../tutorialsTest-regression` directories
used by the other test scripts.

## Running in CI

`.github/workflows/preciceTest.yml` builds preCICE, the adapter and solids4foam
in a container, then runs `Alltest-precice`. Building solids4foam dominates the
run time, so the job does not run on every pull request. It runs:

- always, for pull requests targeting `master`, which precede a release;
- on any pull request carrying the `test-precice` label — remove and re-add the
  label to trigger it again, the same convention the preCICE adapter
  repositories use with their `trigger-system-tests` label;
- manually, via `gh workflow run preciceTest.yml --ref <branch>`, once the
  workflow has reached `master` (GitHub only offers manual runs of workflows
  present on the default branch).

preCICE is built from source, without PETSc and without its tests, and the
build is cached by `PRECICE_VERSION`. GitHub scopes caches made on a pull
request to that pull request, so the cache saves the build on re-runs and
label re-triggers rather than across pull requests.

## Layout

```text
tests/precice/
  Alltest-precice          driver
  generateReferences.sh    prints the values the checks compare against
  versions.txt             pinned preCICE, adapter and tutorials versions
  <case>/caseSetup         which tutorial and participants this case runs, and
                           any changes the upstream case needs
  <case>/regressionTest.sh the checks, with reference values and tolerances
```

Every immediate subdirectory containing a `caseSetup` is a registered case, so
the driver needs no central list.

## Adapting an upstream case

The pinned upstream case may contain entries that the solids4foam version under
test does not accept. A `caseSetup` can define an `adaptCase` function, which
the driver calls with the path of the tutorial directory before it starts the
participants. The changes are made in the clone only.

`perpendicular-flap` uses this to replace `solutionTolerance` and
`alternativeTolerance` in `solid-solids4foam/constant/solidProperties`, which
`linearGeometryTotalDisplacement` rejects, with `rTol 1e-06`, `aTol 1e-50` and
`sTol 1e-10`. These are the defaults of the model, written out so that the
reference values do not depend on the defaults.

An `adaptCase` function should fail, with a message, when the entries it
replaces are missing. Upstream changes arrive only when `TUTORIALS_REF` is
bumped, so this shows at that point that the function is out of date and has to
be removed or updated. If upstream sets its own tolerances by then, check
whether the reference values still apply.

## Adding a case

When a solids4foam participant lands in another upstream preCICE tutorial:

1. bump `TUTORIALS_REF` in `versions.txt` to a commit containing it;
2. add `tests/precice/<tutorial>/caseSetup`, declaring `TUTORIAL`,
   `PARTICIPANTS`, `MAX_TIME` and `TIMEOUT`;
3. add `tests/precice/<tutorial>/regressionTest.sh`, following
   `perpendicular-flap/regressionTest.sh`;
4. generate and commit its reference values, as below.

Choose `MAX_TIME` so that the truncated run still spans behaviour worth
checking. For `perpendicular-flap`, 1.0 s covers the first oscillation peak and
the reversal, which makes the checks sensitive to a period or phase error; a
shorter window would only see a monotonic rise.

No change to the driver or the workflow is needed.

## Updating the reference values

The reference values are tied to the versions in `versions.txt` and to the
upstream case configuration, so they must be regenerated whenever either
changes deliberately.

```bash
./tests/precice/generateReferences.sh
```

This runs the cases and prints the quantities the checks compare against. It
does not edit the `regressionTest.sh` scripts: read the values, run it twice to
see the run-to-run spread, and set the tolerances by hand with headroom above
that spread.

Generate the committed values in the same container CI uses, since results can
differ between OpenFOAM versions:

```bash
docker run --rm -e HOME=/work -v "$PWD:/work/ws" -w /work \
  philippic/openfoam-v2512:ubuntu-24.04-petsc-no-openmp-system-blas-gmsh \
  bash -lc '...'   # see .github/workflows/preciceTest.yml for the full steps
```

## What is checked

For each case, the preCICE watch-point output and the implicit-coupling
iteration log. For `perpendicular-flap` that is the flap-tip x-displacement —
the quantity used to compare this tutorial's solid participants against each
other, see [precice/tutorials#909](https://github.com/precice/tutorials/pull/909)
— plus the total number of coupling iterations, which catches a convergence
regression that leaves the displacement history close enough to pass.

This is deliberately a small set of scalars rather than a field-by-field
comparison. It matches the idiom of `tutorials/Alltest-regression` and the
per-case `regressionTest.sh` scripts used elsewhere in this repository. The
upstream system tests already do the full `fieldcompare` comparison against
Git-LFS reference results.

A case fails if any participant exits with a non-zero status, including being
killed by the `TIMEOUT` in `caseSetup`, or if it does not reach its requested
end time. This differs from the tutorial regression tests, which skip a case
that stopped early: here the end time is fixed by `caseSetup`, so stopping
short of it means a participant crashed or diverged, which is the kind of
regression these tests exist to catch.
