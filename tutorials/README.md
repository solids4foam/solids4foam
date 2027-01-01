# solids4foam Tutorials

This directory contains tutorial cases for the **solids4foam** toolbox, covering
solid mechanics, fluid mechanics, and fluid–solid interaction problems. The
tutorials serve two main purposes:

1. **User examples** demonstrating how to set up and run typical solids4foam
   simulations.
2. **Automated tests** used to verify correct compilation and behaviour of
   solids4foam across different OpenFOAM versions and build configurations.

The tutorials are organised into the following subdirectories:

- `solids/` – solid mechanics cases
- `fluids/` – fluid mechanics cases
- `fluidSolidInteraction/` – fluid-solid interaction cases
- `thermoFluidSolidInteraction/` – thermo-mechanical and coupled problems

Lumped-parameter (0D) circulation networks, solved on their own or coupled to
a CFD domain, are in `fluids/circulationModels/` (OpenFOAM.com only).

Partitioned FSI cases coupled through [preCICE](https://precice.org) are
maintained in the [preCICE tutorials](https://precice.org/tutorials.html)
rather than here. They are run against the current source by `tests/precice`;
see `tests/precice/README.md`.

---

## Prerequisites

All tutorial scripts assume that:

- OpenFOAM has already been installed and sourced (i.e. the OpenFOAM environment
  is active).
- solids4foam has been compiled successfully for the active OpenFOAM version.
- A standard OpenFOAM directory layout is being used.

No additional environment setup is performed by the tutorial scripts themselves.

---

## Tutorial Control Scripts

Several top-level helper scripts are provided to manage and test the tutorials.

### `Allrun`

Runs the tutorial cases.
Depending on the subdirectory, this may involve mesh generation and solver
execution. Individual tutorial directories may also provide their own `Allrun`
scripts with additional options.

This script is primarily intended for **interactive use** by users.

---

### `Allclean`

Cleans the tutorial directories by removing generated meshes, time directories,
and log files, returning cases to a clean state. The cases created by
`regressionTest.sh` under `regressionTests/`, and the cases and results of an
opt-in `verification/` study under `verification/work/` and
`verification/postProcessing/`, are kept, because they can take hours to
produce. Pass `all` to remove them too:

```bash
./Allclean all
```

The same flag works in each tutorial directory, where `./Allclean all` removes
its `regressionTests/` and runs its `verification/Allclean`, if it has one.

---

### Testing: the top-level `Alltest`

The repository's top-level `Alltest`, next to `Allwmake`, runs the tests. By
default, it runs the regression test of every case that has one listed, and
the smoke test of the other tutorials, so each case's `Allrun` runs once. A
listed case is left out of the smoke test only if its `regressionTest.sh` runs
the case's `Allrun`; a case whose regression test runs only other checks,
such as `wobblyNewton`, is smoke-tested too:

- `./Alltest` runs the regression tests and the remaining smoke tests
- `./Alltest --smoke-tests` runs only the smoke test, of every tutorial
- `./Alltest --regression-only` runs only the regression tests
- `./Alltest -list` prints the regression test cases

The cases run concurrently. `-j N` runs up to N cases at a time; without it,
or with `-j` alone, all available cores are used. The known slow regression
cases start first, and a case that runs MPI processes takes one job slot per
process; a case that needs every slot runs at the end, so that the others do
not wait for it. The regression tests run in `tutorialsTest-regression`, which is
replaced, and the smoke tests in `tutorialsTest`, which must not exist.

`tutorials/Alltest` and `tutorials/Alltest-regression` remain, and call the
top-level script with `--smoke-tests` and `--regression-only`. Each passes
its options on, e.g. `-j`, `-list` or, for `tutorials/Alltest`,
`-skip-regression-cases`, which skips the same cases as the default run.

#### Skipped tests

Some cases cannot run everywhere: they do not support every OpenFOAM version,
or they need PETSc or a tool such as `cartesianMesh`. `Alltest` reports such a
test as `SKIP`, with its reason, and not as `PASS`. The summary at the end gives
the numbers of passed, skipped and failed tests, and lists the failed, the
skipped and the partly skipped ones. A partly skipped test passes: it made some
checks and left others out. Only failures change the exit status.

`Alltest` recognises a skip from the output of the scripts:

- **`Allrun`** prints a declared message and exits before it runs anything, e.g.
  with `solids4Foam::requirePetscOrExitSilently` or
  `solids4Foam::caseDoesNotRunWithOpenFOAMOrg`. For a missing command, print
  `<command> command not found, which is required for this case`. All the
  messages are in `solids4Foam::skipReason`, in
  `applications/scripts/solids4FoamScripts.sh`.
- **`regressionTest.sh`** prints a line starting with `PASS` for each check it
  makes, and a line starting with `SKIP:` for what it leaves out. Without any
  `PASS` line, a test that returns 0 is reported as skipped.

In the smoke test, a case also fails if it calls a command that is not found
without declaring it, if a program ends with a non-zero exit code or cannot
start, or if it runs no application at all.

#### Smoke tests

The smoke test runs every tutorial for one time step.
The purpose of this test is to verify that:

- The tutorials start correctly.
- The solvers run and complete at least one iteration or time step.

No attempt is made to validate the numerical correctness of the results.

This test is:

- **Fast**
- Used routinely in **GitHub Actions CI**
- Intended to catch build, linking, and obvious runtime failures

The smoke test copies the tutorials to `tutorialsTest`, modifies each case
there to run one time step, and then runs its `Allrun` script. A case that
cannot be tested this way, for example because one run needs the converged
results of an earlier run, can provide its own `Alltest` script, which is run
in place of `Allrun` on the modified case. See
`fluidSolidInteraction/pulmonaryArteries/Alltest` for an example. The
reports of the runs are in `tutorialsTest/testLoopReport`, and their logs are
concatenated in `tutorialsTest/logs`.

Cases below a common directory that holds files of its own, other than a
`README.md`, may share them, as the `solids/hyperelasticity/ArosticaEtAl2025`
benchmarks share a mesh cache there. Such cases run one after another.

#### Regression tests

The regression tests are **physics-based tests** of selected tutorial cases.
They go beyond simply checking that a case runs, and instead verify that key
numerical quantities remain within expected bounds. Each listed case is
copied to `tutorialsTest-regression`, and its `regressionTest.sh` runs there.
A new `regressionTest.sh` must be added to the list in the top-level
`Alltest`; regression tests are not discovered automatically.

For example, some regression tests:

- Extract scalar values from solver logs (e.g. stresses or residuals)
- Check that these values are below or close to known reference thresholds

Regression tests are:

- **More expensive** than smoke tests
- Intended primarily for **developers**
- Useful when modifying solvers, material models, or coupling algorithms

Not all tutorials are covered by regression tests; coverage is expected to grow
incrementally over time.

### Opt-in Validation and Convergence Studies

Selected tutorials may also provide an opt-in `verification/` directory for
expensive mesh/time refinement studies against analytical or published
benchmarks. These are deliberately not included in `Alltest`. For example,
`fluidSolidInteraction/beamInCrossFlow` provides `verification/Allverify`;
see its local README for usage and resource requirements. Each
`verification/` directory also has an `Allclean` that removes its generated
cases and results.

Commit only the scripts and case files, the reference data they need, and a
README with the results, the figures it shows and the conclusions. Do not commit
logs, other generated output, superseded results, research records or large
datasets: see the
[contribution guide](https://github.com/solids4foam/solids4foam/blob/development/CONTRIBUTING.md#step-2-make-your-changes).

---

## Continuous Integration (CI)

In GitHub Actions, the tutorials are used in two ways:

1. **Smoke testing** via `tutorials/Alltest` (`./Alltest --smoke-tests`) to
   ensure that solids4foam builds and runs correctly across supported OpenFOAM
   versions and configurations.
2. **Regression testing** via the default `./Alltest` on the PETSc builds,
   which also smoke-tests the tutorials without a regression test, providing
   additional confidence that numerical behaviour remains correct.

Contributors are encouraged to run the relevant tutorial tests locally when
making significant changes to solver logic or numerical methods.

---

## Notes

- Some tutorials may be computationally more expensive than others.
- Regression tests are intentionally limited in scope to keep CI runtimes
  reasonable.
- Individual tutorial directories may include additional documentation describing
  the physical problem being solved.

For detailed descriptions of specific tutorial cases, see the documentation in
the corresponding subdirectories or on
<https://www.solids4foam.com>.
