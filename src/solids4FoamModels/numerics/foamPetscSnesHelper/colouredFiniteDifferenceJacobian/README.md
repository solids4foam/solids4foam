# Coloured Finite-Difference Jacobian

`colouredFiniteDifferenceJacobian` computes the Jacobian of a
`foamPetscSnesHelper` residual by coloured forward differences (PETSc
`MatColoring` and `MatFDColoring`).

## Use in the PETSc SNES Solid Models

The cell-centred solid models with a PETSc SNES path
(`linearGeometryTotalDisplacement`, `nonLinearGeometryTotalLagrangianTotalDisplacement`
and `nonLinearGeometryUpdatedLagrangian`) select it in their coefficients
dictionary:

```text
solutionAlgorithm PETScSNES;
jacobian          colouredFiniteDifference; // default: compact
//jacobianCheck          yes;  // check every build, not only the first
//jacobianCheckTolerance 1e-4;
```

By default (`jacobian compact`) the matrix given to SNES is the compact
approximate Jacobian of the model, a vector Laplacian with the same coefficient
for each displacement component. It omits the coupling between the components,
so it represents rotations, and hence bending, poorly: for slender solids the
Krylov iterations per Newton iteration grow with the slenderness.
`colouredFiniteDifference` replaces it by the Jacobian of the residual:

- The pattern is the square of the compact matrix, i.e. the cells within two
  layers, in full 2x2 or 3x3 component blocks.
- PETSc colours the pattern (distance two) and evaluates the residual once per
  colour (about 40-50 colours in 2-D, about 120 in 3-D).
- The Jacobian is rebuilt at every Jacobian evaluation, i.e. at every Newton
  iteration by default. See [Rebuild frequency](#rebuild-frequency).
- With `snes_mf_operator` it is the preconditioning matrix; without it, it is
  also the Newton Jacobian.
- After the first build the matrix is compared with a forward difference of
  the residual along a random direction. A relative difference above
  `jacobianCheckTolerance` stops the run. With `jacobianCheck yes` every
  build is checked, and a difference above the tolerance after the first
  build is a warning: where the residual is not differentiable, e.g. a
  plastic law at the yield surface, the check is expected to fail, while the
  matrix is still a good preconditioner. A check that cannot be evaluated (a
  norm that is not finite, or a residual that does not change along the
  direction) always stops the run.
- The Jacobian callback of the SNES solver is wrapped in
  `foamPetscSnesHelper::customiseSolver`, and the matrix and its colouring
  are cleared in `resetCustomSolverState` when the SNES object is rebuilt.

## Rebuild Frequency

SNES evaluates the Jacobian at every Newton iteration unless
`snes_lag_jacobian` says otherwise, and each evaluation rebuilds the
finite-difference Jacobian. With `snes_mf_operator` the Newton Jacobian is
the matrix-free one, so the finite-difference matrix is used only to build
the preconditioner. The tutorials keep the preconditioner for the whole time
step (`snes_lag_preconditioner "-2"`), so a rebuild after the first Newton
iteration costs a build and is not used. Lag the Jacobian with it:

```text
snes_mf_operator;
snes_lag_preconditioner_persists true;
snes_lag_preconditioner          "-2";
snes_lag_jacobian_persists       true;
snes_lag_jacobian                "-2";
```

`"-2"` builds the matrix at the first Newton iteration of a solve and then
not again. The options are applied again before each solve, so it is built
once per time step. `persists` keeps the lag across solves. Without
`snes_mf_operator` the lagged matrix would also be the Newton Jacobian, and
Newton would converge only linearly.

Measured with OpenFOAM v2512, PETSc 3.24.0 and GCC (Docker image of CI),
serial unless stated. The time is the wall-clock time of the solver run,
start-up included. Newton and Krylov iterations are summed over the run; the
solution is the same with and without the lag, to the written precision:

- `cantilever2d`: 4 ranks, `asm` with overlap 4, one step;
- `rotatingBlock`: updated Lagrangian, 50 steps;
- `cantileverVibration`: total Lagrangian, 3-D, 130 steps;
- `perforatedPlate`: `linearElasticMisesPlastic`, 200 steps.

| case | Jacobian | lag | Newton | Krylov | FD builds | time |
| --- | --- | --- | --- | --- | --- | --- |
| `cantilever2d` | compact | no | 3 | 565 | - | 1.02 s |
| | compact | yes | 3 | 565 | - | 1.03 s |
| | FD | no | 2 | 37 | 2 | 0.88 s |
| | FD | yes | 2 | 37 | 1 | 0.86 s |
| `rotatingBlock` | compact | no | 202 | 1774 | - | 1.23 s |
| | FD | no | 202 | 540 | 202 | 1.84 s |
| | FD | yes | 202 | 540 | 50 | 1.13 s |
| `cantileverVibration` | compact | no | 390 | 10720 | - | 28.5 s |
| | FD | no | 353 | 653 | 353 | 72.1 s |
| | FD | yes | 353 | 653 | 130 | 35.8 s |
| `perforatedPlate` | compact | no | 261 | 3648 | - | 2.21 s |
| | FD | no | 253 | 334 | 253 | 3.11 s |
| | FD | yes | 255 | 352 | 200 | 2.64 s |

The lag does not change the iterations where the preconditioner is already
lagged (the first three cases): it only removes the builds that were not
used. `perforatedPlate` rebuilds its preconditioner at every Newton iteration
(no `snes_lag_preconditioner`), so there the lag also reuses the
preconditioner within a step, with slightly more iterations. The serial
`cantilever2d`, a linear problem, converges in one Newton iteration and
builds the matrix once either way. `cantilever2d` sets the lag in
`system/fvSolution.petscSnes`.

PETSc options of the colouring and of the differencing take the prefix
`solid_fd_`, e.g. `solid_fd_mat_fd_coloring_err`.

## Limitations

- Cell-centred models only. The vertex-centred models already assemble their
  Jacobian exactly.
- The residual must depend only on cells within two layers. Residuals that
  reach further fail the directional check and stop the run: the high-order
  residual, cells where `leastSquaresS4f` falls back to the point-cell
  stencil, and `tractionPatchSurfaceGradient`. High-order support is
  tracked in issue #789.
- The residual must be a function of the unknowns only, as for
  `snes_mf_operator`.
- In 3-D a hexahedral cell has 25 cells in its two-layer stencil, i.e. 225
  matrix entries per row instead of 63, which increases memory and the cost
  of the preconditioner.
- PETSc: `MatFDColoringSetFunction` changed its function type in 3.24, and
  `PETSC_VERSION_GE(3, 24, 0)` selects the form. PETSc treats a build of its
  development branch as newer than every release, so a development build
  from before that change takes the 3.24 form and does not compile. Use a
  release, or a development build that includes the change.
- A build costs one residual evaluation per colour. It pays off when the
  compact Jacobian needs many Krylov iterations (slender, bending solids).
  Otherwise the build time can exceed what the iterations save:

  | case | Krylov/Newton, compact to FD | run time |
  | --- | --- | --- |
  | `cantilever2d` (320 x 16) | 79 to 1 (Newton 3 to 1) | 0.42 to 0.20 s |
  | `cantilever2d`, 4 ranks | 205 to 19 (Newton 3 to 2) | 0.35 to 0.10 s |
  | `cantileverVibration` (3-D, 130 steps) | 27.5 to 1.8 | 21.5 to 24.3 s |
  | `rotatingBlock`, updated Lagrangian | 8.8 to 2.7 | 0.29 to 0.34 s |
