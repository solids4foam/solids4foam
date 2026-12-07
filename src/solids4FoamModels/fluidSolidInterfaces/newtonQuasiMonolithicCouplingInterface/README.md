# newtonQuasiMonolithicCouplingInterface

Quasi-monolithic Newton-based fluid-structure interaction coupling, following
Algorithm 2 from Jaiman & Joshi (2022), Chapter 6.

## Overview

This interface assembles a monolithic system of equations coupling the fluid
(velocity U, pressure p) and solid (velocity U) fields into a single PETSc SNES
nonlinear solve per time step. The 2x2 block system takes the form:

```text
| Aff  Afs | | x_fluid |   | f_fluid |
|          | |         | = |         |
| Asf  Ass | | x_solid |   | f_solid |
```

where:

- **Aff**: fluid momentum and pressure equations (assembled by `newtonIcoFluid`)
- **Ass**: solid momentum equations (assembled by
  `nonLinearGeometryTotalLagrangianVelocity` or `linearGeometryVelocity`)
- **Afs**: solid velocity at the FSI interface affecting the fluid
- **Asf**: fluid pressure at the FSI interface affecting the solid traction

The system is stored as a PETSc `MatNest` and solved with SNES Newton line
search. For preconditioning, the MatNest is converted to a monolithic `AIJ`
matrix (`MPIAIJ` in parallel), in serial and in parallel runs.

The solid sets its displacement from its velocity with the backward (BDF2)
scheme, and evaluates the stress and the interface traction at the new time.
Before each solve, the fluid mesh is moved to a predicted interface
displacement (see Fluid Mesh Motion).

The coupling is available on OpenFOAM.com with PETSc only.

## Key Settings (fsiProperties)

```c++
fluidSolidInterface NewtonQuasiMonolithic;

NewtonQuasiMonolithicCoeffs
{
    solidPatch          interface;
    fluidPatch          interface;
    coupled             yes;

    // directMap (conformal) or AMI (non-conformal)
    interfaceTransferMethod directMap;

    // Pass the viscous traction to the solid, in addition to the pressure
    passViscousStress   yes;

    // Scale the fluid equations to improve the condition number (default 1)
    fluidSystemScaleFactor 1e+08;

    // Optional: scale the solid equations (default 1/(mu*deltaT), averaged
    // over the solid)
    //solidSystemScaleFactor 1;

    // Optional: userDefined (default; the two factors above) or
    // forceBalanced (fluid rows times the fluid density, solid rows
    // unscaled; see Residual Scaling)
    //systemScaling forceBalanced;

    // Optional: solid block of the preconditioning matrix, compact
    // (default), colouredFiniteDifference or automatic (see Solid Block)
    //solidJacobian colouredFiniteDifference;
    //solidJacobianRebuild adaptive;       // or deltaTChange, always
    //solidJacobianRebuildKrylovRatio 1.5; // adaptive only
    //solidJacobianCheck no;               // print a directional check
    //solidJacobianTrialInterval 20;       // automatic only
    //solidJacobianSwitchMargin 0.1;       // automatic only

    // Optional: see Non-conformal Interfaces
    //conservativeTractionTransfer no;
    //interfaceFluxDiagnostics no;

    // Optional: stop when PETSc reports an error (default yes)
    //stopOnPetscError yes;

    // Optional: the maximum number of retries of a failed time step (default
    // 10; see Time-step Adjustment)
    //maxTimeStepRetries 10;

    // Optional: a file of PETSc options, used if system/fvSolution has no
    // solvers/UpU entry (see PETSc Options)
    //optionsFile         petscOptions;
}
```

## Interface Conditions

On the fluid interface patch:

- **Velocity**: `fixedValue`. The coupling sets the value to the solid
  interface velocity.
- **Pressure**: `fixedGradient`. The coupling sets the gradient from the normal
  momentum equation at the moving wall, which makes the interface pressure and
  the added mass second-order accurate in space. A `zeroGradient` interface
  pressure also runs, but is first order, and the coupling gives a warning.
- **Viscous traction** (`passViscousStress yes`): the boundary flux of the
  fluid momentum residual's viscous terms, `rho*(n & -devReff)`, including
  the transpose part of the viscous stress, which is nonzero on a deforming
  wall (see the `newtonIcoFluid` README). The coupling
  blocks of the assembled Jacobian approximate it through the boundary-face
  `snGrad` of the adjacent fluid cell velocity; the matrix-free residual
  contains the full form.

On the solid interface patch, use a `solidTraction` condition, as for the
partitioned couplings.

## Fluid Mesh Motion

The fluid mesh motion is not part of the monolithic system. Before each solve,
the solid interface displacement is predicted with the second-order
Adams-Bashforth formula, and the fluid mesh is moved once to it. The fluid
mesh (`dynamicFvMesh dynamicMotionSolverFvMesh` in
`constant/fluid/dynamicMeshDict`) can be moved by:

- a solid model (`motionSolver solids4foamSolidModel`), solved with PETSc
  SNES, as in the monolithic tutorial variants;
- a velocity-based OpenFOAM motion solver with a `pointMotionU` field, e.g.
  `velocityLaplacian`;
- a displacement-based OpenFOAM motion solver with a `pointDisplacement`
  field, e.g. `displacementLaplacian`.

The OpenFOAM motion solvers are set through the fluid mesh motion coupler of
the partitioned couplings; other motion solvers stop with an error. For
example, `velocityLaplacian` needs, in `constant/fluid/dynamicMeshDict`,

```c++
dynamicFvMesh   dynamicMotionSolverFvMesh;

motionSolver    velocityLaplacian;

diffusivity     quadratic inverseDistance (interface);
```

a `0/fluid/pointMotionU` with a `fixedValue` condition on the interface patch,
and a `cellMotionU` solver in `system/fluid/fvSolution`, as in the partitioned
tutorials. `displacementLaplacian` instead needs `0/fluid/pointDisplacement`,
with a `fixedValue` interface, and a `cellDisplacement` solver.

With an OpenFOAM motion solver, the coupling writes the fluid interface point
displacement from the reference points (`interfacePointD` in the fluid time
directories), which a restart reads, so that the fluid interface follows the
solid as in an uninterrupted run. A retried time step restores the fluid mesh
points and the `cellMotionU`, `pointMotionU`, `cellDisplacement` and
`pointDisplacement` fields.

The interface point displacement of an OpenFOAM motion solver is taken from
the fluid mesh when the coupling is constructed. With a `couplingStartTime`,
the fluid interface must therefore not move before the coupling starts, i.e.
the interface `pointMotionU` or `pointDisplacement` must be zero.

## Non-conformal Interfaces

`interfaceTransferMethod` selects how interface data are transferred between
the fluid and solid interface faces:

- `directMap`: conformal interfaces, where each fluid face matches one solid
  face.
- `AMI`: non-conformal interfaces, where the fluid and solid faces differ. Each
  fluid face value is the face-area-weighted sum of the overlapping solid face
  values, and vice versa.

The same face weights are used for every transfer in the residual (interface
velocity and displacement, traction) and for the coupling blocks of the
Jacobian, so the Newton convergence is the same as for a conformal interface.
Other methods (`RBF`) do not provide face weights and are not supported. The
point displacement that moves the fluid mesh uses the mapping's point transfer.

By default, the solid traction is interpolated from the fluid traction, as in
the partitioned couplings. The total interface force then balances only up to
the discretisation error of the interface geometry. Setting

```c++
    conservativeTractionTransfer yes;
```

instead distributes the fluid face forces to the solid faces with the transpose
of the solid-to-fluid velocity transfer, so the total interface force and power
balance to round-off. The solid applies the resulting nominal traction on its
undeformed face areas, so a nonlinear-geometry solid must set
`useUndeformedArea yes` on its interface `solidTraction` patch.

With `interfaceFluxDiagnostics yes`, the log reports the interface force
balance at each time step (`Interface force balance: ... rel_imbalance=`).

`ringAddedMass/verification` (`./Allverify --study nonconformal`) verifies the
coupling with solid interface faces coarser and finer than the fluid's against
the exact added-mass frequency.

## PETSc Options

The PETSc options for the monolithic `UpU` system are read from the
`solvers/UpU` entry of the case-level `system/fvSolution`. If that entry does
not exist, they are read from the file named by `optionsFile` in
`fsiProperties` (default `petscOptions`), which contains PETSc command-line
options.

The monolithic tutorials all use the same set-up in `system/fvSolution`:

- **Nonlinear solver**: Newton line search (`snes_type newtonls`) with a
  matrix-free Jacobian (`snes_mf_operator`); the assembled Jacobian is used to
  build the preconditioner only.
- **Linear solver**: `ksp_type lgmres`.
- **Preconditioner**: a multiplicative `fieldsplit` between the fluid and
  solid blocks:
  - solid: exact LU on one rank (`redundant` with `lu`);
  - fluid: a nested velocity-pressure Schur `fieldsplit`, with block Jacobi
    and ILU(0) on the velocity block and HYPRE BoomerAMG on the pressure Schur
    complement.

The fluid `fieldsplit` block size and fields depend on the dimension:

```text
// 2-D: velocity components 0,1 and pressure 2
fieldsplit_fluid_pc_fieldsplit_block_size "3";
fieldsplit_fluid_pc_fieldsplit_0_fields "0,1";
fieldsplit_fluid_pc_fieldsplit_1_fields "2";

// 3-D: velocity components 0,1,2 and pressure 3
fieldsplit_fluid_pc_fieldsplit_block_size "4";
fieldsplit_fluid_pc_fieldsplit_0_fields "0,1,2";
fieldsplit_fluid_pc_fieldsplit_1_fields "3";
```

Copy the `solvers/UpU` entry of a tutorial with the same dimension, e.g.
`ringAddedMass` (2-D) or `3dTube` (3-D), as a starting point.

`3dTube` and `beamInCrossFlow` change this set-up as follows, which makes
their serial runs about 2.3 (`beamInCrossFlow`) and 2.9 (`3dTube`) times
faster, with the same results to within the solver tolerances:

- `ksp_rtol "1e-3"`: the first Newton iteration of a time step is limited
  by the nonlinearity of the residual to a reduction of about 1e-3, so a
  tighter linear tolerance only adds Krylov iterations, each of which costs
  a residual evaluation with `snes_mf_operator`;
- `snes_lag_jacobian "8"` and `snes_lag_preconditioner "8"`, with
  `snes_lag_jacobian_persists` and `snes_lag_preconditioner_persists`:
  with `snes_mf_operator`, the assembled Jacobian only builds the
  preconditioner, which can be reused across Newton iterations and time
  steps;
- `fieldsplit_fluid_pc_fieldsplit_schur_fact_type full` and
  `snes_linesearch_type basic`;
- in the fluid mesh motion (`D` in `system/fluid/fvSolution`), HYPRE
  BoomerAMG instead of an LU factorisation, rebuilt every 20 time steps.

Replacing `snes_mf_operator` with the assembled Jacobian is not
recommended: the assembled Jacobian is approximate, and Newton then
converges only linearly.

## Solid Block

**Solid block.** By default (`solidJacobian compact`), the solid block of the
preconditioning matrix is the solid model's compact approximate Jacobian, a
vector Laplacian of the velocity with the same coefficient for each component
plus the inertia. It omits the coupling between the displacement components,
so it represents bending poorly: for a slender solid whose stiffness dominates
its inertia over one time step, the eigenvalues of the preconditioned solid
block extend down to the order of (thickness/length)^2, and the Krylov
iterations per Newton iteration grow with the slenderness and the stiffness
(on `collapsibleChannel`, wall length/thickness 200: 180-380 Krylov iterations
per Newton iteration).

`solidJacobian colouredFiniteDifference` replaces the solid block by the
Jacobian of the solid residual, with the interface traction held at its
current value, computed by coloured forward differences: the pattern is that
of the square of the compact block (the two-layer stencil of the residual),
PETSc colours it so that no two columns of a colour share a row, and the solid
residual is evaluated once per colour (about 40 colours in 2-D, 126 on the
`3dTube` solid). After the first build the block is compared with a forward
difference of the residual along a random direction; a relative difference
above `solidJacobianCheckTolerance` (default 1e-4; typically about 1e-8) stops
the run, as it would mean that the residual depends on cells beyond two layers
or is not differentiable; so does a check that cannot be evaluated (a NaN or
infinite norm, or a residual that does not change along the direction). With
`solidJacobianRebuild deltaTChange` it is built once, again at the second time
step if it was built in the first, and then only when the time step or the
previous time step changes by more than
`solidJacobianRebuildTolerance` (default 0.05): the preconditioner needs the
linearised elastic operator rather than the current tangent, and on
`collapsibleChannel` a block built at the first step is as effective as one
rebuilt at every Newton iteration until the wall has deflected strongly. Near
its first trough, however, the Krylov iterations per Newton iteration rise from
about 27 to 42. With `solidJacobianRebuild adaptive` (default), the block is
also rebuilt when the Krylov iterations per Newton iteration of a time step
exceed `solidJacobianRebuildKrylovRatio` (default 1.5) times those of the first
step after the last build; `always` rebuilds it at every Jacobian evaluation.
Only the preconditioner changes, so the converged solution does not. Use it for
thin, bending structures; on compact solids it does not reduce the Krylov
iterations and can cost more (`blobInTreacle`, 4 ranks: +2 %; `3dTube` with
BoomerAMG on the solid block: about +30 %), for which `automatic` is intended.
`solidJacobianCheck yes` prints the relative difference between J v and a
forward difference of the residual along a random direction after each build
(about 1e-8 expected).
Serial and parallel; tested with OpenFOAM v2512 and PETSc 3.24.

On compact solids the denser two-layer block can make the solid
preconditioner more expensive without reducing the Krylov iterations (with
BoomerAMG on the 3-D tube, about 30 % more time). `solidJacobian
automatic` chooses between the two blocks by timing: the first step uses the
compact block; then, in a paired trial, one step is solved with the compact
block and the next with the finite-difference block, and the faster one is
kept, but only if it is faster by more than `solidJacobianSwitchMargin`
(default 0.1); the trial is repeated after `solidJacobianTrialInterval` steps
(default 20), an interval that doubles, up to 32 times, while the selection
does not change. A change of block rebuilds the solver state, so the
preconditioner is rebuilt at the next Newton iteration; the residual and the
convergence tests are not affected.

Limitations of the finite-difference block:

- The pattern is the squared cell-adjacency graph in full 2x2 or 3x3
  component blocks. Residuals that reach further (cells where
  `leastSquaresS4f` falls back to the point-cell stencil,
  `tractionPatchSurfaceGradient`, high-order discretisations) fail the
  directional check and stop the run.
- Boundary conditions that keep their own relaxed state (e.g. `solidTraction`
  relaxing against its previous gradient) may keep values from the last
  perturbed evaluation; the directional checks on the tested cases (2e-8 to
  9e-8) show no effect.
- Memory: in 3-D a hexahedral cell has 25 cells in its two-layer stencil,
  i.e. 225 entries per row instead of 63, held in the cached Jacobian, the
  solid block and its preconditioner.
- The selection of `automatic`, its trial schedule and the `adaptive`
  reference are not written for restart: a restarted run starts again with
  the compact block and repeats the trials.

## Residual Scaling

The fluid rows of the residual are kinematic (per unit density) and the solid
rows are forces, scaled by `fluidSystemScaleFactor` and
`solidSystemScaleFactor`. The Newton test acts on the norm of the scaled
residual, so these factors decide how much each region counts in it. With left
preconditioning they do not change the Krylov iterations (the preconditioner
is built from the scaled rows, and row scaling cancels in it); they change only
the stopping tests, and the unpreconditioned norm used with right
preconditioning.

`systemScaling forceBalanced` multiplies the fluid rows by the fluid density
and leaves the solid rows unscaled, so that the momentum residuals of both
regions count as forces. With the factors of the tutorials on
`collapsibleChannel` (1e8 and 1/(mu*deltaT)), the solid rows are 1e-14 to
1e-12 of the fluid rows in the norm, although in force units the solid residual
is the larger at the start of a step: the Newton test is then met by the fluid
rows, and the solid residual is reduced in a time step by a factor between 1.4
and 5e4 (median 3e2) instead of 1e6. With `forceBalanced` the reduction is
between 3e3 and 4e7 (median 2e6; the step-norm test `snes_stol` stops some
steps first), at the cost of 1-1.5 more Newton iterations per step (on the coarse
tutorial about 70 % more time with the compact solid block, 35 % with the
finite-difference one); the wall displacement then agrees with a
tightly converged solution to the output precision (1e-8 of its peak) instead
of 4e-6. Do not combine it with `fluidSystemScaleFactor` or
`solidSystemScaleFactor`. Right preconditioning
(`ksp_pc_side right`, `ksp_norm_type unpreconditioned`) appears faster with
the default factors only because its Krylov test then ignores the solid rows;
with `forceBalanced` it is slower than left preconditioning.

The density factor of `forceBalanced` also multiplies the continuity rows,
which then have units of mass per unit time rather than force. The choice of
default factors is discussed in #717.

## Time-step Adjustment

With `adjustTimeStep yes` in `system/controlDict`, which then also needs
`minDeltaT` and `maxDeltaT`, the time step is adapted to the number of Newton
iterations: it grows when fewer than `minTargetNIter - 1` are needed and
shrinks when more than `maxTargetNIter + 1` are needed (defaults 3 and 6), by
at most a factor of 1.5 and 2. If the Newton solve fails, the time step is
restored and retried with a quarter of the time step, at most
`maxTimeStepRetries` times (in `fsiProperties`, default 10). Without
`adjustTimeStep`, a failed Newton solve stops the run. The adjustments are
logged to `timeStepLog.dat` (`timeStepLogFile`, `logTimeStepAdjustments`).

## Running

The monolithic tutorial variants are run with `./Allrun monolithic`, and most
of them in parallel with `./Allrun monolithic parallel`.

In parallel, the fluid and solid regions can be decomposed independently with
`decomposePar`, or together with `decomposeParMonolithic`, which can give some
ranks no cells of one region.

## Boundary Conditions and the Matrix-free Jacobian

With `snes_mf_operator`, the Jacobian action is a finite difference of the
residual, so the residual must be a function of the unknowns only: evaluated
twice at the same unknowns, it must give the same result. A boundary condition
that reads a field stored by a previous residual evaluation breaks this. For
example, `inletOutlet` on the fluid velocity switches between a fixed value and
a zero gradient according to the sign of the stored face flux `phi`; on an
outlet with locally reversed flow, the residual then depends on the order of
the evaluations and jumps when a flux changes sign, the Jacobian action is
wrong, and Newton stalls in the first time step. Use conditions that depend on
the unknowns only, e.g. `zeroGradient` velocity with a fixed pressure on an
outlet that is long enough for backflow not to matter.

## Files

- `newtonQuasiMonolithicCouplingInterface.C` - Main implementation
- `newtonQuasiMonolithicCouplingInterface.H` - Class declaration

## Dependencies

- PETSc (with SNES support)
- `foamPetscSnesHelper` (PETSc SNES framework)
- `newtonIcoFluid` (fluid model with Newton-linearised formJacobian/formResidual)
- A velocity-based PETSc solid model (`nonLinearGeometryTotalLagrangianVelocity`
  or `linearGeometryVelocity`)
