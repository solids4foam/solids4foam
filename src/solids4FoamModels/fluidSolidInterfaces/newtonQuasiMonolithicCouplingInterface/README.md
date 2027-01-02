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
The convecting flux of the fluid momentum equation is the flux of the current
fluid velocity, so it is updated at every Newton iteration; only the fluid
mesh is fixed during the solve.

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
    // (default yes)
    passViscousStress   yes;

    // Row scaling (recommended): the fluid rows times the fluid density,
    // the solid rows unscaled (see Residual Scaling)
    systemScaling forceBalanced;

    // Or userDefined (default), with the factors of the fluid rows
    // (default 1) and of the solid rows (default 1/(mu*deltaT), averaged
    // over the solid)
    //systemScaling userDefined;
    //fluidSystemScaleFactor 1e+08;
    //solidSystemScaleFactor 1;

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

On the solid interface patch of `D`, use a `solidTraction` condition, as for the
partitioned couplings, with a zero `pressure`; `U` is `zeroGradient` there. The
coupling sets the complete interface traction, and a nonzero pressure, which the
solid would apply in addition to it, stops the run.

## Fluid Mesh Motion

The fluid mesh motion is not part of the monolithic system. Before each solve,
the solid interface displacement is predicted with the second-order
Adams-Bashforth formula, and the fluid mesh is moved once to it. The fluid
mesh (`dynamicFvMesh dynamicMotionSolverFvMesh` in
`constant/fluid/dynamicMeshDict`) can be moved by:

- a solid model (`motionSolver solids4foamSolidModel`), solved with PETSc
  SNES (`solutionAlgorithm PETScSNES`), as in the monolithic tutorial
  variants, e.g. `meshMotionTotalDisplacement` or
  `nonLinearGeometryTotalLagrangianTotalDisplacement`; solid models that move
  their own mesh, i.e. the updated Lagrangian ones, are refused;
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

diffusivity     quadratic inverseFaceDistance (interface);
```

a `0/fluid/pointMotionU` with a `fixedValue` condition on the interface patch,
and a `cellMotionU` solver in `system/fluid/fvSolution`, as in the partitioned
tutorials. `displacementLaplacian` instead needs `0/fluid/pointDisplacement`,
with a `fixedValue` interface, and a `cellDisplacement` solver.

With an OpenFOAM motion solver, the coupling writes the fluid interface point
displacement from the reference points (`interfacePointD` in the fluid time
directories), which a restart reads, so that the fluid interface follows the
solid as in an uninterrupted run.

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
  - solid: exact LU on one rank (`redundant` with `lu`), or, in the 3-D
    `3dTube`, one HYPRE BoomerAMG V-cycle;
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

On larger cases, the following changes can make the runs faster, with the
same results to within the solver tolerances (`3dTube` uses the lagged
Jacobian and the full Schur factorisation):

- `ksp_rtol "1e-3"`: the first Newton iteration of a time step is limited
  by the nonlinearity of the residual to a reduction of about 1e-3, so a
  tighter linear tolerance only adds Krylov iterations, each of which costs
  a residual evaluation with `snes_mf_operator`;
- `snes_lag_jacobian "8"` and `snes_lag_preconditioner "8"`, with
  `snes_lag_jacobian_persists` and `snes_lag_preconditioner_persists`:
  with `snes_mf_operator`, the assembled Jacobian only builds the
  preconditioner, which can be reused across Newton iterations and time
  steps;
- `fieldsplit_fluid_pc_fieldsplit_schur_fact_type full`;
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
(on `collapsibleChannel`, wall length/thickness 200: about 190 Krylov
iterations per Newton iteration, against about 30 with the
`colouredFiniteDifference` block below, which that tutorial uses).

`solidJacobian colouredFiniteDifference` replaces the solid block by the
Jacobian of the solid residual, with the interface traction held at its current
value, computed by coloured forward differences: the pattern is that of the
square of the compact block (the two-layer stencil of the residual), PETSc
colours it so that no two columns of a colour share a row, and the solid
residual is evaluated once per colour (about 40 colours in 2-D, and more in
3-D). After the first build the block is compared with a forward difference of
the residual along a random direction; a relative difference above
`solidJacobianCheckTolerance` (default 1e-4; typically about 1e-8) stops the
run, as it would mean that the residual depends on cells beyond two layers or is
not differentiable; so does a check that cannot be evaluated (a NaN or infinite
norm, or a residual that does not change along the direction). With
`solidJacobianRebuild deltaTChange` it is built once, again at the second time
step if it was built in the first, and then only when the time step or the
previous time step changes by more than `solidJacobianRebuildTolerance` (default
0.05): the preconditioner needs the linearised elastic operator rather than the
current tangent, and a block built at the first step can be as effective as one
rebuilt at every Newton iteration until the solid has deflected strongly, after
which the Krylov iterations per Newton iteration rise. With
`solidJacobianRebuild adaptive` (default), the block is also rebuilt when the
Krylov iterations per Newton iteration of a time step exceed
`solidJacobianRebuildKrylovRatio` (default 1.5) times those of the first step
after the last build; `always` rebuilds it at every Jacobian evaluation. Only
the preconditioner changes, so the converged solution does not. Use it for thin,
bending structures; on compact solids it does not reduce the Krylov iterations
and can cost more (`blobInTreacle`, 4 ranks: +2 %), for which `automatic` is
intended. `solidJacobianCheck yes` prints the relative difference between J v
and a forward difference of the residual along a random direction after each
build (about 1e-8 expected). Serial and parallel; tested with OpenFOAM v2512 and
PETSc 3.24.

On compact solids the denser two-layer block can make the solid preconditioner
more expensive without reducing the Krylov iterations, in 3-D in particular.
`solidJacobian automatic` chooses between the two blocks by timing: the first
step uses the compact block; then, in a paired trial, one step is solved with
the compact block and the next with the finite-difference block, and the faster
one is kept, but only if it is faster by more than `solidJacobianSwitchMargin`
(default 0.1); the trial is repeated after `solidJacobianTrialInterval` steps
(default 20), an interval that doubles, up to 32 times, while the selection does
not change. A change of block rebuilds the solver state, so the preconditioner
is rebuilt at the next Newton iteration; the residual and the convergence tests
are not affected.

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

## Newton Convergence Test

A time step's Newton solve converges when the unscaled residual of each block
`b`, fluid momentum, fluid continuity and solid, meets

```text
||r_b|| <= max(atol_b, rtol_b*S_b, floor_b*R_b)
```

The relative tolerance is not applied at the first Newton iteration. `S_b`,
the step reference, is the larger of the block's norms at the first two
Newton iterations of the step, and `R_b`, the run reference, is the largest
`S_b` of the run so far, the current step included, i.e. the characteristic
magnitude of the block's residual. Including the second iteration lets a
block whose residual is zero at the start of a step, e.g. an unloaded solid
in the first step, converge relative to the residual it acquires in the first
Newton update. The floor term is an absolute tolerance scaled by each block's
own magnitude: near a steady state, where the residual at the start of a step
is already small, `rtol_b*S_b` would fall below the round-off of the
matrix-free residual (which can be 1e-8 of a block's residual at the start of
a transient step) and the solve would stop at `snes_max_it`, whereas
`floor_b*R_b` stays at the scale of the transient residuals. A step whose
residual at the start is already below the floor needs no Newton iteration.
`R_b` is written to `uniform/blockConvergenceReferences` in the fluid time
directories and read on a restart, so a restarted run uses the same floor.
It is written at full double precision whatever the `writePrecision`, so the
restored value is exact, and the solver reports it at full precision at the
first solve. A run continued from a written time without this file (e.g. a
`uniform` directory that was pruned, or results written before the per-block
test existed) restarts each `R_b` from that step and prints a warning, as the
convergence decisions, and so the results, may then differ slightly from those
of a continuous run. A new run starts `R_b` from zero without a warning.

As `R_b` is the largest step reference of the whole run, a large early
transient, e.g. an impulsive start or the first coupled step after
`couplingStartTime`, raises the floor for the rest of the run, and later steps
are accepted at a looser absolute level. The default floor of 1e-7 keeps this
small; give a smaller `s4f_block_convergence_<block>_floor` where it matters.

The test does not depend on the row scaling (see Residual Scaling), and a
block cannot be left unconverged because another dominates the norm: with
`fluidSystemScaleFactor 1e+08`, for example, the fluid rows dominate the
scaled norm by many orders of magnitude, so the PETSc test on that norm can end
a step before the solid residual has been reduced.

The defaults are, for each block, `rtol_b` = `snes_rtol`, `atol_b` = 0 and
`floor_b` = 1e-7. They are set in the PETSc options of the coupled
solver:

```c++
options
{
    // The PETSc test on the norm of the scaled coupled residual instead
    //s4f_block_convergence "false";

    // Test the fluid momentum and continuity together (default: separately)
    //s4f_block_convergence_split_fluid "false";

    // <block>: momentum, continuity, fluid (both) or solid; momentum and
    // continuity take the fluid values when they are not given
    //s4f_block_convergence_solid_rtol "1e-6";
    //s4f_block_convergence_solid_atol "0";  // unscaled units of the block
    //s4f_block_convergence_solid_floor "1e-7";

    // The step reference from the first Newton iteration only
    //s4f_block_convergence_initial_reference;

    // Also accept a small Newton step (snes_stol) as convergence
    //s4f_block_convergence_accept_stol;
    ...
}
```

The SNES step test (`snes_stol`) is disabled unless
`s4f_block_convergence_accept_stol` is given, as `SNESNEWTONLS` can otherwise
end a solve on a small step without calling the block test; `snes_atol` and
`snes_rtol` on the scaled norm are not used, except that `snes_rtol` is the
default `rtol_b`. The settings are printed before the first solve, and one log
line per Newton iteration gives the norm of each block relative to `S_b` and
`R_b`. As `S_b <= R_b`, an `rtol_b` at or below `floor_b` has no effect: a
tighter test needs a smaller floor too, but a floor well below 1e-7 can reach
the round-off of the residual and stop the run at `snes_max_it`.

## Residual Scaling

The fluid rows of the residual are kinematic (per unit density) and the solid
rows are forces. `systemScaling forceBalanced`, the recommended setting and
the one used by the tutorials, multiplies the fluid rows by the fluid density
and leaves the solid rows unscaled, so that the momentum residuals of both
regions count as forces. The density factor also multiplies the continuity
rows, which then have units of mass per unit time rather than force. With
`systemScaling userDefined` (the default), the fluid and solid rows are
multiplied by `fluidSystemScaleFactor` and `solidSystemScaleFactor`; do not
combine these factors with `forceBalanced`.

The per-block convergence test (the default) acts on the unscaled block
residuals, and a constant factor of a block cancels in its relative and floor
tolerances, so the scaling does not change when a solve stops. With full
Newton steps (`snes_linesearch_type basic`, as in the tutorials), left
preconditioning and a preconditioner built from the scaled rows, the row
scaling also cancels in the preconditioned residual, so it changes neither the
Newton nor the Krylov iterations, up to round-off; it changes the
unpreconditioned norm used with right preconditioning, and the step lengths
of a line search, which acts on the norm of the scaled residual.

With `s4f_block_convergence "false"`, the Newton test acts on the norm of the
scaled residual, so the factors decide how much each region counts in it.
With `fluidSystemScaleFactor 1e+08` and the default solid factor
1/(mu*deltaT), the solid rows can be many orders of magnitude smaller than the
fluid rows in the norm, although in force units the solid residual may be the
larger at the start of a step: the Newton test is then met by the fluid rows,
and the solid residual is reduced in a time step much less than the tolerance
requests. With `forceBalanced` the solid residual is reduced as the fluid
residual is, at the cost of more Newton iterations per step. Right
preconditioning (`ksp_pc_side right`, `ksp_norm_type unpreconditioned`)
appears faster with the factors 1e8 and 1/(mu*deltaT) only because its Krylov
test then ignores the solid rows; with `forceBalanced` it is slower than left
preconditioning. The choice of default factors is discussed in #717.

## Time Step

The coupling needs a fixed time step. `adjustTimeStep yes` in
`system/controlDict` stops the run, and so does a change of `deltaT`, whether
`system/controlDict` is edited during the run or the run is restarted with
another `deltaT`. A failed Newton solve stops the run.

## Running

The monolithic tutorial variants are run with `./Allrun monolithic`, and most
of them in parallel with `./Allrun monolithic parallel`. The tutorials with a
monolithic variant are:

- `ringAddedMass`, `blobInTreacle` and `cavityFlexibleBottom`;
- `collapsibleChannel`, with a non-conformal (AMI) interface and the
  conservative traction transfer;
- `TurekHron2006` (FSI3), with a non-conformal (AMI) interface and a
  `meshMotionTotalDisplacement` fluid mesh motion stiffened near the plate and
  the cylinder;
- `womersleyTube`, against the exact Womersley solution;
- `3dTube`, a 3-D pressure wave in an elastic tube;
- `mokLidDrivenCavity`, a very thin, very flexible membrane under a
  lid-driven cavity flow.

The verification drivers of `womersleyTube` (`Allverify --monolithic`),
`TurekHron2006` (`Allverify --coupling monolithic`) and `3dTube`
(`Allverify --coupling monolithic`) run their studies with the coupling.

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
outlet that is long enough for backflow not to matter. The coupling warns
about velocity and pressure conditions that switch with the direction of the
flow.

A pressure condition that depends on the outlet flow rate, such as
`windkesselPressure`, does not have this problem: the flux is set from the
current velocity before the pressure conditions are evaluated.

## Viscosity and Turbulence

The transport and turbulence models of the fluid are corrected once per time
step, after the solve, as by `newtonIcoFluid` on its own. The viscosity of a
non-Newtonian fluid, or the eddy viscosity, in the residual and in the
interface traction is then that of the velocity at the end of the previous
time step. This makes the solution first-order accurate in time where the
viscosity changes with time, although the time scheme is second order. The
steady solution is not affected.

In the test case `applications/test/quasiMonolithicNonNewtonian`, a power-law
fluid (`n = 0.5`) in a channel whose flow rate is ramped from zero over 1 s,
the pressure gradient at mid-ramp differs from its converged value by 1.1 %,
0.6 %, 0.3 % and 0.14 % with time steps of 0.02, 0.01, 0.005 and 0.0025 s. At
the end of the run, with constant flow rate, it is within 0.3 % of the exact
steady value.

The coupling has been tested with a power-law and a Carreau-Yasuda
(`BirdCarreau`) viscosity. Turbulence models are not verified with it. The
models, velocity and pressure conditions and `fvOptions` that `newtonIcoFluid`
does not support stop the run (see its README).

## Files

- `newtonQuasiMonolithicCouplingInterface.C` - Main implementation
- `newtonQuasiMonolithicCouplingInterface.H` - Class declaration

## Dependencies

- PETSc (with SNES support)
- `foamPetscSnesHelper` (PETSc SNES framework)
- `newtonIcoFluid` (fluid model with Newton-linearised formJacobian/formResidual)
- A velocity-based PETSc solid model (`nonLinearGeometryTotalLagrangianVelocity`
  or `linearGeometryVelocity`)
