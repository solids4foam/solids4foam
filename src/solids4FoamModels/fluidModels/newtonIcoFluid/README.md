# `newtonIcoFluid`

`newtonIcoFluid` is an incompressible Newtonian laminar fluid model that solves
the coupled velocity-pressure system with PETSc SNES. It is intended for cases
where the pressure-velocity coupling should be handled as one nonlinear system
instead of through the segregated PIMPLE loop used by `pimpleFluid`.

The model is selected in `constant/fluidProperties`:

```c++
fluidModel newtonIcoFluid;

newtonIcoFluidCoeffs
{
    predictor no;

    addDivPhiUDamping no;
    pressureScaleFactor 1.0;

    stabilisation
    {
        momentum
        {
            type        diffStencilLaplacian;
            scaleFactor 0.0;
        }

        pressure
        {
            type        RhieChow;
            scaleFactor 1.0;
        }
    }
}
```

The default pressure stabilisation is `RhieChow` with scale factor `1.0`. The
default momentum stabilisation is `diffStencilLaplacian` with scale factor
`0.0`, so it is inactive unless explicitly enabled. Older dictionaries that put
the stabilisation entries directly under `stabilisation` are interpreted as
pressure-stabilisation settings.

## User Notes

### PETSc Solver Setup

`newtonIcoFluid` solves the combined `Up` field. The unknown block layout is
`(Ux, Uy, p)` for 2-D and `(Ux, Uy, Uz, p)` for 3-D. PETSc options are normally
specified in the `Up` solver entry in `system/fvSolution`:

```c++
solvers
{
    Up
    {
        solver    petsc;

        options
        {
            snes_type newtonls;
            snes_linesearch_type l2;
            snes_rtol "1e-4";
            snes_stol "1e-4";
            snes_max_it "10";
            snes_monitor;
            snes_converged_reason;
            snes_mf_operator;

            ksp_type lgmres;
            ksp_gmres_restart "100";
            ksp_rtol "1e-2";
            ksp_pc_side right;
            ksp_converged_reason;
            ksp_max_it "400";
        }
    }
}
```

The `snes_mf_operator` option asks PETSc to use a matrix-free operator while
still allowing an assembled preconditioning matrix. This is the usual setup for
this model.

### Schur Fieldsplit Preconditioner

The most robust starting point is a PETSc Schur `fieldsplit` preconditioner.
For a 2-D case, the velocity fields are components `0,1` and pressure is
component `2`:

```c++
options
{
    snes_type newtonls;
    snes_linesearch_type l2;
    snes_rtol "1e-4";
    snes_stol "1e-4";
    snes_max_it "10";
    snes_monitor;
    snes_converged_reason;
    snes_mf_operator;

    ksp_type lgmres;
    ksp_gmres_restart "100";
    ksp_rtol "1e-2";
    ksp_pc_side right;
    ksp_converged_reason;
    ksp_max_it "400";

    pc_type fieldsplit;
    pc_fieldsplit_block_size "3";
    pc_fieldsplit_type schur;
    pc_fieldsplit_schur_factorization_type full;
    pc_fieldsplit_schur_precondition a11;

    pc_fieldsplit_0_fields "0,1";
    pc_fieldsplit_1_fields "2";

    fieldsplit_0_ksp_type preonly;
    fieldsplit_0_pc_type asm;
    fieldsplit_0_sub_pc_type ilu;
    fieldsplit_0_sub_pc_factor_levels "0";

    fieldsplit_1_ksp_type preonly;
    fieldsplit_1_pc_type hypre;
    fieldsplit_1_pc_hypre_type boomeramg;
    fieldsplit_1_pc_hypre_boomeramg_max_iter "1";
    fieldsplit_1_pc_hypre_boomeramg_strong_threshold "0.6";
    fieldsplit_1_pc_hypre_boomeramg_grid_sweeps_up "1";
    fieldsplit_1_pc_hypre_boomeramg_grid_sweeps_down "1";
    fieldsplit_1_pc_hypre_boomeramg_agg_nl "1";
    fieldsplit_1_pc_hypre_boomeramg_agg_num_paths "1";
    fieldsplit_1_pc_hypre_boomeramg_max_levels "25";
    fieldsplit_1_pc_hypre_boomeramg_coarsen_type HMIS;
    fieldsplit_1_pc_hypre_boomeramg_interp_type ext+i;
    fieldsplit_1_pc_hypre_boomeramg_P_max "1";
    fieldsplit_1_pc_hypre_boomeramg_truncfactor "0.3";
}
```

For a 3-D case, use block size `4`, velocity fields `"0,1,2"`, and pressure
field `"3"`.

### SIMPLE-Type Physics Preconditioner

The model also provides a `physics` PETSc preconditioner path that applies one
segregated SIMPLE-type correction through `newtonIcoFluid::precondition(...)`.
This is useful for benchmarking and tuning because it is cheap per application
and can reduce Krylov iterations. It may not always reduce wall time in
parallel, because the inner OpenFOAM pressure correction can dominate. No
tutorial currently uses it; the tutorials use the `fieldsplit` preconditioner
shown above.

Example PETSc options:

```c++
options
{
    snes_type newtonls;
    snes_linesearch_type basic;
    snes_rtol "1e-4";
    snes_stol "1e-4";
    snes_max_it "10";
    snes_monitor;
    snes_converged_reason;
    snes_mf_operator;

    ksp_type fgmres;
    ksp_gmres_restart "100";
    ksp_rtol "1e-2";
    ksp_pc_side right;
    ksp_converged_reason;
    ksp_max_it "400";

    pc_type physics;
    pc_physics_type model;
}
```

The preconditioner solves temporary `dU` and `dp` fields, so the corresponding
schemes and solver dictionaries must exist:

```c++
laplacianSchemes
{
    laplacian(nuEff,dU) Gauss linear corrected;
    laplacian(rAUf,dp) Gauss linear corrected;
}
```

```c++
solvers
{
    dU
    {
        solver          PBiCG;
        preconditioner  DILU;
        tolerance       0;
        relTol          0;
        minIter         1;
        maxIter         1;
    }

    dp
    {
        solver          GAMG;
        tolerance       0;
        relTol          0;
        minIter         1;
        maxIter         1;
        smoother        GaussSeidel;
        nPreSweeps      0;
        nPostSweeps     1;
        nFinestSweeps   1;
        scaleCorrection true;
        directSolveCoarsest false;
        cacheAgglomeration true;
        nCellsInCoarsestLevel 20;
        agglomerator    faceAreaPair;
        mergeLevels     1;
    }
}
```

The fixed-iteration settings intentionally do not require the inner `dU` and
`dp` solves to converge. This follows the usual physics-preconditioner pattern:
do a small amount of cheap approximate physics work and let the outer Krylov
solver correct the remaining error.

### Useful Model Controls

The following entries are read from `newtonIcoFluidCoeffs`:

- `predictor`: if enabled, extrapolates the velocity from old time levels before
  the PETSc solve.
- `addNewtonDivPhiU`: if enabled, the Jacobian also contains the Newton
  linearisation of `div(phi,U)` with respect to the flux (the tensor terms);
  by default only the segregated upwind `fvm::div(phi,U)` is inserted.
  With `-snes_mf_operator` the Jacobian is only the preconditioner, so the
  option changes the iteration counts, not the converged solution.
- `addDivPhiUDamping`: adds a semi-implicit damping term based on
  `div(phiAbs)`. The matrix uses `fvm::SuSp` so only the part that preserves
  the negative-diagonal momentum-block sign is added implicitly.
- `pressureScaleFactor`: scales the pressure-continuity residual and pressure
  Jacobian rows relative to the momentum rows.
- `scaleMixedPetScFields`: if `yes`, the PETSc pressure unknown is the scaled
  pressure `pHat = p/s`, which scales the pressure columns of the Jacobian.
  The scale `s` is set by `pressureUnknownScale` at the start of the run.
  Defaults to `no` (`s = 1`).
- `pressureUnknownScale`: with `scaleMixedPetScFields yes`, how `s` is set:
  `none` (the default, `s = 1`), `user` or `scalar` (`s` is
  `pressureUnknownScaleValue`, which must then be given), or `dynamicHead`
  (`s = 0.5*max|U|^2` of the initial velocity, or 1 if it is zero
  everywhere, with a warning).
- The transpose part of the viscous stress, `div(nuEff*dev2(T(grad(U))))`,
  is always included, explicitly in the momentum residual as in the
  `divDevReff` of `pimpleFluid`, in the wall pressure gradient (see Wall
  Pressure Gradient) and in the interface viscous force (see Interface
  Viscous Force). It needs `div((nuEff*dev2(T(grad(U))))) Gauss linear;` in
  `divSchemes`. The former `viscousStressTranspose` switch is ignored, with
  a warning.
- `maxTimeStepRetries`: maximum failed-PETSc-solve retry count when
  `adjustTimeStep` is enabled. A retry rolls back the shared `Time`, so it
  is only done for a standalone fluid: within any fluid-solid coupling
  (two-way or one-way) a failed solve stops the run.
- `stopOnPetscError`: passed to `foamPetscSnesHelper` to control whether PETSc
  errors abort immediately.
- `tolerateSnesNonConvergence`: if `yes`, accept SNES outcomes of
  `SNES_DIVERGED_MAX_IT` and `SNES_DIVERGED_LINE_SEARCH` as usable iterates
  and advance time. Intended for Picard-style runs that perform a small
  fixed number of nonlinear sweeps per step. Genuine numerical failures
  (NaN, function-domain, KSP divergence, dtol) still trigger the
  time-step-reduction retry path. With `adjustTimeStep`, the time step after
  an accepted step of this kind is set from its iteration count, as after a
  converged step. Defaults to `no`.
- `optionsFile`: optional PETSc options file name, defaulting to
  `petscOptions`.

On OpenFOAM.com, finite-volume options (`constant/fvOptions`, or
`constant/fluid/fvOptions` in FSI cases) acting on `U` are applied as a
momentum source per unit mass, e.g. a `vectorSemiImplicitSource` body force.
They enter the momentum residual and the wall pressure gradient (see Wall
Pressure Gradient). The assembled Jacobian (the preconditioner with
`-snes_mf_operator`) does not contain them; the matrix-free Jacobian action
does, through the residual.

The high-order residual (`highOrderCoeffs`) takes the fvOptions source in the
same way, as `fvOptions(U) & U`. An explicit source enters with its cell
values, so it is exact at any order when they are the cell averages of the
body force, as the `taylorGreenVortexSource` of the `decayingTaylorGreenVortex`
tutorial computes them. An implicit part multiplies the cell-average velocity,
which is only second order where its coefficient varies within a cell.

### Models and Conditions that Are Not Supported

The residual contains the viscous stress of an effective viscosity, the
momentum sources of `fvOptions`, and the flux of the current velocity. The
following would be left out of it without a sign in the results, and stop the
run with an error instead:

- laminar models with a stress of their own (`Maxwell`, `Giesekus`, `PTT`),
  Reynolds-stress and nonlinear eddy-viscosity turbulence models;
- `fvOptions` that constrain or correct the velocity: `meanVelocityForce`,
  `patchMeanVelocityForce`, `directionalPressureGradientExplicitSource`,
  `velocityDampingConstraint`, `limitVelocity`, `vectorFixedValueConstraint`
  and `vectorMapFieldConstraint` (OpenFOAM.com). Momentum sources, including
  porous zones given as an `explicitPorositySource`, are supported;
- velocity conditions that take their value from the flux of a pressure
  equation (`pressureInletVelocity`, `pressureNormalInletOutletVelocity`,
  `pressureDirectedInletVelocity`, `pressureDirectedInletOutletVelocity`,
  `pressurePIDControlInletVelocity`, `fluxCorrectedVelocity`), as there is no
  such equation and the velocity would keep its first value, and
  `flowRateOutletPressure`, whose correction of the flux would be lost.

The viscosity of a non-Newtonian fluid and the turbulence model are corrected
once per time step, after the solve.

`newtonIcoFluid` honours `relaxationFactors.equations.U` from
`system/fvSolution` by adding an implicit diagonal source to the
velocity `fvMatrix` before PETSc insertion:
`(1/alpha - 1)*fvm::Sp(UEqn.A(), U)`. This scales the segregated
velocity-equation diagonal from `D` to `D/alpha` without calling
`fvMatrix::relax()`, whose diagonal-dominance logic assumes a positive
diagonal and is not valid for this negative-diagonal Jacobian. With
`addNewtonDivPhiU`, the extra tensor terms from the Newton linearisation
of `div(phi,U)` are inserted directly into PETSc and are not modified by
the scalar diagonal relaxation. The pressure
stabilisation `rAUf` is still constructed from the upwind
laplacian-ddt-div approximation before optional `addDivPhiUDamping`
terms are added, since the damping term does not guarantee the same
diagonal sign.

`relaxationFactors.equations.p` is not honoured. For step-level
damping (analogous to a global relaxation factor) use
`snes_linesearch_damping` in the PETSc options.

Time-step adaptation uses controls in `system/controlDict`:

- `adjustTimeStep`, `maxDeltaT`, and `minDeltaT`
- `minTargetNIter` and `maxTargetNIter`
- `logTimeStepAdjustments`
- `timeStepLogFile`

## Developer Notes

### Class Responsibilities

`newtonIcoFluid` derives from both `fluidModel` and `foamPetscSnesHelper`.
`fluidModel` supplies the OpenFOAM fields and fluid-model interface.
`foamPetscSnesHelper` owns the PETSc SNES/KSP integration, solution vector,
backup vector, matrix callbacks, and custom `physics` preconditioner hook.

The constructor:

- constructs the base `fluidModel` and `foamPetscSnesHelper` for the `Up`
  field;
- creates the transport and turbulence models;
- reads density, pressure reference data, `pressureScaleFactor`, and PETSc
  behavior flags;
- creates default momentum and pressure stabilisation dictionaries if the user
  did not provide them;
- supports the older stabilisation dictionary layout by treating it as pressure
  stabilisation;
- creates the `momentumStabilisation` and `pressureStabilisation` runtime
  models.

### Main Time-Step Flow

`evolve()` is the top-level solve entry point:

1. Correct `U` boundary conditions and report Courant number.
2. Save the old time, old mesh points, time state, and PETSc solution backup so
   failed solves can be retried.
3. Optionally apply the old-time velocity predictor.
4. Move the mesh and rebuild `phi`, including relative flux correction for
   moving meshes.
5. Call `foamPetscSnesHelper::solve(true)`.
6. Accept a converged solve, or a tolerated max-iteration/line-search outcome
   when `tolerateSnesNonConvergence` is enabled. On other PETSc failures,
   restore the solution and time state, then reduce `deltaT` if
   `adjustTimeStep` is enabled.
7. Extract the accepted PETSc solution vector back into `U` and `p`.
8. Rebuild `phi` and correct transport and turbulence models.

`setDeltaT()` implements the SNES-iteration-based time-step adjustment. It uses
the previous SNES iteration count and convergence reason to reduce or increase
`deltaT`, and can write a small log of the adjustment history.

`restoreOldTimeState()` restores mesh points and field old-time states when a
PETSc solve fails and the time step needs to be retried.

### PETSc Vector Layout

`initialiseSolution()` and `initialiseJacobian()` delegate to
`foamPetscSnesHelper` with a cell-centred block size:

- 2-D: `blockSize_ = 3`, storing `(Ux, Uy, p)`;
- 3-D: `blockSize_ = 4`, storing `(Ux, Uy, Uz, p)`.

The helper functions `ExtractFieldComponents` and `InsertFieldComponents` map
between OpenFOAM fields and the PETSc vector. Momentum components start at
offset `0`; pressure is at `blockSize_ - 1`.

### Residual Assembly

`formResidual(f, x)` computes the nonlinear residual for a
given PETSc solution vector:

- copies velocity and pressure from `x` into `U` and `p`;
- corrects boundary conditions and updates `gradU`, `gradp`, and `phi`, the
  convecting flux, which is the flux of the current velocity (relative to the
  mesh motion on a moving mesh) both standalone and in the quasi-monolithic
  coupling. The former entries `forceImplicitFlux` and
  `fluidFluxExtrapolationAlgorithm1` are ignored, with a warning;
- computes the momentum residual from diffusion (`laplacian(nuEff, U)` plus
  the explicit transpose term `div(nuEff*dev2(T(grad(U))))`), pressure
  gradient, transient, advection, optional momentum stabilisation terms and
  the fvOptions source `fvOptions(U) & U` (OpenFOAM.com);
- computes the pressure residual from the divergence of the face flux
  `interpolate(U) & Sf`, the same flux that convects momentum, plus the
  pressure stabilisation;
- applies the pressure reference cell and `pressureScaleFactor`;
- inserts the cell residuals into the PETSc residual vector.

The pressure stabilisation uses `rAUf = -interpolate(1/A(U))` from an
auxiliary momentum equation (the diagonal `A` of the Jacobian's momentum
block is negative). This couples the pressure stabilisation strength to the
current momentum diagonal.

### Rhie–Chow Time History (`RhieChowTimeHistory`)

The momentum diagonal includes the transient term, so `rAUf` is proportional
to the time step for small steps. The pressure stabilisation, and with it the
discrete problem that the time integration converges to, then depends on the
time step. With a manufactured FSI solution on a fixed mesh, the differences
between solutions at successive time steps stop converging below about
`deltaT = 0.005` (solids4foam#749). Leaving the transient term out of `rAUf`
removes this, but the coefficient is then unbounded for slow, nearly inviscid
flows: the ring added-mass case loses about 21% of its amplitude per period.

`RhieChowTimeHistory yes` in `newtonIcoFluidCoeffs` keeps `rAUf` proportional
to the time step. It adds the time history of the correction to the face flux
(Choi 1999; Cubero and Fueyo 2007):

```text
phi = interpolate(U) & Sf - gamma |Sf| B
    + gamma |Sf| (c0 w^n - c00 w^(n-1))/deltaT
```

- `B` is the pressure stabilisation (`snGrad(p) - n & interpolate(grad(p))`,
  scaled).
- `gamma = 1/(interpolate(a_P) + c/deltaT)`, where `a_P` is the spatial
  (viscous and upwind convection) diagonal and `c`, `c0`, `c00` are the
  coefficients of the `backward` (or `Euler`) scheme of `ddt(U)`, with its
  Euler first step.
- `w^n` is the face-normal velocity correction accepted in time step `n`.

A converged steady solution then has `w = -B/interpolate(a_P)`, independent of
the time step.

Implementation notes:

- The history is stored as a velocity, so on a moving mesh it is multiplied by
  the current face area. It is kept on internal and coupled (processor,
  cyclic) faces only. On physical boundaries the correction `B` vanishes with
  gradient schemes that impose `n & grad(p) = snGrad(p)` there (`Gauss`,
  `leastSquares`). With other schemes (e.g. `leastSquaresS4f`) the boundary
  correction keeps no history.
- `w` is evaluated at the accepted solution with the residual's own flux,
  after each solve. It enters the history at the first residual evaluation of
  the next time step, so repeated solves within one time step overwrite it.
- `rhieChowW`, `rhieChowW0` and `rhieChowW00` are written at write times and
  read on a restart. A restart without them prints a warning, as its history
  starts from zero.
- The assembled pressure block uses the same `gamma`. The physics
  preconditioner keeps its own coefficient.

The option needs OpenFOAM.com, PETSc, and the `RhieChow` (or
`diffStencilLaplacian`) pressure stabilisation. It is off by default.

### Jacobian and Preconditioning Matrix

`formJacobian(jac, x)` assembles the matrix used by PETSc as
the preconditioning matrix:

- inserts the momentum block from an `fvVectorMatrix`;
- inserts the segregated upwind `fvm::div(phi,U)`, and, with
  `addNewtonDivPhiU`, its Newton tensor terms;
- computes `rAUf` from the momentum diagonal using the sign convention expected
  by the pressure block;
- inserts the pressure-stabilisation matrix;
- adds the wider `div(interpolate(grad(p)))` pressure-stabilisation
  contribution for `RhieChow` and `diffStencilLaplacian` pressure
  stabilisation. On non-coupled boundary faces the stabilisation flux of the
  residual, `snGrad(p) - (n & grad(p)_b)`, is zero, because the normal
  component of the boundary `grad(p)` is the boundary `snGrad`; neither part
  of its Jacobian (the Laplacian and the gradient interpolation) has
  boundary-face coefficients there, so the pressure block matches the
  residual's derivative on boundary cells;
- inserts the continuity coupling from velocity to pressure;
- inserts the pressure-gradient coupling from pressure to momentum.

This matrix is an approximation to the nonlinear residual Jacobian. The usual
PETSc setup uses `snes_mf_operator`, so PETSc applies the nonlinear operator
matrix-free and uses this assembled matrix as the preconditioner.
The explicit transpose viscous term is not in this matrix.

### Interface Viscous Force

`patchViscousForce` returns the boundary flux of the residual's viscous terms,
`rho*(nuEff*snGrad(U) + n & nuEff*dev2(T(grad(U))))`, so the force on the
solid is the momentum the fluid loses. The transpose part, `mu*grad(u & n)` at
the wall, vanishes on a stationary no-slip wall, but not on a deforming wall,
where it is part of the physical traction. Without it (the former default),
the monolithic wall motion of `womersleyTube` is offset from the partitioned
solutions by an amount that does not vanish with mesh or time-step refinement
(wall phase 4.8e-4 rad at m1, m2 and m4).

On boundaries with a prescribed velocity (no-slip walls, the FSI interface
whatever its patch type, e.g. `patch` in TurekHron2006, and inlets), the
boundary value of the transpose stress is set from the wall velocity: it is
`n*q` with `q = nuEff*((I - n n) & (G_s & n) - n*tr(G_s))`, where `G_s` is the
surface gradient of the wall velocity vector. This is `n & grad(U)^T` at fixed
`n` with the normal derivative of the normal velocity taken from continuity
(zero velocity divergence); the stored tensor `n*q` only serves this normal
flux, its own trace is not zero. `G_s` is a least-squares fit to the
neighbouring faces of the wall patch, with tangential distance vectors and
inverse-square-distance weights: it is zero for a rigid translation (also on a
curved wall) and exact for a linear wall velocity on any face spacing. On a
one-cell wedge the images of each face across the wedge planes are added as
neighbours, which supplies the circumferential derivatives (the `U_r/R` part of
the surface divergence): the image of the face centre is its reflection across
the wedge plane, so no assumption on the position of the axis is made, and the
image of the velocity its rotation by the wedge transformation. Neighbours
across a sharp edge of the patch (normals more than 45 degrees apart) are not
used, so a curved wall needs adjacent face normals within 45 degrees (at least
eight faces per turn). A tangential direction that the neighbours do not resolve
(the empty direction of a 2-D case, or nearly collinear neighbours: eigenvalue
of the distance tensor below 1e-6 of the largest) gets a zero derivative rather
than an extrapolated one. The neighbours are the edge neighbours in the whole
patch: on a patch with faces on more than one processor the fit addresses them
in a global copy of the patch (`globalPolyPatch`, as the FSI coupler uses for
the interface), whose face centres and normals are gathered when the mesh moves
and whose wall velocity is gathered once per evaluation (one global sum of the
patch velocity per split patch), so that serial and parallel runs give the same
wall values to round-off. The fit is still one-sided at cyclic and symmetry
patches. The same value enters the momentum residual's wall flux and the
traction, so the traction stays the fluid's own discrete wall flux. Evaluated
instead from the boundary value of `grad(U)`, whose tangential derivatives come
from the adjacent cell values, the term carries the near-wall discretisation
error of the cell velocity: on the stationary `blobInTreacle` wall it gave a
spurious transpose force of 0.6%, 0.39% and 0.22% of the interface load on the
x1, x2 and x4 meshes, decaying at order 0.6–0.8. With the wall evaluation it is
zero there; on `womersleyTube` m2 n200 the monolithic wall phase and attenuation
are within 2e-5 of the Robin–Neumann ones. `pimpleFluid` evaluates `n &
-devReff` from `grad(U)`, so the two tractions are the same expression only away
from these walls (and only with gradient schemes that impose `n & grad(U) =
snGrad(U)` on the boundary, such as `leastSquares`; `leastSquaresS4f` does not).

The gradient, the transpose stress, its divergence, the viscous Laplacian and
`ddt(U)` are evaluated once per velocity state and cached: the cache compares
the velocity (internal and boundary values), the mesh points, the time index
and the time step with those of the last evaluation, with the decision agreed
across processors. At the first use after the solution is unpacked
(`unpackSolution`), it also compares the inputs it does not hold: the boundary
`snGrad` of the velocity, from which the gradient schemes take the boundary
normal gradient, and which a condition may evaluate with the registered
`grad(U)` that the last evaluation replaced (`fixedValueCorrected`,
`newMovingWallVelocity`), and the flux, with which a scheme may interpolate.
The fields are then reused only if a new evaluation would give the same. The
cache is invalidated explicitly for changes it cannot see: the old-time state
restored by `restoreOldTimeState`, the viscosity after the transport and
turbulence corrections, and, at the next `unpackSolution`, the registered
`grad(U)` that the high-order residual replaced by the least-squares gradient.
A residual at an unchanged state, such as the one the quasi-monolithic
coupling evaluates just after the interface pressure gradient, reuses the
cached fields, unless a velocity condition's `snGrad` depends on `grad(U)`
(`newMovingWallVelocity` on a non-orthogonal mesh), when the fields are
evaluated again. The gradient is written
to the registered `grad(U)` of the fluid model before the other fields are
evaluated, because boundary conditions may look it up in their `snGrad` (the
non-orthogonal correction of `decayingTaylorGreenVortexVelocity`), which
the viscous Laplacian calls on the walls: evaluated with the gradient of the
previous iterate, the Laplacian is inconsistent with the Newton iterate and
the line search fails (decayingTaylorGreenVortex). The momentum residual and
the interface traction share these fields; the wall pressure gradient uses the
face evaluation of `wallNormalMomentum` (see Wall Pressure Gradient). The
mesh-dependent part of the surface fit (neighbours, weighted tangential
distances, regularised inverse) is precomputed per fixed-velocity patch and
reused until the mesh points change.

### Wall Pressure Gradient

This is opt-in, with `momentumBalanceWallPressure yes;` in
`fluidProperties` (default `no`, which keeps the gradient given, as before);
the quasi-monolithic coupling needs it for its interface. It then applies to
every wall patch where `p` is exactly `fixedGradient` or
`fixedGradientCorrected` and `U` is `fixedValue` (or derived from it), and
each such patch is listed in the log at start-up. A prescribed wall pressure
gradient then needs a condition of another type, e.g. `uniformFixedGradient`,
which keeps its gradient. For `fixedGradientCorrected`
the registered `grad(p)` is first set from the current pressure, so that its
value `p_P + (k & grad(p)_P) + g/deltaCoeffs`, the pressure at the face centre,
and the interface traction depend on the current iterate only (see
Non-Orthogonal Walls and Interfaces).

A plain `fixedGradient` pressure on a wall with fixed velocity, such as the FSI
interface of the monolithic tutorials, has its gradient set from the normal
momentum equation at the wall faces,
`n & (div(nuEff*(grad(U) + T(grad(U)))) - ddt(U)_wall + f)`
(`updatePressureGradientBoundary`), where `f` is the fvOptions body force in
the adjacent cells. The viscous term is evaluated at the faces by
`wallNormalMomentum`, as for the `movingWallPressure` and
`elasticWallPressure` conditions of the partitioned solvers: for a
divergence-free velocity its normal component is `-nuEff*n & curl(omega)`,
with `omega = curl(U)`, which Stokes' theorem gives from the circulation of
the wall vorticity round each face. (The finite volume viscous operators of
the wall cell have an O(1) truncation error in their normal component, which
would make the wall pressure only first-order accurate.)

On `blobInTreacle` (steady state at `t = 10 s`, x1/x2/x4 meshes), the
monolithic minus partitioned top-point displacement is -0.48%, -0.23% and
-0.12%, and the final force -1.42%, -0.74% and -0.42%: the difference halves
with each refinement. (The x4 partitioned run is taken at `t = 9.69 s`, where
the solution is steady; its IQN-ILS coupling then reaches the iteration
limit.) The Richardson extrapolations of the monolithic series with this
evaluation and with the finite volume operators of the wall cell agree to
0.02%, and are within 0.05% (displacement) and 0.25% (force) of that of the
partitioned series. The difference comes mainly from the partitioned
`zeroGradient` interface pressure (first order), and also from the face
interpolation of U (`skewCorrected linear` in the monolithic continuity flux,
plain linear in `pimpleFluid`'s `flux(HbyA)`) and the different face-flux
construction. (The tutorial schemes are unchanged here; on TurekHron2006 the
interpolation of U has a large effect on the coarse meshes.)

### Non-Orthogonal Walls and Interfaces

When the cells next to a wall or the FSI interface are non-orthogonal (e.g. an
interface that tilts against the ALE mesh columns), use the same boundary
treatment as the solid models:

```text
// system/fluid/fvSchemes
gradSchemes
{
    default            leastSquares;
    grad(U)            leastSquaresS4f;
    grad(p)            leastSquaresS4f;
}
laplacianSchemes { default Gauss linear corrected; }
snGradSchemes { default corrected; }

// 0/fluid/U: walls and interface
type            fixedValueCorrected;

// 0/fluid/p: walls and interface (momentum-balance pressure)
type            fixedGradientCorrected;
```

Set `leastSquaresS4f` per field, not as `default`: other gradients of the case,
such as `grad(cellDisplacement)` of the mesh motion solver, have no
`useBoundaryFaceValues_<field>` list and stop the run.

Why: on OpenFOAM.com `fvPatch::delta()` is the normal projection `(n & d) n`
of the face-cell vector `d` for non-coupled patches, so `leastSquares`,
`snGrad` and the Laplacian read a boundary value at the projected point
`C + (n & d) n`. With `k = d - (n & d) n` non-zero this gives, on a plain
`fixedValue`/`fixedGradient` setup, first-order interface tractions
(solids4foam #747, #716):

- `leastSquaresS4f` places fixed values at the face centre and does not read
  the momentum-balance pressure patch, so the wall-cell gradients of `U` and
  `p` are consistent (as for the solid's `D`);
- `fixedValueCorrected` corrects the wall `snGrad` with `k & grad(U)`, which
  goes into the momentum residual, the wall pressure gradient and
  `patchViscousForce` alike;
- `fixedGradientCorrected` gives the pressure at the face centre, which
  `patchPressureForce` passes to the solid.

`fixedGradientCorrected` on a momentum-balance wall needs `leastSquaresS4f`
for `grad(p)`, which does not read its value; with another scheme the solver
stops at start-up (`leastSquares` reads the value at the projected point, which
is inconsistent and makes the residual depend on the previous iterate). The
recipe has been verified on OpenFOAM.com only; on the other forks
`momentumBalanceWallPressure yes` stops the run at start-up.

On a manufactured FSI solution whose interface tilts by up to 13°, the recipe
makes the fluid's interface traction second order (fluid alone with
the exact interface motion, n16 to n128: orders 1.94, 2.01, 1.63 against 1.53,
1.25, 1.09) and halves the coupled traction error.

### Model-Side Physics Preconditioner

`precondition(y, x)` implements the custom model-side path used by
`pc_type physics` with `pc_physics_type model`:

1. Create temporary fields `dU` and `dp`.
2. Extract the momentum and pressure components of the incoming PETSc vector
   into OpenFOAM source fields.
3. Assemble and solve an approximate momentum correction equation for `dU`
   using `mesh.solverDict("dU")`. The convection term is left out with
   `convection no`, as in the residual; `dU` needs an asymmetric linear
   solver, e.g. `PBiCGStab`, in either case.
4. Build `rAUf` from the momentum diagonal.
5. Assemble and solve the pressure correction equation for `dp` using the
   pressure-stabilisation Jacobian and `mesh.solverDict("dp")`.
6. Correct `dU` with `rAU*grad(dp)`.
7. Insert `dU` and `dp` back into the PETSc output vector.

The preconditioner intentionally leaves some higher-order and tensor
contributions to the assembled PETSc matrix path; it is designed to be cheap
and useful as a physics-based approximation rather than a full exact inverse.

For consistency checks, compare this model PC against the assembled operator PC
path in `foamPetscSnesHelper` by using `pc_physics_type operator`. If the
assembled operator is solved exactly, Krylov iterations should approach one;
larger counts usually indicate matrix-free/assembled-operator inconsistency or
boundary/parallel-stencil gaps.

### Related Files

- `src/solids4FoamModels/numerics/foamPetscSnesHelper`
- `src/solids4FoamModels/numerics/stabilisationModels`
- `tutorials/fluids/decayingTaylorGreenVortex/system/fvSolution`
