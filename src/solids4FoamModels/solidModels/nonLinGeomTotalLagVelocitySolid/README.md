---
sort: 17
---

# nonLinGeomTotalLagVelocitySolid

This page documents the velocity-based total-Lagrangian solid model. The
runtime type is:

```text
nonLinearGeometryTotalLagrangianVelocity
```

Its linear-geometry variant, `linearGeometryVelocity`
(`linGeomVelocitySolid`), is described at the end of this page.

The model assumes finite strains and rotations. Its unknown is the velocity
field `U`; the total displacement `D` follows from `U` by time integration.
The equations are written in the total Lagrangian frame, so the mesh is not
moved during the solution procedure. The stress is computed by the run-time
selectable mechanical law.

---

## User Guide

### What this model solves

The model solves the momentum equation

$$
\rho \frac{\partial \boldsymbol{u}}{\partial t}
= \nabla \cdot \boldsymbol{P}(\boldsymbol{d}) + \rho \boldsymbol{g}
- c \rho \boldsymbol{u}
$$

for the velocity $$\boldsymbol{u}$$ (`U`), where $$c$$ is `dampingCoeff`.
Both time derivatives use the second-order backward (BDF2) scheme with the
same coefficients:

$$
\frac{\partial \boldsymbol{u}}{\partial t} \approx
\frac{c_t \boldsymbol{u}^{n+1} - c_{t,0} \boldsymbol{u}^{n}
+ c_{t,00} \boldsymbol{u}^{n-1}}{\Delta t},
\qquad
c_t \boldsymbol{d}^{n+1} - c_{t,0} \boldsymbol{d}^{n}
+ c_{t,00} \boldsymbol{d}^{n-1} = \Delta t\, \boldsymbol{u}^{n+1}
$$

The second relation gives the displacement at the new time from the velocity
at the new time, so the stress, the inertia and the traction are all
evaluated at the new time. The scheme is second order in time and damps
high-frequency modes.

- The first time-step of a run started from time index 0 is a backward Euler
  step ($$c_t = c_{t,0} = 1$$, $$c_{t,00} = 0$$). Every later step is BDF2,
  with variable time-step coefficients. The model forms the derivative itself
  rather than with `fvc::ddt(U)`, whose start-up differs between OpenFOAM
  forks, so the result is the same on every fork.
- The nonlinear system is solved with PETSc SNES. The assembled Jacobian is
  a compact-stencil approximation (a Laplacian with the implicit stiffness
  plus the inertia and damping terms), which is intended as the
  preconditioning matrix of a Jacobian-free Newton-Krylov solve
  (`snes_mf_operator`).
- The momentum equation includes `fvOptions` sources on OpenFOAM.com, as in
  `nonLinGeomTotalLagTotalDispSolid`. The assembled Jacobian omits them.

### Supported solution algorithms

| Value | Meaning | Notes |
| --- | --- | --- |
| `PETScSNES` | Nonlinear solve via PETSc SNES | Required; needs PETSc |

Any other `solutionAlgorithm` stops the run with an error. The PETSc options
are read from the `U` entry of `solvers` in `system/fvSolution` (see the
`cantileverVibration` tutorial), or from the file named by `optionsFile`.

### Options

The following entries of the coefficients sub-dictionary are relevant:

| Entry | Default | Relevance |
| --- | --- | --- |
| `solutionAlgorithm` | `implicitSegregated` | Must be `PETScSNES` |
| `velocityBasedMomentumStabilisation` | `false` | See below |
| `tractionPatchSurfaceGradient` | `false` | Traction-face area, see below |
| `highOrderCoeffs` | none | High-order residual, see below |
| `dampingCoeff` | `0` | Damping in the momentum equation |
| `restart` | `false` | Needed to restart, see below |
| `stabilisation` | auto-created if absent | Momentum stabilisation |
| `optionsFile` | `petscOptions` | PETSc options file |
| `stopOnPetscError` | `true` | Stop if PETSc reports an error |
| `predictor` | `false` | No effect; a warning is given if set |
| `solvePressure` | `false` | Not implemented; `true` stops the run |

#### `velocityBasedMomentumStabilisation`

The momentum stabilisation adds, at each internal face, the difference
between the compact and the interpolated normal gradient of a field, times
the `scaleFactor` of the `stabilisation` `momentum` sub-dictionary (by
default `diffStencilLaplacian` with `scaleFactor 0.1`). It vanishes as the
mesh is refined.

- `false` (default): the stabilisation is formed from the displacement at the
  new time, `DImplicit`, and scaled by the implicit stiffness `impK`, as in
  the displacement-based models.
- `true`: it is formed from the velocity `U` and scaled by
  $$\sqrt{\rho K}/\Delta$$, where $$K$$ is `impK` and $$\Delta$$ is the
  `deltaCoeffs` of the face, i.e. $$\sqrt{\rho K}\,|\boldsymbol{d}_f|$$. This
  is a dissipative, viscous-like term, which damps the highest-frequency
  modes of the mesh and vanishes for a linear velocity field. The
  stabilisation dimensions are set for `U`.

#### `highOrderCoeffs`

The high-order residual is enabled with `highOrderResidual true;` in the
`highOrderCoeffs` sub-dictionary, which must also define the `displacement`
reconstruction, as in the `plateHole` tutorial
(`constant/solidProperties.highOrder`). It is available for
`nonLinearGeometryTotalLagrangianVelocity` only.

With the high-order residual, the inertia and damping terms are the cell
averages of the reconstructed acceleration and velocity, from
`leastSquaresScheme::cellAverageValues()`, rather than their values at the
cell centres (see the `pointLeastSquares` README). The averaging weights are
constant, so this equals the backward scheme applied to the cell averages of
the velocity. For `kExactLeastSquares`, whose unknowns are cell averages, the
values are used as they are.

#### `tractionPatchSurfaceGradient`

As in `nonLinGeomTotalLagTotalDispSolid`: the tangential rows of the
displacement gradient on traction patches are taken from the surface
gradient of the displacement over the face, so that the deformed area and
normal of the traction are second-order accurate. It is not used with
`highOrderResidual`, which evaluates the gradient at the face quadrature
points, nor by `linearGeometryVelocity`.

### Required schemes

- `ddtSchemes`: `ddt(U)` must be `backward`. The model applies the backward
  scheme itself; the check keeps any other evaluation of `ddt(U)`, e.g. by a
  coupling, consistent with it.
- `gradSchemes`: `grad(D)`, `grad(DImplicit)` (unless the high-order
  residual is used) and, with `velocityBasedMomentumStabilisation`,
  `grad(U)` must all be `leastSquaresS4f`. With `default leastSquaresS4f;`
  this holds; a per-field entry for `grad(D)` alone does not set the others,
  and the run stops with an error naming the entry.

Minimal example:

```text
ddtSchemes
{
    default         backward;
}

d2dt2Schemes
{
    default         backward;
}

gradSchemes
{
    default         leastSquaresS4f;
}
```

### Required fields and boundary conditions

The model needs both `0/D` and `0/U`:

- `0/D` holds the boundary conditions that apply the loads and constraints,
  as for the displacement-based models: `fixedDisplacement`,
  `solidTraction`, `solidSpringDashpot`, `fixedDisplacementZeroShear`,
  `normalDisplacementZeroShear`, `symmetry`, `slip`, and constraint types such
  as `wedge`, `empty` and `processor`.
- `0/U` holds the initial velocity and conditions that match those of `D`:
  - where the displacement is prescribed, a `fixedValue` velocity equal to
    its rate (`uniform (0 0 0)` for a clamp);
  - on traction and `solidSpringDashpot` patches, `zeroGradient`; the
    traction is applied through the conditions of `D`;
  - on constraint patches, the same constraint type as `D`.

On the prescribed-displacement patches the new-time displacement takes the
values of `D`, so the velocity condition there only enters the velocity-based
stabilisation and the time derivative of `U` on the boundary.

The spring and dashpot of `solidSpringDashpot` use the displacement at the new
time given by the velocity, so they are implicit, also with the high-order
residual. The dashpot velocity is that of the condition, the backward-Euler
rate of the displacement, not `U`. Their stiffness is also added to the
diagonal of the approximate Jacobian, so a body held by springs only can be
solved when its inertia is small.

Minimal `constant/solidProperties`:

```text
solidModel     nonLinearGeometryTotalLagrangianVelocity;

nonLinearGeometryTotalLagrangianVelocityCoeffs
{
    solutionAlgorithm   PETScSNES;
}
```

### Restarting

A restart needs the old-time displacements of the start time, which are
written only with

```text
    restart     yes;
```

in the coefficients sub-dictionary, from the start of the run. A run started
from a time index above 0 without it stops with an error. With
`restart yes`, the model also writes the implicit stiffness and its
interpolation (`impK`, `interpolate(impK)`), which are frozen at the start of
the run, and reads them back on a restart, as
`nonLinGeomTotalLagTotalDispSolid` does. `interpolate(impK)` is read as its
magnitude, since `decomposePar` of OpenFOAM.org and foam-extend negates
every `surfaceScalarField` on the processor faces it flips, so a restart may
change the decomposition. The first step of a restart is a
BDF2 step, so a restarted run repeats the steps of an uninterrupted one.
Keep `deltaT` unchanged on a restart: the first step after it takes the
previous time-step from the time controls, which by then hold the new value,
as OpenFOAM's own `backward` scheme does.

### Output fields

The model writes `D`, `U`, `pointD`, `sigma` and the usual `solidModel`
fields. `DD`, `grad(D)`, `grad(DD)` and `pointDD` are updated every step, as
in the displacement-based models. `F` is written by the nonlinear model; it
stays the identity for `linearGeometryVelocity`.

---

## Developer Notes

### Class role

`nonLinGeomTotalLagVelocitySolid` inherits from `solidModel` and
`foamPetscSnesHelper`. The PETSc solution vector holds the cell velocities.

### Main control flow

- `formResidual()` copies the PETSc vector into `U`, forms the new-time
  displacement `DImplicit` from it (`updateDImplicit()`), evaluates its
  gradient, the deformation gradient and the stress, forms the face forces
  with the stabilisation and the traction conditions
  (`enforceTractionBoundaries()`), and returns
  `div(force) + rho*(g - ddtU(U) - dampingCoeff*U)`, times the cell volumes.
- `formJacobian()` assembles `laplacian(impKf*k, U) - (rho/k)*U` and the
  damping term, where `k = DImplicitVelocityCoeff()` is
  $$\Delta t / c_t$$, the derivative of the new-time displacement with
  respect to the velocity.
- After the SNES solve, `updateDisplacement()` sets `D`, `grad(D)`, the
  stress, `DD`, `grad(DD)`, `pointD` and `pointDD` from the converged
  velocity. A coupling that moved a fluid mesh with a predicted displacement
  calls it after its own solve.
- `backwardCoeffs()` holds the backward coefficients and the start-up rule.
  `ddtU()`, `updateDImplicit()` and `DImplicitVelocityCoeff()` all use it.

---

## linGeomVelocitySolid

The runtime type is:

```text
linearGeometryVelocity
```

It is the same model with linear geometry: the small-strain stress is
computed from `grad(D)` with the mechanical law's small-strain update, and the
traction is applied on the undeformed faces. The time integration, options,
schemes, fields and restart are as above, except that:

- `highOrderResidual` is not available, and stops the run if set;
- `tractionPatchSurfaceGradient` has no effect.

Minimal `constant/solidProperties`:

```text
solidModel     linearGeometryVelocity;

linearGeometryVelocityCoeffs
{
    solutionAlgorithm   PETScSNES;
}
```
