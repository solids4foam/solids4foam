---
sort: 1
---

# linGeomTotalDispSolid

This page documents the linear-geometry total-displacement solid model.
The runtime type is:

```text
linearGeometryTotalDisplacement
```

The model assumes small strains and small rotations, and solves for the total
displacement field `D`. The stress is computed by the run-time selectable
mechanical law, so the model is not tied to one specific constitutive law.

---

## User Guide

### What this model solves

`linGeomTotalDispSolid` is the standard small-deformation solid solver in
solids4foam. It:

- solves the linear momentum equation in linear-geometry form;
- uses total displacement `D` as the primary unknown;
- computes displacement increments `DD`, point displacement `pointD`, point
  displacement increment `pointDD`, velocity `U`, gradient fields, and stress
  fields as part of the standard solidModel workflow;
- uses the selected mechanical law to calculate stress;
- supports segregated implicit, PETSc SNES, and explicit time integration.

The model is suitable when changes in geometry are small enough that the mesh
can be treated as undeformed for the governing equations.

### Supported solution algorithms

The `solutionAlgorithm` entry in the coefficients sub-dictionary selects how
the equations are solved:

| Value | Meaning | Notes |
| --- | --- | --- |
| `implicitSegregated` | Default segregated solve | Recommended |
| `PETScSNES` | Nonlinear solve via PETSc SNES | Requires PETSc |
| `explicit` | Explicit time integration | Time-step limited by stability |
| `implicitCoupled` | Not implemented here | Do not select this value |

The runtime type name for this class is `linearGeometryTotalDisplacement`.

### Important inherited options

The following `solidModel` options are particularly relevant here:

| Entry | Default | Relevance |
| --- | --- | --- |
| `solutionAlgorithm` | `implicitSegregated` | Selects the solver path |
| `dampingCoeff` | `0` | Damping for momentum and explicit updates |
| `predictor` | `false` | Linear predictor for `D` at new time steps |
| `optionsFile` | `petscOptions` | PETSc options file name |
| `stopOnPetscError` | `true` | Stop if PETSc reports an error |
| `jacobian` | `compact` | SNES Jacobian (see the note below) |
| `jacobianCheck` | `false` | Check every finite-difference build |
| `jacobianCheckTolerance` | `1e-4` | Finite-difference check tolerance |
| `relaxationMethod` | `fixed` | Under-relaxation method |
| `restart` | `false` | Writes extra fields needed for a consistent restart |
| `writeResidualField` | `false` | Writes a residual field during output |
| `stabilisation` | auto-created if absent | `momentum` always used |
| `cellDisplacements` | optional | Internal-cell displacement constraints |
| `solvePressure` | `false` | Pressure unknown, only with `PETScSNES` |
| `timeStepIndependentPressureStabilisation` | `false` | See below |

`jacobian colouredFiniteDifference` replaces the compact approximate Jacobian
of the PETSc SNES path by a coloured finite-difference Jacobian of the
residual; see
`numerics/foamPetscSnesHelper/colouredFiniteDifferenceJacobian/README.md`.

For `stabilisation`, the code will create a default dictionary if none is
provided. The `momentum` sub-dictionary is always used. The `pressure`
sub-dictionary is only used when `solvePressure` is enabled. The default
sub-model is `diffStencilLaplacian` with `scaleFactor 0.1`. The old flat
format is not accepted.

### Convergence of the segregated loop

The `implicitSegregated` loop stops when any of `rTol`, `aTol` and `sTol` is
met:

| Entry | Default | Description |
| --- | --- | --- |
| `rTol` | `1e-06` | Residual relative to that of the first corrector |
| `aTol` | `1e-50` | Absolute residual |
| `sTol` | `1e-10` | Change in `D` relative to `D`, as L2 norms |
| `divTol` | `1e6` | Stop if the residual grows by this factor |
| `nCorrectors` | `10000` | Maximum number of outer correctors |
| `stopOnError` | `yes` | Stop on divergence or at `nCorrectors` (NaN always) |
| `infoFrequency` | `100` | Frequency for solver progress output |

The residual is the initial residual of the `D` linear solver. The older
`solutionTolerance` and `alternativeTolerance` entries are not read; a case
that sets them stops with an error. The `PETScSNES` path is controlled by the
PETSc options instead.

### Pressure coupling special case

This model can also solve for pressure by enabling:

```text
solvePressure true;
```

This is a special case and is only supported when `solutionAlgorithm` is
`PETScSNES`. When pressure solving is enabled:

- the PETSc solution vector includes `p` as an extra unknown;
- the model uses the pressure stabilisation sub-model;
- the code enforces the `PETScSNES` path at construction time.

The mechanical law is asked for its stress without its volumetric response
(`K tr(epsilon)` for `linearElastic`), which the solved pressure replaces:
`sigma = sigma_law - p I`.

Parallel runs are supported across `processor` patches. The assembled mixed
Jacobian blocks recognise only that patch type: a mesh with any other coupled
patch (`cyclic`, `cyclicAMI`, `cyclicACMI`, or the `processorCyclic` patches
that decomposing a cyclic mesh creates) stops in the first Jacobian assembly,
in serial or parallel.

If `solvePressure` is `false`, the `stabilisation/pressure` sub-dictionary is
ignored.

In other words, `solvePressure true` is not a general option for the
segregated or explicit paths.

### Time-step dependence of the pressure stabilisation

The face coefficient of the pressure stabilisation is the reciprocal of A, the
diagonal of the approximate momentum equation
`laplacian(impK, D) - rho*d2dt2(D)`. A contains the inertia, `c*rho/dt^2`, so
the coefficient falls as the time step falls, and with it the stabilisation:
once `dt` is well below `h*sqrt(rho/impK)`, it is proportional to `dt^2`. On a
fixed mesh, the solution then converges in time to that of the scheme without
pressure stabilisation, and refining the time step changes the spatial error.

```text
timeStepIndependentPressureStabilisation yes;
```

leaves the inertia out of A (default `no`). The coefficient is then that of a
static analysis, bounded by about `h^2/impK`, in the residual and in the
approximate Jacobian. The term adds a compressibility at the mesh scale to the
constraint between `p` and the volume change. It adds no damping to the
resolved modes, because that constraint has no time derivative.

At small time steps, the stabilisation is then larger than the default. It
reduces the grid-scale oscillations of `p`, but it can increase the spatial
error where the inertia dominates the motion, as in a soft material that moves
fast. In a dynamic manufactured solution of this kind, the displacement error
was about 2.8 times that of the default with the `RhieChow` model and
`scaleFactor 1`, and 1.2 to 1.3 times with `scaleFactor 0.1`. Reduce the
pressure `scaleFactor` in such cases.

The option requires `solvePressure`. The solid models without this formulation
stop with an error if it is set.

```warning
Check the stability for time steps much smaller than the time a shear wave
takes to cross a cell, `dt < 0.3*h*sqrt(rho/mu)`. Near the boundaries, the
discrete operators are not symmetric, which makes some grid-scale modes grow.
The default coefficient keeps these modes at high frequencies, where
`backward` damps them. With the option on they have lower frequencies, and
`backward` may not damp them. In a 2-D cantilever with a Poisson's ratio of
0.4999, the `RhieChow` pressure stabilisation was unstable below this limit.
The `JamesonSchmidtTurkel` model has a slower growth and a lower limit, and a
larger momentum stabilisation lowers it further.
```

### Mixed system scaling

The displacement and pressure unknowns, and the momentum and pressure
equations, can differ by many orders of magnitude, which degrades the
matrix-free (MFFD) differencing step and the linear solves; without scaling,
the linear solves of the `manufacturedSolution` mixed case fail to converge on
refined meshes. With `solvePressure true` the mixed PETSc system is therefore
always scaled by s, the volume average of the implicit stiffness `impK`, the
laws' deviatoric scalar tangent ((4/3) mu for `linearElastic`), set once at
construction: the PETSc pressure unknown is pHat = p/s and the pressure rows
of the residual are multiplied by s.

The scaled system has the same roots, so the converged D and p are
unchanged; only the conditioning, and the norm used by the nonlinear stopping
test, change. The assembled matrix, which is an approximate preconditioning
matrix (the Newton operator is matrix-free with `snes_mf_operator`), is
transformed consistently: A_Dp and A_pD are multiplied by s and A_pp by s², in
every cell, boundary and processor coefficient. The OpenFOAM `p` field is
always the physical pressure. Because the pressure rows are multiplied by s,
`snes_atol`, and `snes_rtol` when the initial pressure residual dominates,
are measured in the scaled norm.

One scale is used for the whole mesh. Where `impK` varies by more than a
factor of two, as it can between materials, a warning gives its range: the
stiffer and softer regions are then not balanced equally, which can slow the
nonlinear or linear solves.

### Explicit-solve time-step control

When `solutionAlgorithm explicit` is selected, the solver updates `deltaT`
automatically from the estimated elastic wave speed and the mesh spacing. The
time-step scaling uses `maxCo` from `controlDict`, with a default of `0.1` if
it is not set.

### Recommended dictionary setup

Minimal example for `constant/solidProperties`:

```text
solidModel        linearGeometryTotalDisplacement;

linearGeometryTotalDisplacementCoeffs
{
    solutionAlgorithm   implicitSegregated;

    predictor           false;
    dampingCoeff        [0 0 -1 0 0 0 0] 0;
    relaxationMethod    fixed;

    nCorrectors         10000;
    rTol                1e-06;
    infoFrequency       100;

    restart             false;
    writeResidualField  false;

    solvePressure       false;

    stabilisation
    {
        momentum
        {
            type        diffStencilLaplacian;
            scaleFactor 0.1;
        }

        pressure
        {
            type        diffStencilLaplacian;
            scaleFactor 0.1;
        }
    }

    // Optional:
    // cellDisplacements
    // {
    //     ...
    // }
}
```

If `solvePressure` is enabled, add:

```text
    solvePressure        true;
```

If `solutionAlgorithm` is `PETScSNES`, also ensure the case provides the PETSc
options file expected by `optionsFile` (default name: `petscOptions`), unless
you override that name in the coefficients sub-dictionary.

### Required fields and boundary conditions

At minimum, the model expects:

- `D` in the time directory;
- `solidProperties` in `constant`;
- `g` in `constant`;
- a compatible mechanical-law configuration for the chosen material model.

The base `solidModel` infrastructure also manages `DD`, `pointD`, `pointDD`,
`grad(D)`, `grad(DD)`, `sigma`, and related restart fields as needed.

### Field glossary

The main fields you will typically see in the output are:

- `D`: total displacement field at cell centres.
- `DD`: displacement increment, defined as `DD = D - D.oldTime()`.
- `pointD`: total displacement interpolated to the mesh points.
- `pointDD`: point displacement increment, defined as
  `pointDD = pointD - pointD.oldTime()`.
- `grad(D)`: cell-centre gradient of `D`.
- `grad(DD)`: cell-centre gradient of `DD`.
- `U`: velocity field, computed from the time derivative of `D`.
- `sigma`: symmetric stress tensor field.
- `A`: acceleration field used by the explicit algorithm.

Here `oldTime()` means the value stored at the previous time step.

The following boundary-condition types are treated specially by the solver:

- `solidTraction` patch fields;
- `solidSpringDashpot` patch fields;
- `fixedDisplacementZeroShear` and `normalDisplacementZeroShear` patch fields;
- `symmetry` patch fields.

On traction boundaries, the solver enforces the traction and pressure
contributions consistently. On zero-shear or symmetry boundaries, the shear
traction is projected away from the normal direction.

### Output fields

Typical written fields include:

- `D`, `DD`
- `pointD`, `pointDD`
- `grad(D)`, `grad(DD)`
- `U`
- `sigma`
- linear-geometry strain fields and von Mises stress via `solidModel::writeFields()`

When the explicit algorithm is used, `A` is also maintained internally for the
central-difference update and may be present in the time directory depending on
write settings.

---

## Developer Notes

### Class role

`linGeomTotalDispSolid` is the linear-geometry analogue of the total-displacement
family. The key design choices are:

- `D` is the primary solution variable;
- the geometry is fixed in the governing equations;
- stress is delegated to the `mechanicalConstitutiveLaw` framework;
- the solver can run in three distinct modes: segregated implicit, PETSc SNES,
  and explicit.

The class inherits from `solidModel` and `foamPetscSnesHelper`.

### Main control flow

#### Construction

The constructor performs the following setup:

1. Calls the base `solidModel` constructor.
2. Creates the PETSc helper if PETSc is available and SNES is selected.
3. Builds the implicit stiffness fields `impK_`, `impKf_`, `rImpK_`, and the
   bulk-modulus reciprocal `rKappa_`.
4. Reads optional settings such as `predictor`, `solvePressure`,
   `dampingCoeff`, and the PETSc options file name.
5. Forces creation of old-time fields for consistent restart behavior.
6. Creates the default stabilisation dictionaries if they are missing.
7. Validates key consistency constraints:
   - `solvePressure` requires `PETScSNES`;
   - `predictor` cannot be used with a steady-state ddt scheme;
   - `grad(D)` should typically use `leastSquaresS4f` for the implicit paths.

The constructor also enables `extrapolateValue` on `solidTraction` patch fields
for the implicit and PETSc paths.

#### `evolve()`

`evolve()` dispatches to one of:

- `evolveImplicitSegregated()`
- `evolveSnes()`
- `evolveExplicit()`

Any other algorithm value is treated as unsupported for this class.

#### Segregated implicit path

`evolveImplicitSegregated()`:

- corrects `D` boundary conditions;
- optionally applies the linear predictor on the first call in a new time step;
- assembles a linear momentum equation for `D`;
- adds stabilisation and optional damping;
- enforces traction boundary conditions;
- applies any cell-displacement constraints through `solidModel::setCellDisps()`;
- solves, relaxes, and checks convergence;
- updates `DD`, `gradD`, `gradDD`, `pointD`, `pointDD`, and `U`;
- repeats if the mesh update requests another pass.

This path uses a Laplacian-based approximation with the stabilisation term
stored in `impK_` and `impKf_`.

#### PETSc SNES path

`evolveSnes()`:

- optionally predicts `D` and inserts the predicted values into the SNES
  solution vector;
- solves the nonlinear system through `foamPetscSnesHelper`;
- extracts the solution back into `D`;
- optionally extracts `p` when `solvePressure` is enabled;
- recomputes `gradD`, `pointD`, `DD`, `pointDD`, and `U`.

The PETSc path uses a compact approximate Jacobian consistent with the
segregated discretisation, and `precondition()` is available for a physics-based
preconditioner.

The pressure-coupled branch adds one scalar unknown per cell, so the block size
is `2/3` for displacement only and `3/4` when pressure is included, depending on
the dimensionality.

#### Explicit path

`evolveExplicit()`:

- advances `U` and `D` using a central-difference style update;
- zeros out the out-of-plane components in 2-D cases;
- computes `gradD` and `sigma`;
- builds the traction field and applies traction boundary handling;
- calculates the acceleration field `A_` for the next explicit step.

`setDeltaT()` is responsible for stability control in this mode.

### Extension points

If you extend this model, the main places to consider are:

- `evolve()` for new solution algorithms;
- the constructor if new model-specific checks or options are required.

Keep in mind that this class is intended to remain compatible with the base
`solidModel` workflow and with the standard solids4foam boundary conditions.
