---
sort: 2
---

# nonLinGeomTotalLagTotalDispSolid

This page documents the nonlinear total-Lagrangian total-displacement solid
model. The runtime type is:

```text
nonLinearGeometryTotalLagrangianTotalDisplacement
```

The model assumes finite strains and rotations and solves for the total
displacement field `D`. The governing equations are written in the total
Lagrangian frame, so the mesh is not moved during the solution procedure.

The stress is computed by the run-time selectable mechanical law.

---

## User Guide

### What this model solves

`nonLinGeomTotalLagTotalDispSolid` is the nonlinear-geometry analogue of the
total-displacement linear solver. It:

- solves the momentum equation in total-Lagrangian form;
- uses total displacement `D` as the primary unknown;
- computes the total deformation gradient `F`, its inverse `Finv`, and the
  Jacobian `J`;
- supports segregated implicit and PETSc SNES solution paths;
- can also solve pressure when requested, but only through the PETSc SNES
  path;
- uses the selected mechanical law to compute stress;
- adds `fvOptions` sources, for example a manufactured body force, to the
  momentum equation of both solution paths on OpenFOAM.com. The source is per
  unit reference volume. On OpenFOAM.org and foam-extend a derived model can
  supply the same source through the protected `fvOptionsSource()` function,
  as the hyperelasticity `manufacturedSolution` tutorial does.

The model is appropriate when deformation is large enough that linear geometry
is not valid.

### Supported solution algorithms

The `solutionAlgorithm` entry in the coefficients sub-dictionary selects how
the equations are solved:

| Value | Meaning | Notes |
| --- | --- | --- |
| `implicitSegregated` | Default segregated solve | Recommended |
| `PETScSNES` | Nonlinear solve via PETSc SNES | Requires PETSc |
| `implicitCoupled` | Unsupported | Do not select this value |
| `explicit` | Unsupported | Do not select this value |

The runtime type name for this class is
`nonLinearGeometryTotalLagrangianTotalDisplacement`.

### Important inherited options

The following `solidModel` options are particularly relevant here:

| Entry | Default | Relevance |
| --- | --- | --- |
| `solutionAlgorithm` | `implicitSegregated` | Selects the solver path |
| `dampingCoeff` | `0` | Damping in the momentum equation |
| `predictor` | `false` | Linear predictor for `D` at new time steps |
| `optionsFile` | `petscOptions` | PETSc options file |
| `stopOnPetscError` | `true` | Stop if PETSc reports an error |
| `jacobian` | `compact` | SNES Jacobian (see the note below) |
| `jacobianCheck` | `false` | Check every finite-difference build |
| `jacobianCheckTolerance` | `1e-4` | Finite-difference check tolerance |
| `relaxationMethod` | `fixed` | Under-relaxation method |
| `restart` | `false` | Writes extra fields needed for a consistent restart |
| `writeResidualField` | `false` | Writes a residual field during output |
| `stabilisation` | auto-created if absent | Has `momentum` and `pressure` |
| `cellDisplacements` | optional | Internal-cell displacement constraints |
| `solvePressure` | `false` | Pressure unknown, only with `PETScSNES` |
| `timeStepIndependentPressureStabilisation` | `false` | See below |
| `tractionPatchSurfaceGradient` | `false` | Traction-face area, see below |

`jacobian colouredFiniteDifference` replaces the compact approximate Jacobian
of the PETSc SNES path by a coloured finite-difference Jacobian of the
residual; see
`numerics/foamPetscSnesHelper/colouredFiniteDifferenceJacobian/README.md`.

For `stabilisation`, the code creates a default dictionary if none is
provided. The default sub-model is `diffStencilLaplacian` with
`scaleFactor 0.1` for both momentum and pressure.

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
- the pressure stabilisation sub-model is used;
- the code enforces the `PETScSNES` path at construction time.

The mechanical law is asked for its stress without its volumetric response,
which the solved pressure replaces (`sigma = sigma_law - p I`, with no
deviatoric projection of the total stress). The stress is therefore whatever
the law defines apart from that response. For the cardiac laws:

- `GuccioneElastic` evaluates its energy on the isochoric deformation
  `Fbar = J^(-1/3) F`, so its stress is the isochoric (deviatoric) Cauchy stress
  `dev(Fbar S Fbar^T)/J`, and its volumetric response `0.5 K (J^2 - 1)/J` is
  the one the pressure equation uses;
- `electroMechanicalLaw` adds the active stress `F (Ta f0 f0) F^T / J` in
  full, with the physical `F`, including its spherical part. The active
  stress is not the volumetric penalty response that the pressure replaces,
  so its spherical part is kept.

The pressure variable `p` is therefore not the mean stress where an active
stress acts: the mean Cauchy stress is `-p + tr(sigma_active)/3`.

Parallel runs are supported across `processor` patches. The assembled mixed
Jacobian blocks recognise only that patch type: a mesh with any other coupled
patch (`cyclic`, `cyclicAMI`, `cyclicACMI`, or the `processorCyclic` patches
that decomposing a cyclic mesh creates) stops in the first Jacobian assembly,
in serial or parallel.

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

### Recommended dictionary setup

Minimal example for `constant/solidProperties`:

```text
solidModel        nonLinearGeometryTotalLagrangianTotalDisplacement;

nonLinearGeometryTotalLagrangianTotalDisplacementCoeffs
{
    solutionAlgorithm    implicitSegregated;

    predictor            false;
    dampingCoeff         [0 0 -1 0 0 0 0] 0;
    relaxationMethod     fixed;

    nCorrectors          10000;
    rTol                 1e-06;
    infoFrequency        100;

    restart              false;
    writeResidualField   false;

    solvePressure        false;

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
}
```

If `solvePressure` is enabled, add:

```text
    solvePressure         true;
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
`grad(D)`, `grad(DD)`, `F`, `Finv`, `J`, `sigma`, and related restart fields as
needed.

### Field glossary

The main fields you will typically see in the output are:

- `D`: total displacement field at cell centres.
- `DD`: displacement increment, defined as `DD = D - D.oldTime()`.
- `pointD`: total displacement interpolated to the mesh points.
- `pointDD`: point displacement increment, defined as
  `pointDD = pointD - pointD.oldTime()`.
- `F`: total deformation gradient.
- `Finv`: inverse of the total deformation gradient.
- `J`: Jacobian of `F`.
- `grad(D)`: cell-centre gradient of `D`.
- `grad(DD)`: cell-centre gradient of `DD`.
- `U`: velocity field, computed from the time derivative of `D`.
- `A`: acceleration field used by the predictor and SNES paths.
- `sigma`: symmetric stress tensor field.
- `p`: pressure field, only when `solvePressure` is enabled.

Here `oldTime()` means the value stored at the previous time step.

### Boundary conditions

The solver treats the following patch field types specially:

- `solidTraction`
- `solidSpringDashpot`
- `fixedDisplacementZeroShear` and `normalDisplacementZeroShear`
- `symmetry`
- `slip`

On traction patches, the force is formed using the current deformed normals and
area measures. On spring-dashpot patches, the spring and dashpot force uses the
reference area and the traction and pressure use the current area. On
zero-shear, symmetry, and slip patches, the tangential force is projected away.

The `solidTraction` patch also has an optional `useUndeformedArea()` switch.
This is not implemented for the total-Lagrangian model when it is asked to use
the undeformed area.

### Output fields

Typical written fields include:

- `D`, `DD`
- `pointD`, `pointDD`
- `grad(D)`, `grad(DD)`
- `F`, `Finv`, `J`
- `U`
- `sigma`
- linear-geometry-style strain and von Mises stress fields via
  `solidModel::writeFields()`

---

## Developer Notes

### Class role

`nonLinGeomTotalLagTotalDispSolid` is the total-Lagrangian nonlinear geometry
solver with total displacement as the primary unknown. The key design choices
are:

- geometry is evaluated in the reference configuration;
- `D` is the primary variable;
- `F`, `Finv`, and `J` are updated from `grad(D)`;
- stress is delegated to the `mechanicalConstitutiveLaw` framework;
- the solver supports segregated implicit and PETSc SNES paths only.

The class inherits from `solidModel` and `foamPetscSnesHelper`.

### Main control flow

#### Construction

The constructor performs the following setup:

1. Calls the base `solidModel` constructor.
2. Creates the PETSc helper if PETSc is available and SNES is selected.
3. Initialises `F`, `Finv`, `J`, `A`, `impK`, `impKf`, and `rImpK`.
4. Reads optional settings such as `predictor`, `solvePressure`,
   `dampingCoeff`, and the PETSc options file name.
5. Forces creation of old-time fields for consistent restart behaviour.
6. Creates `p` and validates that `solvePressure` is only used with
   `PETScSNES`.
7. Recomputes the deformation gradient and stress if PETSc SNES is active.
8. Enforces `leastSquaresS4f` for `grad(D)` when PETSc SNES is used.
9. Enables `extrapolateValue` on `solidTraction` patch fields for the PETSc
   path.

#### `evolve()`

`evolve()` dispatches to one of:

- `evolveImplicitSegregated()`
- `evolveSnes()`

Any other algorithm value is treated as unsupported for this class.

#### Segregated implicit path

`evolveImplicitSegregated()`:

- corrects `D` boundary conditions;
- optionally applies the linear predictor on the first call in a new time step;
- computes deformed face normals and face areas from `F` and `Finv`;
- assembles the nonlinear momentum equation in the reference configuration;
- adds stabilisation and optional damping;
- enforces traction boundary conditions with `enforceTractionBoundaries()`;
- applies any cell-displacement constraints through `solidModel::setCellDisps()`;
- solves, relaxes, and checks convergence;
- updates `DD`, `gradD`, `gradDD`, `pointD`, `pointDD`, `U`, `A`, `F`, `Finv`,
  and `J`.

#### PETSc SNES path

`evolveSnes()`:

- optionally predicts `D` and inserts the predicted values into the SNES
  solution vector;
- solves the nonlinear system through `foamPetscSnesHelper`;
- extracts the solution back into `D`;
- optionally extracts `p` when `solvePressure` is enabled;
- recomputes `gradD`, `pointD`, `DD`, `pointDD`, `U`, `A`, `F`, `Finv`, and
  `J`.

The PETSc path uses the same approximate Jacobian structure as the segregated
solver, which makes Jacobian-free Krylov-Newton methods a natural fit.

### Traction boundary enforcement

`enforceTractionBoundaries()` is responsible for mapping patch traction
conditions into face forces on the deformed surface. It:

- uses the current deformed normals and area magnitudes;
- honours `solidTraction` pressure and traction components;
- projects tangential force away for zero-shear, symmetry, and slip patches.

The deformed area and normal of a traction face follow from Nanson's relation
with the boundary value of `gradD`. By default this is the value of the
adjacent cell, half a cell from the face, so the applied force is only
first-order accurate; with large deformations this limits the displacement to
first order. With `tractionPatchSurfaceGradient yes;` the tangential rows of
the boundary gradient, which alone determine the deformed area and normal, are
taken from the surface gradient of the displacement over the face
(`solidModel::correctTractionPatchGradient()`), which restores second order.
The high-order residual does not use this option: it evaluates the gradient at
the face quadrature points instead.

This is one of the key places where the total-Lagrangian formulation differs
from the linear-geometry model.

### Extension points

If you extend this model, the main places to consider are:

- `evolve()` for additional solution algorithms;
- `enforceTractionBoundaries()` for new traction-type patches;
- the constructor if new validation or default setup is required;

Keep the reference-configuration interpretation in mind when making changes:
the solver updates kinematic quantities relative to the undeformed state, not
the previous time step.
