---
sort: 3
---

# nonLinGeomUpdatedLagSolid

This page documents the nonlinear updated-Lagrangian incremental-displacement
solid model. The runtime type is:

```text
nonLinearGeometryUpdatedLagrangian
```

The model assumes finite strains and rotations and solves for the increment of
displacement `DD`. The mesh is moved each time step so that the governing
equations are written in the updated configuration.

The stress is computed by the run-time selectable mechanical law.

---

## User Guide

### What this model solves

`nonLinGeomUpdatedLagSolid` is the nonlinear-geometry analogue of the updated
Lagrangian solid solver. It:

- solves the momentum equation in updated-Lagrangian form;
- uses the displacement increment `DD` as the primary unknown;
- updates the total displacement `D` from `D.oldTime() + DD`;
- computes the total deformation gradient `F`, relative deformation gradient
  `relF`, and their inverses/Jacobians;
- moves the mesh each time step;
- supports segregated implicit and PETSc SNES solution paths;
- can also solve pressure when requested, but only through the PETSc SNES
  path;
- uses the selected mechanical law to compute stress.

The model is appropriate when deformation is large enough that linear geometry
is not valid and mesh motion between time steps is part of the formulation.

### Supported solution algorithms

The `solutionAlgorithm` entry in the coefficients sub-dictionary selects how
the equations are solved:

| Value | Meaning | Notes |
| --- | --- | --- |
| `implicitSegregated` | Default segregated solve | Recommended |
| `PETScSNES` | Nonlinear solve via PETSc SNES | Requires PETSc |
| `implicitCoupled` | Unsupported | Do not select this value |
| `explicit` | Unsupported | Do not select this value |

The runtime type name for this class is `nonLinearGeometryUpdatedLagrangian`.

### Important inherited options

The following `solidModel` options are particularly relevant here:

| Entry | Default | Relevance |
| --- | --- | --- |
| `solutionAlgorithm` | `implicitSegregated` | Selects the solver path |
| `dampingCoeff` | `0` | Damping in the momentum equation |
| `predictor` | `false` | Linear predictor for `DD` at new time steps |
| `optionsFile` | `petscOptions` | PETSc options file |
| `stopOnPetscError` | `true` | Stop if PETSc reports an error |
| `jacobian` | `compact` | SNES Jacobian (see the note below) |
| `jacobianCheck` | `false` | Check every finite-difference build |
| `jacobianCheckTolerance` | `1e-4` | Finite-difference check tolerance |
| `relaxationMethod` | `fixed` | Under-relaxation method |
| `restart` | `false` | Writes extra fields needed for a consistent restart |
| `writeResidualField` | `false` | Writes a residual field during output |
| `stabilisation` | auto-created if absent | Has `momentum` and `pressure` |
| `accumulateStabilisation` | `no` | Experimental; see the section below |
| `cellDisplacements` | optional | Internal-cell displacement constraints |
| `solvePressure` | `false` | Not supported; refused at construction |

`jacobian colouredFiniteDifference` replaces the compact approximate Jacobian
of the PETSc SNES path by a coloured finite-difference Jacobian of the
residual; see
`numerics/foamPetscSnesHelper/colouredFiniteDifferenceJacobian/README.md`.

For `stabilisation`, the code creates a default dictionary if none is
provided. The default sub-model is `diffStencilLaplacian` with
`scaleFactor 0.1` for both momentum and pressure.

### Stabilisation of the earlier time steps

The momentum stabilisation is calculated from `DD`, so by default it acts on
the displacement of one time step only. It becomes weaker as the time or load
step becomes smaller. Results can then depend on the size of the step, runs
with very small steps can stop, and a displacement prescribed with
`fixedDisplacementZeroShear` may not be reached
([#991](https://github.com/solids4foam/solids4foam/issues/991)).

With

```text
accumulateStabilisation yes;
```

in the coefficients dictionary, the model keeps the stabilisation traction of
the earlier time steps and rotates it with the material. In materials without
history, such as elastic and hyperelastic laws, this is the stabilisation of
the total displacement. In materials with history, the kept traction relaxes at
the rate at which plastic flow or damage relaxes the stress. Otherwise, the
stabilisation, which is scaled with the elastic stiffness, would carry a part
of the load.

**This option is experimental and off by default.** Use it where the results
change with the size of the time step:

- dynamic cases, and cases with many small steps;
- plasticity with bending, and softening after the peak load;
- nearly incompressible rubber;
- prescribed displacements with `fixedDisplacementZeroShear`.

Measured effect of smaller steps:

| Case | Steps | Without | With |
| --- | --- | --- | --- |
| `cooksMembrane` (plastic), tip | 30, 480 | 4.71, 6.10 mm | 4.46, 4.50 mm |
| `neckingBar`, final force | 500, 2000 | 100.6, 94.1 N | 97.1, 97.4 N |
| `notchedBarGTN`, force at 0.45 mm | 100, 400 | 18.8, 16.1 kN | 14.7, 15.1 kN |

Known drawbacks:

- The model becomes stiffer on coarse meshes, as the total Lagrangian model
  with the same stabilisation. In `curvedBeams`, the largest vertical force is
  40.8 N, against 39.3 N without the option and 39.0 N in the reference. A
  `scaleFactor` of 0.05 instead of 0.1 for the momentum stabilisation reduces
  this.
- Contact can need more correctors: `pipeCrush` takes about 60% longer. In
  `compressedSpheres`, the corrector loop stops converging at a compression of
  2.3 mm with the default `scaleFactor`. It converges with 0.05.
- `notchedBarLemaitre` stops converging at a displacement of 0.94 mm of 1 mm,
  when the force has fallen to about a sixth of its largest value. Without the
  option it reaches the end.
- The pressure differs more between neighbouring cells in the notched bars
  before the peak load, by a factor of about 2 to 3.

Support and limits:

- It works with `implicitSegregated` and `PETScSNES`, in parallel, in
  fluid-solid interaction and with contact.
- `highOrderResidual` and a change of the mesh topology are not supported:
  the run stops with a message.
- For a restart, the fields `stabilisationTraction` and
  `stabilisationRelaxation` are written if `restart yes` is set. A run cannot
  be continued with this option if they are missing.
- The relaxation is that of J2 plasticity with an isotropic elastic law. It is
  applied to every law with history, so also to laws that relax the stress in
  another way.
- It was not tested with cohesive zones, `solidRigidContact`, poroelastic or
  viscoelastic laws, or the `RhieChow` stabilisation.

### Convergence of the segregated loop

The `implicitSegregated` loop uses the same convergence check as the total
displacement solid models:

| Entry | Default | Description |
| --- | --- | --- |
| `rTol` | `1e-06` | Residual relative to that of the first corrector |
| `aTol` | `1e-50` | Absolute residual |
| `sTol` | `1e-10` | Change in `DD` relative to `DD`, as L2 norms |
| `divTol` | `1e6` | Stop if the residual grows by this factor |
| `nCorrectors` | `10000` | Maximum number of outer correctors |
| `stopOnError` | `yes` | Stop on divergence or at `nCorrectors` (NaN always) |
| `infoFrequency` | `100` | Frequency for solver progress output |

The residual is the initial residual of the `DD` linear solver, and the loop
stops when any of `rTol`, `aTol` and `sTol` is met. In elastoplastic cases the
residual often stops falling well above `rTol` times the first one, so the
tutorials use `aTol` and `sTol`. The older `solutionTolerance` and
`alternativeTolerance` entries are no longer read; a case that sets them stops
with an error. The `PETScSNES` path is controlled by the PETSc options instead.

### Pressure coupling

The mixed displacement-pressure formulation (`solvePressure`) is not
supported by this model, and a case that sets it stops at construction. This
model obtains the volumetric part by taking `dev()` of the total stress, which
is exact only where everything the solved pressure must not replace is trace
free. Use `nonLinearGeometryTotalLagrangianTotalDisplacement` for a mixed
formulation. For a segregated solve of a nearly incompressible material, the
hydrostatic stress smoothing (`solvePressureEqn`) is available instead.

### Recommended dictionary setup

Minimal example for `constant/solidProperties`:

```text
solidModel        nonLinearGeometryUpdatedLagrangian;

nonLinearGeometryUpdatedLagrangianCoeffs
{
    solutionAlgorithm    implicitSegregated;

    predictor            false;
    dampingCoeff         [0 0 -1 0 0 0 0] 0;
    relaxationMethod     fixed;

    nCorrectors          10000;
    aTol                 1e-06;
    sTol                 1e-07;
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

If `solutionAlgorithm` is `PETScSNES`, also ensure the case provides the PETSc
options file expected by `optionsFile` (default name: `petscOptions`), unless
you override that name in the coefficients sub-dictionary.

### Required fields and boundary conditions

At minimum, the model expects:

- `DD` in the time directory;
- `solidProperties` in `constant`;
- `g` in `constant`;
- a compatible mechanical-law configuration for the chosen material model.

The base `solidModel` infrastructure also manages `D`, `pointD`, `pointDD`,
`grad(D)`, `grad(DD)`, `F`, `relF`, `relFinv`, `relJ`, `J`, `sigma`, and
related restart fields as needed.

### Field glossary

The main fields you will typically see in the output are:

- `DD`: displacement increment, the primary unknown in this model.
- `D`: total displacement, reconstructed as `D = D.oldTime() + DD`.
- `pointDD`: point displacement increment, interpolated from `DD`.
- `pointD`: total point displacement, updated from the old-time value plus
  `pointDD`.
- `relF`: relative deformation gradient for the current time step.
- `relFinv`: inverse of `relF`.
- `relJ`: Jacobian of `relF`.
- `F`: total deformation gradient.
- `J`: Jacobian of `F`.
- `grad(DD)`: cell-centre gradient of `DD`.
- `grad(D)`: cell-centre gradient of `D`.
- `U`: velocity field, computed from the time derivative of `D`.
- `A`: acceleration field.
- `sigma`: symmetric stress tensor field.
- `rho`: updated-configuration density field.

Here `oldTime()` means the value stored at the previous time step.

### Boundary conditions

The solver treats the following patch field types specially:

- `solidTraction`
- `fixedDisplacementZeroShear` and `normalDisplacementZeroShear`
- `symmetry`
- `slip`

On traction patches, the force is formed using the current deformed normals and
area magnitudes. On zero-shear, symmetry, and slip patches, the tangential
force is projected away.

`solidTraction::useUndeformedArea()` is not implemented for the updated-
Lagrangian model.

### Output fields

Typical written fields include:

- `D`, `DD`
- `pointD`, `pointDD`
- `grad(D)`, `grad(DD)`
- `F`, `relF`, `relFinv`, `relJ`, `J`
- `U`
- `A`
- `sigma`
- `rho`
- linear-geometry-style strain and von Mises stress fields via
  `solidModel::writeFields()`

---

## Developer Notes

### Class role

`nonLinGeomUpdatedLagSolid` is the updated-Lagrangian nonlinear geometry
solver with incremental displacement as the primary unknown. The key design
choices are:

- geometry is updated each time step;
- `DD` is the primary variable;
- `D` is reconstructed from `DD`;
- `F`, `relF`, `relFinv`, `relJ`, and `J` are updated from `grad(DD)`;
- the model is marked as incremental and moving-mesh;
- stress is delegated to the `mechanicalConstitutiveLaw` framework;
- the solver supports segregated implicit and PETSc SNES paths only.

The class inherits from `solidModel` and `foamPetscSnesHelper`.

### Main control flow

#### Construction

The constructor performs the following setup:

1. Calls the base `solidModel` constructor.
2. Creates the PETSc helper if PETSc is available and SNES is selected.
3. Initialises `F`, `J`, `relF`, `relFinv`, `relJ`, `rho`, `A`, `impK`,
   `impKf`, and `rImpK`.
4. Reads optional settings such as `predictor`, `solvePressure`,
   `dampingCoeff`, and the PETSc options file name.
5. Forces creation of old-time fields for consistent restart behaviour.
6. Refuses `solvePressure`, which this model does not support.
7. Rebuilds `relF`, `relFinv`, `relJ`, `F`, and `J` when `restart` is enabled.
8. Enforces `leastSquaresS4f` for `grad(DD)` when PETSc SNES is used.
9. Enables `extrapolateValue` on `solidTraction` patch fields for the PETSc
   path.

#### `evolve()`

`evolve()` dispatches to one of:

- `evolveImplicitSegregated()`
- `evolveSnes()`

Any other algorithm value is treated as unsupported for this class.

#### Segregated implicit path

`evolveImplicitSegregated()`:

- corrects `DD` boundary conditions;
- optionally applies the linear predictor on the first call in a new time step;
- computes deformed face normals and face areas from the relative kinematics;
- assembles the updated-Lagrangian momentum equation for `DD`;
- adds stabilisation and optional damping;
- enforces traction boundary conditions with `enforceTractionBoundaries()`;
- applies any cell-displacement constraints through `solidModel::setCellDisps()`;
- solves and relaxes `DD`;
- calls `checkConvergence()` (`solidModels/solidModel/checkConvergence.H`)
  with the initial residual of the `DD` solve, the residual of the first
  corrector, and the L2 norms of `DD` and of its change since the previous
  corrector, taken before under-relaxation;
- updates `D`, `DD`, `gradDD`, `pointDD`, `pointD`, `U`, `A`, `F`, `relF`,
  `relFinv`, `relJ`, and `J`.

#### PETSc SNES path

`evolveSnes()`:

- optionally predicts `DD` and inserts the predicted values into the SNES
  solution vector;
- solves the nonlinear system through `foamPetscSnesHelper`;
- extracts the solution back into `DD`;
- recomputes `D`, `gradDD`, `pointDD`, `pointD`, `U`, `A`, `F`, `relF`,
  `relFinv`, `relJ`, and `J`.

The PETSc path uses the same approximate Jacobian structure as the segregated
solver, which makes Jacobian-free Krylov-Newton methods a natural fit.

### Kept stabilisation

The class `accumulatedStabilisation`, in `numerics/stabilisationModels`, holds
the traction of the earlier time steps for `accumulateStabilisation`; its header
describes the equations.
`addMomentumStabilisation()` adds it to the traction in both solution paths,
and `updateTotalFields()` updates it at the end of a time step, before and
after the mesh moves. The relaxation is that of the last time step, so it does
not change during the corrector loop. The approximate Jacobian of the PETSc SNES
path ignores the relaxation and the rotation of the kept traction.

### Traction boundary enforcement

`enforceTractionBoundaries()` maps traction conditions into face forces on the
updated configuration. It:

- uses the current deformed normals and area magnitudes;
- honours `solidTraction` pressure and traction components;
- projects tangential force away for zero-shear, symmetry, and slip patches.

This is one of the key places where the updated-Lagrangian formulation differs
from the total-Lagrangian model.

### Extension points

If you extend this model, the main places to consider are:

- `evolve()` for additional solution algorithms;
- `enforceTractionBoundaries()` for new traction-type patches;
- the constructor if new validation or default setup is required;
- `updateTotalFields()` if the accumulated output fields need to be extended.

Keep the updated-configuration interpretation in mind when making changes:
the solver updates kinematic quantities relative to the last time step and
moves the mesh each step.

### Known limitation: restart is not exact

This model does not reproduce an uninterrupted run exactly when a run is
stopped and continued, even with `restart yes` set and every field it writes
read back.

Measured on the `neckingBar` tutorial, stopping halfway and continuing: the
axial loading force differs by about 1e-5 relative, and a force component that
is otherwise zero returns as a small non-zero value. The size was the same with
the former `mechanicalModel` material implementation as with the
`mechanicalConstitutiveLaw` framework, so this is the solid model's rather
than the material's.

The cause has not been established. The likely place to look is what the
updated configuration needs carried across a restart beyond the fields
currently written: the mesh is moved every step and kinematic quantities are
measured relative to the last one, so anything relative that is rebuilt from
scratch on restart rather than read is a candidate.

The regression test for this tutorial therefore holds the restart comparison to
1e-4 rather than the 1e-6 used by the small-strain cases, and relies on a
separate check - that deleting the constitutive history stops the run - to
catch a lost state rather than on the tolerance.

### Known limitation: no restart with `highOrderResidual`

With `highOrderResidual true`, the model accumulates the total deformation
gradient at the face quadrature points from step to step, but does not write
it. A run continued from a time other than the first would start it again from
the identity, so the model stops at construction instead. Run the case again
from its start time, or use
`nonLinearGeometryTotalLagrangianTotalDisplacement`, which computes the
deformation gradient from the total displacement and can be continued.

A restart would need this gradient written and read back, and the same
triangulation of each face into the triangles that carry the quadrature points.
The triangulation is chosen from the mesh points when the quadrature is first
built, and on a restart those are the moved points
([#837](https://github.com/solids4foam/solids4foam/issues/837)).
