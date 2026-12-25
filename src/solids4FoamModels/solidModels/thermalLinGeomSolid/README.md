---
sort: 11
---

# thermalLinGeomSolid

This page documents the coupled thermal linear-geometry solid model. The
runtime type is:

```text
thermalLinearGeometry
```

The model assumes small strains and small rotations, and solves the energy
equation for temperature `T` and the linear momentum equation for total
displacement `D` inside one outer loop, so that the temperature-displacement
coupling is converged within each time step.

The stress is computed by the run-time selectable mechanical law.

---

## User Guide

### What this model solves

`thermalLinGeomSolid`:

- solves the transient heat equation
  `rhoC*ddt(T) == laplacian(k, T) + (sigma && grad(U))`, i.e. including the
  mechanical work term;
- solves the linear-geometry momentum equation for `D`;
- alternates the two equations inside a single outer loop, and requires both
  to converge before the time step ends;
- takes `C` and `k` from a `thermalModel`, configured in
  `constant/thermalProperties`;
- exposes the interface that thermal fluid-solid interaction uses to set
  patch temperature and heat flux.

```warning
The momentum equation does not include a thermal-expansion term by itself.
To get thermal stresses, select a mechanical law that consumes the temperature
field, such as `thermoMechanicalLaw`. Without one, the temperature solution
has no effect on the displacement.
```

### Supported solution algorithms

This model implements a single, segregated implicit algorithm. It does not
read `solutionAlgorithm`, and there is no PETSc SNES or explicit path.

### Model options

The outer loop uses the same convergence check as the total displacement solid
models, applied to `T` and to `D` separately:

| Entry | Default | Description |
| --- | --- | --- |
| `rTol` | `1e-06` | Residual relative to that of the first corrector |
| `aTol` | `1e-50` | Absolute residual |
| `sTol` | `1e-10` | Change in a field relative to the field, as L2 norms |
| `divTol` | `1e6` | Stop if a residual grows by this factor |
| `nCorrectors` | `10000` | Maximum number of outer correctors |
| `stopOnError` | `yes` | Stop on divergence or at `nCorrectors` (NaN always) |
| `infoFrequency` | `100` | Frequency for solver progress output |

The residual of each field is the initial residual of its linear solver. A
field passes when any of `rTol`, `aTol` and `sTol` is met, and the loop stops
when `T` and `D` both pass. The older `solutionTolerance`,
`alternativeTolerance` and `absoluteTemperatureTolerance` entries are no longer
read; a case that sets them stops with an error.

Other relevant inherited `solidModel` entries are:

| Entry | Default | Relevance |
| --- | --- | --- |
| `relaxationMethod` | `fixed` | Under-relaxation method (`fixed`, `aitken`) |
| `stabilisation` | auto-created if absent | `momentum` sub-dictionary is used |
| `cellDisplacements` | optional | Internal-cell displacement constraints |

### Required input files

- `T` and `D` in the time directory;
- `constant/solidProperties`;
- `constant/thermalProperties`, providing the `thermal` sub-dictionary;
- `constant/mechanicalProperties`;
- `constant/g`.

`T` is `MUST_READ`, so a case that omits it will fail at construction.

Example `constant/thermalProperties`:

```text
thermal
{
    type            constant;
    C               C [0 2 -2 -1 0 0 0] 434;
    k               k [1 1 -3 -1 0 0 0] 250;
}
```

### Recommended dictionary setup

Minimal example for `constant/solidProperties`:

```text
solidModel        thermalLinearGeometry;

thermalLinearGeometryCoeffs
{
    nCorrectors     10000;
    rTol            1e-06;
    infoFrequency   100;
}
```

`fvSchemes` must provide `laplacian(k,T)` and `laplacian(DD,D)` entries, and
`fvSolution` must provide solvers for `T` and `D`.

### Boundary conditions

Displacement boundaries use the standard solids4foam patch types. Temperature
boundaries use the usual OpenFOAM scalar patch types, plus:

- `thermalRobin`, which carries both a temperature and a heat flux and is the
  type required on a thermal fluid-solid interface. Calling
  `setTemperatureAndHeatFlux()` on any other patch type is a fatal error.
- `thermalConvection`, for a convective heat-transfer boundary.

### Field glossary

- `T`: temperature; primary thermal unknown, written each output time.
- `grad(T)`: temperature gradient, used to report the heat flux.
- `heatFlux`: `-k*grad(T)`, constructed and written by `writeFields()`.
- `D`, `DD`: total and incremental displacement.
- `pointD`, `pointDD`: displacement at mesh points.
- `grad(D)`, `grad(DD)`: displacement gradients.
- `sigma`: symmetric stress tensor.
- `U`: velocity field, computed as `ddt(D)`.
- `rhoC`: product of density and specific heat capacity.

Each write also prints the maximum and minimum temperature and the maximum
magnitude of the heat flux.

---

## Developer Notes

### Class role

`thermalLinGeomSolid` inherits directly from `solidModel` and adds a
`thermalModel` member. The key design choices are:

- `D` is the primary solution variable (`solutionD()` returns `D()`);
- `nonLinGeom()` returns `LINEAR_GEOMETRY`;
- the momentum equation is the same deferred-correction Laplacian form used by
  `linGeomTotalDispSolid`, with the momentum stabilisation term applied
  explicitly;
- the heat equation and the momentum equation share one outer loop, so the
  temperature-displacement coupling is converged within each time step.

### Construction

The constructor calls the base `solidModel` constructor and `DisRequired()`,
constructs the `thermalModel` from the mesh, builds `rhoC_` as
`thermal.C()` times the initial density and `k_` from `thermal.k()`, reads `T`
(`MUST_READ`) and creates `grad(T)`, and takes `impK_`, `impKf_` and `rImpK_`
from the mechanical law. It then stops if an old convergence entry is set, and
forces creation of `T.oldTime()`.

### `evolve()`

Each outer iteration:

1. stores `T` for under-relaxation, assembles and solves the heat equation
   including the `sigma && grad(U)` work term, relaxes `T`, updates
   `grad(T)`, and updates `sigma` with the new `T`, so that the momentum
   equation sees the thermal load in the same iteration;
2. stores `D`, updates the momentum stabilisation, assembles

   ```text
   rho*d2dt2(D) == laplacian(impKf, D) - fvc::laplacian(impKf, D)
                 + fvc::div(sigma) + rho*g + impK*stabilisation
   ```

   then relaxes and solves it, and under-relaxes `D`;
3. updates `DD`, `U`, `grad(D)`, `grad(DD)` and `sigma`;
4. refreshes `impKf_` from the mechanical law every tenth iteration, to help
   convergence when the material stiffness changes. `impK_` and `rImpK_` are
   deliberately _not_ refreshed, because they are used by the traction
   boundary conditions.

After each iteration `checkConvergence()`
(`solidModels/solidModel/checkConvergence.H`) is called once for `T` and once
for `D`, with its own output turned off, given the initial residual of the
field's linear solve and the L2 norms of the field and of its change since the
previous corrector, taken before under-relaxation. Both are always evaluated,
so either can stop the run on divergence or at `nCorrectors`. The model writes
the residuals of both fields in one table. Afterwards `pointD`, `DD` and
`pointDD` are updated once.

### Thermal fluid-solid interaction interface

`setTemperatureAndHeatFlux()` and `setEqInterHeatTransferCoeff()` write into a
`thermalRobin` patch field, and `faceZoneTemperature()`,
`faceZoneHeatFlux()` and `faceZoneHeatTransferCoeff()` read the corresponding
quantities back out on a global face zone. These are the hooks used by the
thermal fluid-solid interfaces.

### Extension points

- `evolve()` for a different coupling strategy between the two equations;
- `writeFields()` for extra derived thermal output.

---

## Tutorials

Cases that select `thermalLinearGeometry`:

- `solids/thermoelasticity/hotCylinder`
- `solids/thermoelasticity/hotSphere`
- `solids/thermoelasticity/slabCooling`
- `thermoFluidSolidInteraction/hotTJunction`
