---
sort: 14
---

# poroLinGeomSolid

This page documents the poroelastic linear-geometry solid model. The runtime
type is:

```text
poroLinearGeometry
```

The model assumes small strains and small rotations. It solves a pore-pressure
equation for `p` and the linear momentum equation for total displacement `D`
inside one outer loop, so that the pressure-displacement coupling is converged
within each time step.

The approach follows `elastoPlasticBiotFoam` from Tian Tang's miniGeotechFoam
toolbox. See:

- T. Tang, O. Hededal and P. Cardiff (2014), _On finite volume method
  implementation of poro-elasto-plasticity soil model_, International Journal
  for Numerical and Analytical Methods in Geomechanics,
  [10.1002/nag.2361](https://doi.org/10.1002/nag.2361).
- T. Tang and O. Hededal (2014), _Simulation of pore pressure accumulation
  under cyclic loading using finite volume method_, Proceedings of NUMGE14,
  Volume 2, pages 1301-1306.

---

## User Guide

### What this model solves

`poroLinGeomSolid`:

- solves the pore-pressure equation
  `(porosity*rKprime)*ddt(p) + div(U) == (k/gammaWater)*laplacian(p)`,
  where `rKprime` is the reciprocal of the equivalent bulk modulus of the pore
  fluid;
- solves the linear-geometry momentum equation for `D`;
- alternates the two equations inside a single outer loop, and requires both
  to converge before the time step ends;
- couples the two through `div(U)`, the volumetric strain rate that appears as
  a source in the pressure equation.

```warning
The pore pressure enters the momentum equation only through the mechanical
law. Pair this model with `poroMechanicalLaw`, which subtracts the effective
pore pressure from the total stress; the momentum equation itself has no
explicit `p` term.
```

### Supported solution algorithms

This model implements a single, segregated implicit algorithm. It does not
read `solutionAlgorithm`, and there is no PETSc SNES or explicit path.

### Model options

These five entries are **required** — they are read with `lookup()`, so the
model fails at construction if any is missing:

| Entry | Dimensions | Description |
| --- | --- | --- |
| `hydraulicConductivity` | `[0 1 -1 0 0 0 0]` | Darcy hydraulic conductivity |
| `waterSpecificWeight` | `[1 -2 -2 0 0 0 0]` | Pore fluid specific weight |
| `porosity` | `[0 0 0 0 0 0 0]` | Porosity of the solid skeleton |
| `degreeOfSaturation` | `[0 0 0 0 0 0 0]` | Degree of saturation, 0 to 1 |
| `waterBulkModulus` | `[1 -1 -2 0 0 0 0]` | Bulk modulus of the pore fluid |

From the last two the model forms

```text
rKprime = saturation/KWater + (1 - saturation)/1e5 Pa
```

which is the compressibility of a partially saturated pore fluid; the
`1e5 Pa` is a hard-coded atmospheric pressure.

The outer loop uses the same convergence check as the total displacement solid
models, applied to `p` and to `D` separately:

| Entry | Default | Description |
| --- | --- | --- |
| `rTol` | `1e-06` | Residual relative to the largest earlier one |
| `aTol` | `1e-50` | Absolute residual |
| `sTol` | `1e-10` | Change in a field relative to the field, as L2 norms |
| `divTol` | `1e6` | Stop if a residual exceeds this times the largest earlier |
| `nCorrectors` | `10000` | Maximum number of outer correctors |
| `stopOnError` | `yes` | Stop on divergence or at `nCorrectors` |
| `infoFrequency` | `100` | Frequency for solver progress output |

The residual of each field is the initial residual of its linear solver. A
field passes when any of `rTol`, `aTol` and `sTol` is met, and the loop stops
when `p` and `D` both pass. `rTol` and `divTol` are relative to the largest
residual of the earlier iterations in the time step, rather than to the first
as in the total displacement models: each equation sees the other field's
update one iteration late, so a field can have no residual in the first
iteration. This is `p` in the first time step, where `U` is still zero, and
`D` when its load comes only from `p` through the stress. Until a field has a
residual, its current residual is the reference. The older `solutionTolerance`
and `alternativeTolerance` entries are no longer read; a case that sets them
stops with an error.

Other relevant inherited `solidModel` entries are:

| Entry | Default | Relevance |
| --- | --- | --- |
| `relaxationMethod` | `fixed` | Under-relaxation method (`fixed`, `aitken`) |
| `stabilisation` | auto-created if absent | `momentum` sub-dictionary is used |
| `cellDisplacements` | optional | Internal-cell displacement constraints |

### Required input files

- `p` and `D` in the time directory;
- `constant/solidProperties`;
- `constant/mechanicalProperties`, normally selecting `poroMechanicalLaw`;
- `constant/g`.

`p` is `MUST_READ`, so a case that omits it will fail at construction.

### Recommended dictionary setup

Minimal example for `constant/solidProperties`:

```text
solidModel     poroLinearGeometry;

poroLinearGeometryCoeffs
{
    nCorrectors     1000;
    rTol            1e-06;
    infoFrequency   100;

    hydraulicConductivity hydraulicConductivity [0 1 -1 0 0 0 0] 0.001;
    porosity              porosity [0 0 0 0 0 0 0] 0.2;
    waterSpecificWeight   waterSpecificWeight [1 -2 -2 0 0 0 0] 1e+04;
    degreeOfSaturation    degreeOfSaturation [0 0 0 0 0 0 0] 0.99;
    waterBulkModulus      waterBulkModulus [1 -1 -2 0 0 0 0] 2e+09;
}
```

`fvSchemes` must provide `laplacian(DD,D)` and a default `laplacian` entry for
the pressure equation, and `fvSolution` must provide solvers for `p` and `D`.

### Boundary conditions

Displacement boundaries use the standard solids4foam patch types. Pore
pressure uses the usual OpenFOAM scalar patch types: `fixedValue` for a
drained boundary, `zeroGradient` for an undrained one.

Note that on a traction boundary the `pressure` entry is the mechanical
traction pressure, not the pore pressure; the two are independent.

### Field glossary

- `p`: pore pressure; primary hydraulic unknown, written each output time.
- `grad(p)`: pore-pressure gradient.
- `D`, `DD`: total and incremental displacement.
- `pointD`, `pointDD`: displacement at mesh points.
- `grad(D)`, `grad(DD)`: displacement gradients.
- `sigma`: symmetric stress tensor; with `poroMechanicalLaw` this is the total
  stress, i.e. effective stress minus the pore-pressure contribution.
- `U`: velocity field, computed as `ddt(D)`; the `div(U)` term is what couples
  the momentum equation back into the pressure equation.

---

## Developer Notes

### Class role

`poroLinGeomSolid` inherits directly from `solidModel`. The key design choices
are:

- `D` is the primary solution variable (`solutionD()` returns `D()`);
- `nonLinGeom()` returns `LINEAR_GEOMETRY`;
- the momentum equation is the same deferred-correction Laplacian form used by
  `linGeomTotalDispSolid`, with the momentum stabilisation term applied
  explicitly;
- the poroelastic coupling is one-directional in each equation:
  displacement enters the pressure equation through `div(U)`, and pressure
  enters the momentum equation only through the mechanical law's stress.

### Construction

The constructor calls the base `solidModel` constructor, reads `p`
(`MUST_READ`), creates `grad(p)`, reads the five required poroelastic
properties, forms `rKprime_`, and forces creation of `p.oldTime()`. The
implicit stiffness fields `impK_`, `impKf_` and `rImpK_` come from the
mechanical law. It then stops if an old convergence entry is set.

### `evolve()`

Each outer iteration:

1. stores `p`, assembles and solves the pressure equation, relaxes `p`, and
   updates `grad(p)`;
2. stores `D`, updates the momentum stabilisation, assembles

   ```text
   rho*d2dt2(D) == laplacian(impKf, D) - fvc::laplacian(impKf, D)
                 + fvc::div(sigma) + rho*g + impK*stabilisation
   ```

   then relaxes and solves it, and under-relaxes `D`;
3. updates `DD`, `grad(D)`, `grad(DD)`, then `U` — which the next pressure
   equation consumes — and `sigma`;
4. refreshes `impKf_` from the mechanical law every tenth iteration. `impK_`
   and `rImpK_` are deliberately _not_ refreshed, because they are used by the
   traction boundary conditions.

After each iteration `checkConvergence()`
(`solidModels/solidModel/checkConvergence.H`) is called once for `p` and once
for `D`, with its own output turned off, given the initial residual of the
field's linear solve, the largest such residual of the earlier iterations in
the time step (or the current one while those were all zero), and the L2 norms
of the field and of its change since the previous corrector, taken before
under-relaxation. Both are always evaluated, so either can stop the run on
divergence or at `nCorrectors`. The model writes
the residuals of both fields in one table. Afterwards `pointD` and `pointDD`
are updated once. `evolve()` always returns `true`.

### Traction boundary treatment

`tractionBoundarySnGrad()` is the standard linear-geometry form,

```text
((traction - n*pressure) - (n & (sigma - impK*gradD)))*rImpK
```

evaluated with the cell-centred stress and gradient.

### Accuracy and speed

On one-dimensional consolidation of a layer loaded on its drained surface
(Terzaghi), the model agrees with the exact solution. With 40 cells through the
layer, a linear elastic skeleton and the soil constants of `stripFooting`, the
largest errors for `Tv` from 0.09 to 0.87 are 0.8% of the initial pore pressure
and 0.5% in the displacement (L2 norms).

The outer loop is slow close to failure. In `stripFooting` a time step takes
about 175 correctors while the soil is elastic, 1800 at a load of 3.4 times the
cohesion and 5900 at 3.8 times. Keep `stopOnError yes`, the default, so that a
step that does not converge is not missed, and raise `nCorrectors` when needed.

Under-relax the fields, not the equations. On OpenFOAM, an entry for `D` under
`relaxationFactors/equations`, with any factor, also slows down the displacement
components that a symmetry or `fixedDisplacementZeroShear` patch leaves free,
and `stripFooting` then takes about twenty times as many correctors. The pore
pressure needs a field factor of about 0.3; with 0.7 the loop diverges in
`stripFooting`.

### Extension points

- `evolve()` for a different coupling strategy between the two equations.

The poroelastic properties are currently read as uniform `dimensionedScalar`
values from `solidProperties`. Spatially varying properties, or a
nonlinear permeability, would need those members to become fields.

---

## Tutorials

Cases that select `poroLinearGeometry`:

- `solids/poroelasticity/stripFooting`
- `solids/poroelasticity/rodAndSeabed`
- `solids/poroelasticity/suctionCaission`
