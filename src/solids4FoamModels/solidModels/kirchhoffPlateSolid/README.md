---
sort: 15
---

# kirchhoffPlateSolid

This page documents the Kirchhoff thin-plate solid model. The runtime type is:

```text
kirchhoffPlate
```

Unlike every other solid model in solids4foam, this one does not discretise a
three-dimensional continuum. It solves the Kirchhoff plate equations on a
**finite area** mesh — a two-dimensional surface mesh — for the transverse
deflection `w` and the moment sum `M`. The formulation is the rotation-free
one of Torlak (2006), which splits the fourth-order plate equation into two
coupled second-order equations so that standard Laplacian discretisations can
be used.

```warning
This model requires a **finite area** mesh and OpenFOAM.com **v2412 or newer**.
The shipped tutorials explicitly exclude OpenFOAM.org and foam-extend. The
class itself is compiled for all forks, but the finite-area machinery it needs
is not available everywhere.
```

---

## User Guide

### What this model solves

The plate equations are split as:

```text
M equation:  rho*h*d2dt2(w) = laplacian(M) + p
w equation:  laplacian(bendingStiffness, w) + M = 0
```

where `w` is the transverse (out-of-plane) deflection, `M` is the moment sum,
`p` is the net transverse pressure, `h` is the plate thickness, `rho` is the
density, and the bending stiffness is

```text
bendingStiffness = E*h^3/(12*(1 - nu^2))
```

By default the two equations are solved segregated, one after the other,
inside an outer loop. The rotation field `theta = -grad(w)` is updated each
iteration and used by the clamped and free edge conditions. With
`coupled yes;` both equations and their edge conditions are solved as one
linear system instead.

### Restrictions

The constructor enforces:

- exactly **one** material — multi-material cases abort;
- the mechanical law must be `linearElastic`, from which `rho`, `E` and `nu`
  are read once at construction.

Beyond that:

- `tractionBoundarySnGrad()` is `notImplemented`, so ordinary solid traction
  boundary conditions cannot be used;
- the stress field `sigma` is never calculated, and its write option is
  switched to `NO_WRITE` at the end of `evolve()`;
- the volume mesh must be exactly one cell thick, with two opposite patches of
  equal face count. The constructor locates the finite-area patch and its
  shadow patch automatically, and aborts if the mesh does not satisfy this.

### Supported solution algorithms

This model does not read `solutionAlgorithm`. It has two solvers:

- the default segregated implicit loop over the two scalar equations. The
  clamped and free edge conditions couple `M` and `w` explicitly and are
  under-relaxed, so the loop can need thousands of correctors;
- with `coupled yes;`, a block-coupled solver that assembles both equations
  and their edge conditions into one matrix and solves it with PETSc, a direct
  solve by default. It needs OpenFOAM.com and solids4foam compiled with PETSc,
  runs in serial, and supports the `Euler` and `steadyState` schemes for
  `ddt(w)`. Its matrix always uses the least-squares gradient of `w` and the
  non-orthogonal correction of the Laplacians, and the model warns when
  `faSchemes` selects other schemes for them. The system is linear, apart
  from a deferred non-orthogonal correction of the clamped edge rows, and of
  the free edge rows with `strongFreeEdgeMoment no;`, where the boundary cell
  centres are offset along the edge. One solve is enough where that
  correction vanishes, and a few outer iterations with the same factorisation
  are needed otherwise.

### Model options

| Entry | Dimensions | Description |
| --- | --- | --- |
| `plateThickness` | `[0 1 0 0 0 0 0]` | Plate thickness `h`; required |

`plateThickness` is read with `lookup()`, so the model fails at construction if
it is missing. The optional entries are:

| Entry | Default | Description |
| --- | --- | --- |
| `coupled` | `no` | Solve `M` and `w` as one block-coupled system |
| `strongFreeEdgeMoment` | value of `coupled` | Free edge form, coupled only |

The two solvers treat a free edge differently by default. The segregated
solver imposes the vanishing bending moment through the extrapolated edge
displacement (`freeEdgeDisplacement`). The coupled solver imposes it through
the edge value of `M` (`strongFreeEdgeMoment yes;`), which is second order on
uniform meshes instead of first and converges on skewed and triangular
meshes. It requires `w` to vanish where a free edge meets a fixed-value edge
and stops with an error otherwise. `strongFreeEdgeMoment no;` selects the
extrapolated edge displacement in the coupled solver, which then gives the
solution of the segregated solver; the model stops with an error if
`strongFreeEdgeMoment yes;` is set without `coupled yes;`.

The extrapolated edge displacement is not consistent where the centres of
the cells at a free edge are offset along the edge, as on skewed and
triangular meshes: its error does not decrease with the mesh spacing. The
model warns when the offset on a free edge patch exceeds 5% of the distance
of the cell centre to the edge.

Both solvers use the same convergence check as the total displacement solid
models, applied to `M` and to `w` separately:

| Entry | Default | Description |
| --- | --- | --- |
| `rTol` | `1e-06` | Residual relative to the largest earlier one |
| `aTol` | `1e-50` | Absolute residual |
| `sTol` | `1e-10` | Change in a field relative to the field, as L2 norms |
| `divTol` | `1e6` | Stop if a residual exceeds this times the largest earlier |
| `nCorrectors` | `10000` | Maximum number of outer correctors |
| `stopOnError` | `yes` | Stop on divergence or at `nCorrectors` (NaN always) |
| `infoFrequency` | `100` | Frequency for solver progress output |

A field passes when any of `rTol`, `aTol` and `sTol` is met, and the loop
stops when `M` and `w` both pass. The norms of `sTol` are those of the field
over the area faces and of its change since the previous corrector, taken
before under-relaxation. The residual depends on the solver:

- segregated: the initial residual of the linear solver of the field's
  equation, which OpenFOAM normalises;
- coupled: the residual of the whole block system at the current solution,
  divided by the norm of its right-hand side, so `M` and `w` share one
  residual. It is taken before each solve, since it is one matrix-vector
  product: after the first solve it measures the change of the deferred
  correction, and where that vanishes the loop stops after one solve.

`rTol` and `divTol` are relative to the largest residual of the earlier
iterations in the time step, rather than to the first as in the total
displacement models. In the segregated loop the `M` equation sees the update
of `w` one iteration late, through the edge conditions and the inertia, so
`M` can have no residual in the first iteration; a plate loaded only through
its edge conditions is an example. Until a field has a residual, its current
residual is the reference. The older `solutionTolerance` and
`alternativeTolerance` entries are no longer read; a case that sets them
stops with an error.

Tight tolerances are usual here; the tutorials use `rTol` of `1e-8` or
`1e-10`.

### Required input files

Because the primary fields live on the finite-area mesh, the case layout is
different from the other solid models:

- `0/finite-area/w`, `0/finite-area/M` and `0/finite-area/p`, all `MUST_READ`;
- `0/finite-area/D`, normally `calculated`, since it is mapped from `w`;
- `system/finite-area/faMeshDefinition`, `faSchemes` and `faSolution`;
- `constant/solidProperties`;
- `constant/mechanicalProperties`, selecting a single `linearElastic` law;
- `constant/g` and `constant/dynamicMeshDict`.

The finite-area mesh is generated with `makeFaMesh` before running
`solids4Foam`.

### Recommended dictionary setup

Minimal example for `constant/solidProperties`:

```text
solidModel     kirchhoffPlate;

kirchhoffPlateCoeffs
{
    plateThickness       plateThickness [0 1 0 0 0 0 0] 0.1;

    nCorrectors          1000;
    rTol                 1e-10;
}
```

`faSchemes` and `faSolution` provide the schemes and linear solvers for `w`
and `M`; the ordinary `fvSchemes` and `fvSolution` are still read but the plate
equations do not use them.

### Boundary conditions

The boundary conditions are finite-area patch fields on `w` and `M`, not the
usual `fvPatchField` types. Three are provided by this model:

| Patch type | Field | Purpose |
| --- | --- | --- |
| `clampedMoment` | `M` | Clamped edge; sets the moment from the rotation |
| `freeEdgeDisplacement` | `w` | Free edge; vanishing bending moment |
| `freeEdgeMoment` | `M` | Free edge; vanishing Kirchhoff shear force |

A free edge takes `freeEdgeDisplacement` on `w` together with
`freeEdgeMoment` on `M`, and the model stops with an error if a patch has
only one of them. The two conditions run in serial only, a smooth free edge
has to be one patch, and it needs at least two edges between two corners of
the plate. A free edge can end on a fixed-value edge, on another free edge or
on a `zeroGradient` edge of `w`; any other condition there stops the run. A
simply supported edge is `fixedValue` on `M` with `fixedValue` on `w`; a
symmetry edge is `zeroGradient` on both. The transverse pressure `p` is
normally `zeroGradient` on all edges, with its internal field setting the
load.

### Field glossary

Finite-area fields, on the surface mesh:

- `w`: transverse deflection; primary unknown.
- `M`: moment sum; primary unknown.
- `p`: net transverse pressure load.
- `theta`: rotation, `-grad(w)`.

Volume fields, mapped from the above onto the single-layer volume mesh so that
ordinary post-processing tools can read them:

- `wVf`, `MVf`, `pVf`, `thetaVf`: the mapped counterparts.
- `D`: displacement, mapped from `w*faceAreaNormals`, i.e. the deflection
  applied along the plate normal.
- `pointD`, `pointDD`, `DD`, `U`: derived from `D` as usual.

`sigma` exists but is never calculated and is not written.

---

## Developer Notes

### Class role

`kirchhoffPlateSolid` inherits from `solidModel` and holds a `faMesh`
(`aMesh_`) built from the volume mesh. It satisfies the `solidModel` interface
by mapping its finite-area solution onto the volume fields the rest of
solids4foam expects.

- `nonLinGeom()` returns `LINEAR_GEOMETRY`;
- the primary unknowns are `w_` and `M_`, not `D`;
- `D` is an output, reconstructed from `w`.

### Construction

The constructor builds `aMesh_`, reads `w`, `M` and `p` on the area mesh
(`MUST_READ`) and creates their volume counterparts, creates `theta` and
`gradTheta`, and reads `plateThickness`. It then validates the mechanical
model — one law, and that law `linearElastic` — extracts `rho`, `E` and `nu`,
and forms `bendingStiffness_`.

`calcAreaPatches()` identifies the finite-area patch and, from the first cell,
the opposite "shadow" patch by finding the face whose normal is most
anti-parallel. It aborts if the two patches do not have equal face counts,
which is the check that the mesh is one cell thick.

### `evolve()`

An outer mesh-update loop wrapping either `solveCoupled()` or the segregated
equation loop. Each iteration of the segregated loop:

1. assembles and solves the `M` equation. `fac::d2dt2` is not available, so
   the second time derivative is formed manually as
   `(fac::ddt(w) - fac::ddt(w.oldTime())*deltaT/deltaT0)/deltaT`, where
   `deltaT0` is the previous time step, and all terms are moved to the
   left-hand side because `==` is not supported for `faScalarMatrix` here.
   The two derivatives take the `ddt(w)` and `ddt(w_0)` schemes of
   `faSchemes`, and the model stops with an error if these differ;
2. relaxes and solves the `w` equation
   `fam::laplacian(bendingStiffness, w) + M`;
3. updates `theta = -fac::grad(w)` and `gradTheta`, the latter being used for
   the non-orthogonal correction in the clamped and free edge conditions.

After each iteration `checkConvergence()`
(`solidModels/solidModel/checkConvergence.H`) is called once for `M` and once
for `w`, with its own output turned off, given the initial residual of the
field's linear solve, the largest such residual of the earlier iterations in
the time step (or the current one while those were all zero), and the L2 norms
of the field and of its change since the previous corrector, taken before
under-relaxation. Both are always evaluated, so either can stop the run on
divergence or at `nCorrectors`. The model writes the residuals of both fields
in one table.

`solveCoupled()` assembles the block system once, with `M` and
`bendingStiffness*w` in every area face and on every boundary edge as the
unknowns, and keeps the matrix and its factorisation while the coefficients
do not change. Its outer loop evaluates the residual of the system at the
current solution, calls `checkConvergence()` for `M` and for `w` with that
residual and the L2 norms of the last change of each field, and solves again
only if the check does not pass.

After convergence, `M`, `w`, `theta` and `p` are mapped to their volume
counterparts with `mapAreaFieldToSingleLayerVolumeField()`, `D` is built as
`w*aMesh_.faceAreaNormals()` and mapped, and `pointD`, `DD`, `pointDD` and `U`
follow. Finally `sigma().writeOpt()` is set to `NO_WRITE`.

### Extension points

- `solveCoupled()`, which handles the edge conditions by their type names: a
  new edge condition needs its rows there as well as its finite-area patch
  field for the segregated loop;
- `setTraction()` and the finite-area patch fields for new edge conditions;
- `tractionBoundarySnGrad()`, currently `notImplemented`, if the model is ever
  to participate in fluid-solid interaction.

Extending this class to Mindlin-Reissner plates would mean carrying the
rotations as independent unknowns rather than deriving them from `grad(w)`.

---

## Tutorials

Cases that select `kirchhoffPlate`:

- `solids/beamsPlatesShells/squarePlate` — a clamped square plate under
  uniform pressure, compared against an analytical solution built by the
  case's own `squarePlateAnalyticalSolution` utility.
- `solids/beamsPlatesShells/cantileverPlate` — a plate clamped on one edge
  and free on the other three.
- `solids/beamsPlatesShells/doublyClampedPlate` — a plate clamped on two
  opposite edges and free on the other two.
- `solids/beamsPlatesShells/annularPlate` — an annular plate with a curved
  free edge, compared against closed-form solutions.
- `solids/beamsPlatesShells/manufacturedSolutionPlate` — a manufactured
  solution on uniform, skewed and triangular meshes.
