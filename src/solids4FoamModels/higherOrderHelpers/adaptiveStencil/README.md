# Adaptive stencils: `adaptiveStencilCoeffs`

The least-squares reconstructions (`movingLeastSquares`, `kExactLeastSquares`
and `pointLeastSquares`) fit a polynomial over a stencil of the nearest cells.
The stencil size is the same for the whole mesh: the number of polynomial
terms plus `faceStencilExtraCells` or `cellStencilExtraCells`. A few stencils,
typically one-sided ones next to boundaries or in thin parts, can be
ill-conditioned at that size, and the linear solver then stalls. Without this
option the only remedy is a larger stencil everywhere.

With `adaptiveStencilCoeffs` only the poorly conditioned stencils are
enlarged.

---

## Dictionary entries

The optional `adaptiveStencilCoeffs` dictionary goes in the dictionary of the
reconstruction scheme. Without it nothing changes.

```text
displacement
{
    type                  movingLeastSquares;
    polynomialOrder       3;
    faceStencilExtraCells 15;
    weightFunctionCoeffs
    {
        type radiallySymmetricExponential;
        k    6;
    }

    adaptiveStencilCoeffs
    {
        maxConditionNumber 100;
        maxExtraCells      30;
    }
}
```

- `maxConditionNumber` (required, greater than `1`): stencils whose condition
  number estimate is larger are enlarged.
- `maxExtraCells` (default: three times the number of polynomial terms): a
  stencil stops growing after this many cells have been added to it. With a
  very large value a stencil grows until there are no more cells to add.

The number of polynomial terms is the smallest stencil the scheme accepts.
For a cubic in two dimensions it is 10 for `movingLeastSquares` and 9 for
`kExactLeastSquares` and `pointLeastSquares`, which do not fit the constant
term.

---

## How the stencils are enlarged

1. All stencils are built with the size the scheme asks for.
2. The condition number of every least-squares system is estimated.
3. A stencil with an estimate above `maxConditionNumber` grows by half of
   the number of polynomial terms. It keeps its original cells, and the
   nearest further cells are added to them. Cells as distant as the last one
   added are added with it, so a stencil can exceed `maxExtraCells` by the
   rest of that group.
4. Steps 2 and 3 are repeated for the enlarged stencils until the estimate is
   acceptable, `maxExtraCells` is reached or there are no more cells to add.
5. The estimate does not always fall as a stencil grows. A stencil that is
   still above `maxConditionNumber` takes the size with the lowest estimate
   of those tried, and a warning gives the number of such stencils.

`movingLeastSquares` adapts its face stencils, the neighbour-side face
stencils of material interfaces, and its cell stencils. `kExactLeastSquares`
and `pointLeastSquares` adapt their cell stencils. For a face the estimate is
the largest one of its quadrature points.

The log reports each kind of stencil:

```text
Adaptive face stencils: 40 of 2070 enlarged in 2 passes, 0.02 s
    largest stencil: 35 cells
    largest condition number estimate: 99.0253
    stencils above maxConditionNumber (100): 0
```

In parallel the numbers are sums over the processors, so a stencil of a
processor face is counted twice.

---

## The condition number estimate

The estimate is the ratio of the largest to the smallest diagonal entry of
`R` from a column-pivoted QR decomposition of the weighted least-squares
matrix, with every polynomial term scaled to unit norm. It is cheap: it costs
a fraction of the solution of the least-squares system itself.

- It is a lower bound of the condition number of the scaled matrix. In tests
  on two-dimensional cubic stencils it was between 2 and 6 times smaller.
- It measures the geometry of the stencil. It is much smaller than the
  condition number written with `calcConditionNumber`, which is that of the
  unscaled matrix, so the two cannot be compared.
- It does not depend on the order of the cells in the stencil.

The scaling to unit norm alone would hide a stencil that misses a direction.
If all cells of a stencil lie on one line, the polynomial terms across that
line hold only round-off of the cell centres, and the scaling would turn it
into a direction that looks well resolved. A stencil is therefore taken as
singular or close to singular, and unable to determine the polynomial
accurately, when:

- a term is negligible next to the size that the extents of the stencil give
  it, e.g. the term across the line for cells on one line, or the mixed term
  for cells on the coordinate axes;
- a direction is negligible next to the largest one in the decomposition,
  which is an estimate above 3.3e7, e.g. for cells on a line that is not
  along a coordinate axis, or for cells that the polynomial needs and that
  have a negligible weight.

Negligible is smaller by a factor of 3e-8, the square root of the round-off
level, in all OpenFOAM flavours. The estimate of such a stencil is reported
as `GREAT`, which is `1e+15` (`4.5e+15` in OpenFOAM.org), and the stencil is
always enlarged.

In the `plateHole` check below the median estimate is 2 and nine stencils out
of ten are below 16, and `maxConditionNumber 100` was enough to remove the
stall.

Every stencil is estimated once, also when none is enlarged, and the
enlarged ones again in each pass. On the distorted three-dimensional mesh of
the checks below, the first estimate of the 5616 cubic face stencils takes
0.24 s, next to 0.04 s for building the stencils, and the six passes take
0.9 s of a 3.1 s run.

---

## Stencils that cannot be repaired

Some stencils are singular or close to singular at any size tried:

- A part of the mesh has fewer cells across its thickness than the
  polynomial order plus one: three layers of cells cannot determine a cubic
  across them. No stencil size helps; refine the mesh there or reduce
  `polynomialOrder`.
- The cells are so elongated that the nearest cells lie on one line or in
  one plane, and `maxExtraCells` is reached before a cell off that line or
  plane is added. A larger `maxExtraCells` helps.

The run then stops:

```text
420 least-squares systems of the face stencils are singular or close to
singular, the first one at (0.0333333 -0.0333333 0.05).
    The stencils, which are enlarged by at most maxExtraCells (30) cells,
    cannot determine a polynomial of order 3 accurately there.
    A typical cause is a part of the mesh with fewer than 4 cells across its
    thickness: refine the mesh there or reduce polynomialOrder.
    Another one is cells so elongated that the nearest cells lie on one line
    or in one plane: increase maxExtraCells.
```

It stops after the stencils are adapted, if the estimate of a stencil says
that no size tried can determine the polynomial, and again if a least-squares
system loses rank when it is solved. The second check covers every system,
including those of the boundary faces of `kExactLeastSquares` and
`pointLeastSquares`, which are not part of the estimate, and the stencils
that are built again after mesh motion. Both checks are made only with
`adaptiveStencilCoeffs`.

The rank is that of the system with the polynomial terms scaled to unit norm,
as in the estimate, so the scaling of the terms by very thin cells is not
taken for a loss of rank. On a 10 x 10 mesh of cells with an aspect ratio of
1e5, cubic `pointLeastSquares` with the option reproduces the gradients of
polynomial fields to 6e-10, with 48 of the 100 cell stencils enlarged and
estimates up to 44. Without the option the errors there are 3.5 to 6.5.

A system that stops the run need not be exactly singular. On a regular 8 x 8
square mesh with cubic `pointLeastSquares`, the `linear` weight function and
`maxExtraCells 1`, 16 stencils have full rank and an estimate of 6.6e7,
because the outermost cells, which the cubic needs, have a negligible
weight. Without the stop the gradient of a cubic field is reproduced to 1e-9
only. With `maxExtraCells 4` these stencils are repaired and the largest
estimate is 20.

---

## Parallel runs

The enlarged stencils are those of a serial run, whatever the decomposition.
The two processors of a processor face hold the same face stencil, and the
processor with the lower number decides its size for both. A face between
two materials has a stencil of its own on each side, and each side is
adapted on its own, also when the face is a processor face.

---

## Moving meshes and restarts

The enlargement is decided once, when the stencils are first built. When the
mesh moves the stencils are built again, and the same number of extra cells
is requested for each stencil without estimating again. A rigid motion
therefore leaves the stencils unchanged, as it does without this option.

The extra cells are not written to disk. A restarted run decides them again
on the mesh it restarts from. On a mesh that does not move these are the
stencils of the continuous run: on the `rotatingBlock` tutorial with the
total Lagrangian model, a run restarted halfway gives the same displacement
field.

With a moving mesh, a restarted run may choose slightly different stencils
than the continuous run, for the stencils that are close to
`maxConditionNumber`, and its results can then differ slightly. The updated
Lagrangian solid model cannot continue a run with the high-order residual at
present, so this does not arise with it.

---

## Diagnostic fields

With the debug switch of the scheme the final stencil sizes and estimates
are written as fields at the time the stencils are built:

```text
DebugSwitches
{
    movingLeastSquares 1;   // faceStencilSize, faceConditionEstimate,
                            // cellStencilSize, cellConditionEstimate
    cellLeastSquares   1;   // cellStencilSize, cellConditionEstimate
}
```

`cellLeastSquares` is the switch for `kExactLeastSquares` and
`pointLeastSquares`.

---

## Checks

`plateHole` tutorial, 1000 cells, `polynomialOrder 3`, serial, OpenFOAM
v2412, `maxConditionNumber 100`, default `maxExtraCells`:

| Scheme | Extra cells | Adaptive | Stencils enlarged | Linear iterations |
| --- | --- | --- | --- | --- |
| `movingLeastSquares` | 25 | off | – | 16, 21, 25 |
| `movingLeastSquares` | 15 | off | – | not converged |
| `movingLeastSquares` | 15 | on | 40 faces, 30 cells | 17, 26 |
| `kExactLeastSquares` | 25 | off | – | 17, 21 |
| `kExactLeastSquares` | 15 | off | – | not converged |
| `kExactLeastSquares` | 15 | on | 30 cells | 17, 21 |
| `pointLeastSquares` | 25 | off | – | 16, 21, 23 |
| `pointLeastSquares` | 15 | off | – | not converged |
| `pointLeastSquares` | 15 | on | 30 cells | 16, 21, 23 |

The tutorial itself uses 15 extra cells with the option.

The same case refined to 64,000 cells. The run time is the mean of three
runs. The errors are mean L2 errors at the cell centres against the
analytical solution, of the displacement and of the stress component with the
largest error (the largest von Mises stress is 2.6e6 Pa):

| Scheme | Extra cells | Adaptive | Run time | Displacement | Stress |
| --- | --- | --- | --- | --- | --- |
| `movingLeastSquares` | 25 | off | 8.98 s | 6.3e-12 m | 4.1 Pa |
| `movingLeastSquares` | 25 | on | 9.72 s | 6.3e-12 m | 4.1 Pa |
| `movingLeastSquares` | 15 | on | 7.62 s | 7.1e-12 m | 5.2 Pa |
| `kExactLeastSquares` | 25 | off | 7.97 s | 5.8e-12 m | 3.7 Pa |
| `kExactLeastSquares` | 25 | on | 8.31 s | 5.8e-12 m | 3.7 Pa |
| `kExactLeastSquares` | 15 | on | 6.62 s | 7.0e-12 m | 5.1 Pa |
| `pointLeastSquares` | 25 | off | 7.97 s | 5.1e-12 m | 3.6 Pa |
| `pointLeastSquares` | 25 | on | 8.22 s | 5.1e-12 m | 3.6 Pa |
| `pointLeastSquares` | 15 | on | 6.52 s | 6.4e-12 m | 4.9 Pa |

- With 15 extra cells and the option, 428 of the 128,560 face stencils and
  344 of the 64,000 cell stencils are enlarged, and the run is 15 to 18 %
  faster than with 25 extra cells in every stencil. Without the option 15
  extra cells do not converge in 10,000 linear iterations.
- The smaller stencils are slightly less accurate: the mean errors are 13 to
  27 % larger for the displacement and 29 to 38 % larger for the stress.
- With 25 extra cells no stencil is enlarged and the results are those
  without the option. The run is 3 to 8 % slower, which is the cost of
  estimating every stencil once.

`layeredPipe` tutorial, two materials, 6000 cells, `polynomialOrder 3`,
serial, `maxConditionNumber 100`. Linear iterations of the whole solve:

| Scheme | 25 extra cells | 15 extra cells | 15 with the option |
| --- | --- | --- | --- |
| `kExactLeastSquares` | 20 | 126 | 19 |
| `pointLeastSquares` | 20 | 186 | 19 |
| `movingLeastSquares` | 22 | 21 | 20 |

With 15 extra cells and the option, 112 of the 6000 cell stencils are
enlarged, and 224 of the 12,170 face stencils of `movingLeastSquares`.

Uniform hexahedral meshes of the `manufacturedSolution` cube,
`pointLeastSquares`, `maxConditionNumber 100`, polynomial reproduction with
`Test-highOrderGrad`:

| Mesh | Order | Extra cells | `maxExtraCells` | Result |
| --- | --- | --- | --- | --- |
| 16 x 16 x 6, flat cells | 1 | 2 | 16 | all 1536 enlarged, exact |
| 12 x 12 x 8 | 2 | 4 | 60 | 528 of 1152 enlarged, exact |
| 12 x 12 x 3, three layers | 3 | 4 | 60 | stops: all 432 singular |

On the first mesh the nearest cells lie in one plane. On the second one a
larger request can return the same stencil, as all cells at one distance are
added together, and the stencils have to keep growing.

`manufacturedSolution` tutorial, 1728 distorted hexahedra,
`movingLeastSquares`, `polynomialOrder 3`, 30 extra cells: the linear solver
does not converge without the option. With `maxConditionNumber 30` and
`maxExtraCells 60` it converges in 19, 30 and 32 iterations. A fifth of the
face stencils stay above 30 there, with estimates up to 62, and keep the size
with the lowest estimate.
