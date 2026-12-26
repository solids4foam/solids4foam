# Normal viscous term of the wall pressure conditions

`Test-wallNormalViscousTerm` checks the normal viscous term of the
wall-normal momentum equation, `wallNormalMomentum::faceViscousNormal`, which
sets the pressure gradient of `movingWallPressure`, `elasticWallPressure` and
the `momentumBalanceWallPressure` walls of `newtonIcoFluid`. At a no-slip wall
the pressure gradient is

```text
n & grad(p) = n & (div(nu*(grad(U) + T(grad(U)))) + f - a)
```

and the condition gives the wall pressure `p_P + g/deltaCoeffs`. The term is
evaluated at the wall faces from the circulation of the vorticity round each
face, `n & laplacian(U) = -n & curl(curl(U))` for a divergence-free velocity.

## The case

The mesh is an annular sector, the wall `r = 1` and the outer boundary
`r = 1.5`, with the outer arc rotated by 0.25 rad so that the cell faces
across the wall layer are about 30 degrees from the wall normal, and graded
along and away from the wall. The velocity is set to a closed-form
divergence-free field with `laplacian(u) = -K^2 u` (a stream function in 2-D,
the curl of a vector potential in 3-D), at the cell centres and on every
boundary face, so the wall moves. With `-variableMu` the viscosity is
`1 + 0.5 x - 0.3 y`.

A second mesh is an axisymmetric wedge (5 degrees about the z axis) of the
annulus `0.5 < r < 1`, `0 < z < 1`, with the wall `z = 0`, and the
axisymmetric field `u_r = -r f'(z)/2`, `u_z = f(z) + r^2`,
`f = sin(2 z + 0.3)`, whose radial variation needs the rotation of the point
values to the wedge planes.

A third mesh is an L-shaped 2-D domain round a convex 90 degree corner of the
wall (fluid angle 270 degrees, as at the trailing corners of the Turek-Hron
flag), rotated and graded, with the 2-D field. The point values at the corner
are not fitted across the two sides; mixing them would give an error on the
faces next to the corner that grows like `1/h`.

A fourth mesh is a domain round a ridge of the wall with a bevel that is one to
three cells wide, between two sides whose normals are 50 degrees from that of
the bevel. The wall faces of the bevel have only the other columns of the bevel
on their side of the sharp edges. A bevel two cells wide does not determine the
quadratic fits across it, and one cell wide not even the linear ones. In 3-D
the lines between the columns are slightly curved, so that the columns are not
quite straight, as on a mesh that moves with a deforming wall, and the faces
can be skewed.

## Checks

`regressionTest.sh` runs the application on 2-D meshes of 10 to 160 cells
along the wall (uniform and variable viscosity), on 3-D meshes of 8 to 64
cells, on wedge meshes of 10 to 80 cells and on corner meshes of 10 to 160
cells per side, and checks, on the two finest meshes of each series:

1. that the face term converges at least at order 0.8 (L2 and maximum over
   the wall), and the wall pressure increment it gives, `g/deltaCoeffs`, at
   least at order 1.8;
2. that the face term is consistent: its projection on the exact term,
   `sum(g g_exact)/sum(g_exact^2)`, is within 2 % of 1;
3. on the corner meshes, that the largest error on the faces next to the
   corner (`cornerLinf`) converges at least at order 0.8;
4. on 3-D meshes with a bevel two cells wide, that the `gain` is less than 10:
   the largest magnitude of the term, times `h^2`, for a unit velocity that
   varies from cell to cell. Unfiltered quadratic fits would have coefficients
   of opposite signs that are larger by orders of magnitude, which stalls the
   Newton iterations of a coupled solution;
5. on meshes with skewed faces, also with fits that are filtered fully or in
   part, that the results do not change (relative `1e-8`) when the points of
   each face are listed from another starting point. This includes a bevel of
   a single row of faces, graded along it, with coefficient sums below,
   between and above the limits of the filter;
6. on 2-D meshes with a bevel of three cells of widths 1, `T` and `T`, for `T`
   from 1 to 0.02, that the results change by less than `1e-4` when `T`
   changes by `1e-6`, also at the two limits of the filter (`T` = 1/5 and
   3/31), and that the gain times `T` is less than 10.

The errors of the finite volume operators in the wall cells (the `old`
columns) are printed for comparison: their normal component
does not converge (`oldRatio` is the fraction of the exact term they give),
so the wall pressure they give is only first-order accurate.

With `mpirun`, the 2-D case of 20 cells, the 3-D case of 16 cells, the corner
case of 20 cells and the 3-D case of 16 cells with a bevel two cells wide are
also run on two processors, with the processor boundary across the wall. In
2-D it is away from the edges of the wall patch; in 3-D it also crosses the
edges of the patch; on the corner mesh it passes through the corner and cuts
the faces of one side next to it; and it separates the two columns of the
bevel. The fits at the edges and corners use the faces of the whole patch, so
in each case the errors, and the terms on each face for the exact and the
varying velocity (`faceTerms.dat`), must equal the serial ones to a relative
`1e-8`.

The result lines, and the observed orders, are in
`regressionTests/log.checks`.

Run it with:

```bash
./regressionTest.sh
```

`tutorials/Alltest-regression` runs it with the tutorial regression tests.
