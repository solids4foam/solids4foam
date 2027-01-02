# RBF Mesh Motion Solver

`RBFMeshMotionSolver` moves internal mesh points by radial basis function
interpolation from selected boundary control points. It is intended for cases
where the moving boundary displacement is known, for example the fluid mesh in
a fluid-solid interaction case.

## Building

The library is built by default as part of `Allwmake`. It has no solids4foam
dependencies of its own, so it can be excluded from the build by setting

```bash
export S4F_NO_RBF=1
```

before building. `solids4FoamModels` is then compiled with `-DS4F_NO_RBF` and
does not link against `libRBFMeshMotionSolver`, which also removes the
`RBFMeshMotionSolver` mesh motion solver and the `rbf`
`interfaceToInterfaceMapping` from the runtime selection tables. Cases relying
on either of these will stop with an unknown-type error listing the available
selections.

Setting or unsetting the variable does not invalidate objects compiled with the
previous setting, so run `./Allwclean` before rebuilding when changing it.

## Example: `perpendicularFlap`

The `perpendicularFlap` tutorial has a small two-dimensional fluid mesh and is a
convenient starting point for testing the solver. The default tutorial uses the
finite-volume `velocityLaplacian` mesh motion solver; `./Allrun rbf` selects
this solver instead, with the settings in
`tutorials/fluidSolidInteraction/perpendicularFlap/constant/fluid/dynamicMeshDict.rbf`
(OpenFOAM.com):

```cpp
dynamicFvMesh dynamicMotionSolverFvMesh;

"solver|motionSolver" RBFMeshMotionSolver;
motionSolverLibs ("libRBFMeshMotionSolver.so");

RBFMeshMotionSolverCoeffs
{
    movingPatches    (flap);
    staticPatches    (upperWall lowerWall);
    fixedPatches     (inlet outlet);
    faceCellCenters  yes;

    interpolation
    {
        function     TPS;
        polynomial   no;
        cpu          no;
        fullCPU      no;
    }

    coarsening
    {
        enabled                 yes;
        tol                     0.05;
        minPoints               20;
        maxPoints               200;
        livePointSelection      yes;
        tolLivePointSelection   0.05;
        exportSelectedPoints    no;
        twoPointSelection       no;
        surfaceCorrection       no;
    }
}
```

The FSI mesh-motion code selects the RBF coupler from the mesh motion solver:
a `0/fluid/pointMotionU` file left in the case is not read, and does not need
to be removed.

For foam-extend builds, the entries inside `RBFMeshMotionSolverCoeffs` are read
directly from `dynamicMeshDict`, so omit the wrapper dictionary.

These settings are not intended to be universal optimum values; increase
`maxPoints`, tighten the tolerances, and inspect mesh quality for larger or
more distorted meshes.

## Moving Patch Motion

In a fluid-solid interaction case, the fluid mesh motion coupler passes the
displacement of the fluid interface points to the solver. The face-centre
motion is interpolated from it when `faceCellCenters` is `yes` (the default),
and the boundary control points are the patch face centres; with
`faceCellCenters no` they are the patch points. With `faceCellCenters no`,
the motion must come from the coupler: an update that moves the patches only
through the boundary values of `rbfMotionCentersField` stops with an error, as
that face motion cannot be turned into point motion independently of the
decomposition.

The RBF interpolation reproduces the motion of the control points only, and
the coarsening keeps only a subset of them. The solver therefore sets the
displacement of every moving patch point to the given point motion after the
interpolation, so that the fluid interface follows the solid interface
exactly. A point that is also on a fixed patch stays fixed, and in parallel
every processor moves a shared point in the same way. Without this, the fluid
and solid interfaces do not match, and the FSI coupling iterations stall:
`perpendicularFlap` with `./Allrun rbf` stopped in its first time step after
100 coupling iterations, with the residual held at 0.029 against the tolerance
of 0.001, and now takes 1.3 iterations per time step on average.

The first layer of cells next to a moving patch takes up the difference between
the exact motion of the patch points and the interpolated motion of the
interior points. With coarsening, that difference is about `tol` times the
displacement, so it must stay well below the height of the first cell layer:
for large displacements and thin near-wall cells, tighten `tol` and raise
`maxPoints`, and check the mesh quality (e.g. with `checkMesh`) at the largest
deflection. Otherwise the first cell layer can fold. The same holds next to the
fixed patches, which are reset to zero after the interpolation. Where tightening
the coarsening is too expensive, the error blending (below, on by default)
spreads the difference over the cells near the moving and fixed patches.

## Patch Lists

`movingPatches` are the boundary patches whose displacement drives the mesh
motion. In the flap case this is the fluid-side FSI patch, `flap`.

`staticPatches` are included as zero-motion control points. Use these for walls
or other boundaries that must anchor the interpolation.

`fixedPatches` are enforced back to zero after interpolation. Use these for
boundaries such as inlet and outlet patches where the mesh must remain fixed.

Do not put the same patch in more than one of these lists. Empty, wedge, and
processor patches should normally be omitted.

A point on both a moving and a fixed patch stays fixed. That is right where the
structure is clamped to the boundary, e.g. a flap on a wall. A patch that the
moving patch slides along, e.g. a symmetry plane, belongs in `staticPatches`,
not `fixedPatches`: in `fixedPatches` it holds the shared points, so the fluid
interface cannot follow the solid there and the coupling can stall. The solver
warns once when a held point has a prescribed motion that is not small.

## Interpolation Options

`function` selects the radial basis function. Valid values are `TPS`,
`WendlandC0`, `WendlandC2`, `WendlandC4`, and `WendlandC6`. The Wendland
functions require a positive `radius` entry in the `interpolation` dictionary.
`TPS` does not use `radius`.

`polynomial` adds a constant and linear polynomial term to the interpolation
system. This can improve rigid-body-like motion reproduction, but it increases
the dense system size.

`cpu` selects the memory-lean formulation: the factorisation of the
control-point system is stored, and the point interpolation matrix is evaluated
at each interpolation. With `cpu no`, the solver instead stores the explicit
(dense) point interpolation matrix, which is faster per motion update but uses
considerably more memory for large meshes.

`fullCPU` additionally discards the factorisation after every motion update, so
the control point positions and the factorisation are rebuilt from the current
(deformed) mesh each time. This is the slowest and leanest option, and is only
needed when the control point positions themselves change during the run.
`fullCPU yes` implies `cpu yes`: setting `cpu no; fullCPU yes;` enables `cpu`
and issues a warning.

## Coarsening Options

Coarsening reduces the number of boundary control points used by the dense RBF
solve. This is useful for large boundary meshes, where using every moving and
static face centre can become expensive.

`enabled` switches coarsening on or off. With `enabled no`, all moving and static
control points are used.

`tol` is the relative error tolerance used by the greedy point selection. The
selection stops when both the global 2-norm error and maximum point error are
below this value, after at least `minPoints` have been selected, or when
`maxPoints` is reached.

`minPoints` and `maxPoints` bound the selected control-point count. For a larger
mesh, raise `maxPoints` if the reported coarsening error remains high.

`livePointSelection` recomputes the selected control points from the accumulated
motion during the run. This is usually preferable for FSI cases because the
important control points may change as the interface deforms.

`tolLivePointSelection` controls when live point selection is reused. If the
current selected points interpolate the accumulated boundary motion below this
relative tolerance, the solver reuses them; otherwise it selects a new set.

`exportSelectedPoints` writes the selected point coordinates to
`rbf-coarsening-greedy-selection-*.txt` and `.csv` files for inspection.

`twoPointSelection` may add a second point in the opposite error direction during
each greedy selection step. This can improve selection for motions with opposing
directions, at the cost of selecting points faster.

`surfaceCorrection` applies an additional WendlandC2 correction based on the
coarse interpolation error at the boundary. `ratioRadiusError` controls the
correction radius as a multiple of the maximum boundary interpolation error and
defaults to `10.0` when `surfaceCorrection` is enabled but `ratioRadiusError` is
not specified.

## Error Blending

The interpolation reproduces the prescribed motion only at the selected
control points. The moving patch points are then set to their given motion and
the fixed patch points to zero, but the points next to them keep the
interpolated motion. Where the cells next to these patches are thinner than
the interpolation error, e.g. at the sharp edges of a thin structure or at a
wall, the cells between the corrected patch points and the uncorrected points
next to them can fold.

The solver therefore blends this error into the points near the patches. This
is on by default. `errorBlending` in `RBFMeshMotionSolverCoeffs` switches it
off, or sets its distances:

```c++
errorBlending   no;     // switch the blending off

errorBlending           // or set any of these entries
{
    enabled         yes;
    innerDistance   0.001;  // default: 2 x mean moving patch face size
    outerDistance   0.01;   // default: 10 x innerDistance
    neighbours      12;     // default: 12; at least 2
}
```

At each motion update, the error at the moving and fixed patch points, i.e.
the prescribed minus the interpolated motion, is added to the points within
`outerDistance` of these patches. The error at a point is the average of the
errors at its `neighbours` nearest patch points, with modified Shepard
(inverse-distance) weights, so the correction equals the error at each patch
point. It is added in full within `innerDistance` of the patches, so that the
cells there follow the patch, and falls smoothly to zero at `outerDistance`.
Each update corrects the error of its own motion increment, so the
accumulated correction is that of the accumulated motion.

By default, `innerDistance` is twice the mean size of the moving patch faces,
i.e. about two cells next to the structure, and `outerDistance` is ten times
`innerDistance`. The size of a face is the square root of its area in 3-D,
and its longest edge projected onto the geometric directions in 2-D and
axisymmetric cases. If only one distance is given, the other follows from the
same ratio (with `innerDistance 0`, `outerDistance` is twenty face sizes). The
solver reports the distances it uses in the log.

Notes:

- The blending applies to motion given with `setMotion`, i.e. by the RBF fluid
  mesh motion coupler. Other updates skip it, with a warning when it was
  switched on in the dictionary.
- The distances and the weights are computed on the mesh of the first update
  after the start or a restart, so a restarted run does not exactly reproduce
  an uninterrupted one. A point shared by processors is corrected in the same
  way on each of them.
- The correction is continuous where each point has more than `neighbours`
  patch points within `outerDistance`, except at points exactly equidistant
  from their `neighbours` + 1 nearest patch points. Where the patch points are
  sparser, it may jump between neighbouring points. `neighbours` must be at
  least 2: with one neighbour, the correction would be the error at the nearest
  patch point, which jumps halfway between patch points.
- Only the moving and fixed patch points give errors. Points on static
  patches, or on patches in none of the lists, are corrected like interior
  points and may leave their plane, as the coarsened interpolation itself
  already allows. The displacement normal to the wall stays small: in
  `channelLeaflet`, without coarsening, the static wall points move by at most
  3.7e-5 m normal to the wall, i.e. 0.3 % of the wall cell height (7e-10 m
  without the blending), for a tip displacement of 0.44 m. In
  `perpendicularFlap`, with coarsening, they move by at most 2.1e-3 m (1.9e-3 m
  without the blending), for a flap displacement of 0.11 m.
- The addressing is built once. Each update then gathers the errors at all
  moving and fixed patch points on every processor, which costs little
  compared with the interpolation.

Effect of the default blending, against `errorBlending no` (OpenFOAM v2512):

- `hessenthalerFsi`, coarse mesh, 16 processes, t = 0-1 s: 3.30-3.31
  coupling iterations per step, `checkMesh` OK at every 0.1 s, maximum
  non-orthogonality 62.1-62.2°. Without the blending, the mesh folds at
  t = 0.6-0.7 s.
- `perpendicularFlap`, t = 0-1 s, serial and on 4 processes: 1.28 coupling
  iterations per step with and without; maximum displacement 0.111237 against
  0.111241 (serial).
- `TurekHron2006` FSI3, coupled from t = 2.0 to 2.5 s: 3.31 against 3.33
  coupling iterations per step; displacement peaks within 0.8 %, with the
  same period.
- `channelLeaflet`, t = 0-1 s: about 17 coupling iterations per step with and
  without; the tip displacement changes by up to 2.7e-4.
- The cost per step of the 2-D cases is unchanged.

In `hessenthalerFsi`, the coarsened interpolation leaves the points 0.2 mm
from the flap tip edges about 0.1 mm off, and moves the points 0.4 mm from the
outlet pipe wall by 0.5 mm towards it. Without the blending, these cells fold
at t = 0.6-0.7 s.
