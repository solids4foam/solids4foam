# Manufactured-solution verification studies

These opt-in studies measure the spatial and temporal convergence of the total
Lagrangian solid model with the neo-Hookean manufactured solution. They are
separate from the normal tutorial regression suite because they run many cases.

Source an OpenFOAM.com, OpenFOAM.org, or foam-extend environment, ensure the
tutorial library can be built, and run:

```bash
cd tutorials/solids/hyperelasticity/manufacturedSolution/verification
./Allverify
```

`./Allverify` runs both studies. Use `--study spatial` or `--study temporal`
to run one of them, `--variants` for a comma-separated subset, `--levels` for
custom levels, `--quick` for the first two levels, `--reuse` when resuming a
sweep, and `--keep-going` to continue after a failed case. For example:

```bash
./Allverify --study spatial --variants hex-segregated,hex-petscSnes
./Allverify --study spatial --variants distHex-segregated --levels 5,10,20
./Allverify --study spatial --variants structTet-segregated,unstructTet-segregated
./Allverify --study spatial --variants hex-highOrder-kExactLeastSquares --quick
./Allverify --study temporal --variants Euler-segregated,backward-segregated
./Allverify --study temporal --levels 10,20,40,80,160,320
```

The cases run under the ignored `verification/work/` directory and the results
are written to the ignored `verification/postProcessing/` directory:
`spatial_convergence.csv`, `temporal_convergence.csv`, and
`verification_summary.md`.

## Spatial study

The case is run in the `steady` mode on 5, 10, 15, and 20 cells per coordinate
direction by default, which keeps the full sweep of all variants to about an
hour; finer levels can be requested with `--levels`, for example `--levels
5,10,20,40`. The displacement and stress errors with respect to the exact
solution are taken at the end of the load ramp from the volume-weighted L2 and
L-infinity norms printed by the `neoHookeanManufacturedSolution` function
object, so that the measured orders do not depend on the cell size distribution
of the distorted and tetrahedral meshes.

The default variants, named `<mesh>-<approach>`, combine the `segregated` and
`petscSnes` approaches with all four mesh types, the regular (`hex`) and
distorted (`distHex`) hexahedral meshes and the structured (`structTet`) and
unstructured (`unstructTet`) tetrahedral meshes, and the
`highOrder-movingLeastSquares`, `highOrder-pointLeastSquares` and
`highOrder-kExactLeastSquares` approaches with the `hex`, `structTet`, and
`unstructTet` meshes. The tetrahedral meshes
require Gmsh, and the PETSc SNES and high-order approaches require a
PETSc-enabled solids4foam build. The structured tetrahedral meshes have six
cells per hexahedron. The high-order approaches are not combined with the
distorted hexahedral mesh: with the 30 % point perturbation of
`perturbMeshPointsDict` the cubic reconstruction converges to a wrong solution,
and the reconstructed deformation gradient can have a negative determinant at a
face quadrature point, which stops the solver.

The net order is measured from the coarsest and finest errors and the effective
cell spacing. Each variant has `minimum_net_order` entries in the reference JSON
for the displacement and the stress, applied to both the L2 and L-infinity
norms; a full sweep passes when all measured net orders meet them and the finest
errors are lower than the coarsest ones. The initial thresholds are 1.5 for the
displacement and 0.5 for the stress with the second-order discretisation, and
3.5 and 2.5 with the cubic high-order reconstructions, a margin of 0.5 below
their nominal orders of 4 and 3; on the tetrahedral meshes the high-order
displacement threshold is 3.0, as the structured-tet L-infinity order
measured 3.5. Quick runs check only that the errors are
finite and positive.

## Temporal study

The case is run in the `dynamic` mode on a fixed 10x10x10 hexahedral mesh to the
end time 0.05 s with 10, 20, 40, 80, 160, 320, and 640 time steps by default,
for the first-order Euler, second-order backward (BDF2), and trapezoidal
Newmark-beta second time derivative schemes. A variant can set its own
`time_steps` list in the reference JSON, which `--levels` overrides. Like the
tutorial's `dynamic` mode, each case starts from the exact solution history
written by `initialiseNeoHookeanManufacturedSolution`: the old-time
displacements for Euler and backward, and the initial velocity and
acceleration for `NewmarkBeta`. Because the spatial error is fixed,
the errors with respect to the exact solution level off once the temporal error
falls below it. The temporal order is therefore measured from the differences
between the final displacement fields of successive time-step sizes: with `e_k =
||D(dt_k) - D(dt_{k+1})||`, the observed order between levels `k` and `k + 1` is
`log(e_k/e_{k+1})/log(dt_k/dt_{k+1})`. A full sweep passes when the order
measured from the finest three levels meets the `minimum_order` entry of the
variant, 0.8 for Euler and 1.5 for the second-order schemes. The errors with
respect to the exact solution are reported alongside. The final displacement
fields are written in ASCII with 12 significant digits for this comparison.
The differences are root-mean-square values over the cells, which equal the
volume-weighted norms on this uniform mesh.

Each temporal variant sets the `timeFunction` in the dynamic parameters file of
the copied case. The default variants use `cosineSquared`,
`T = 0.5*(1 - cos(omegaT*t))^2`, whose displacement, velocity, and
acceleration are all zero at `t = 0`. The `*-cosine` variants use the `cosine`
time function of the dynamic mode, `T = 1 - cos(omegaT*t)`, whose initial
acceleration is nonzero. With the exact history, every scheme shows its
design order with both time functions, including `NewmarkBeta` with `cosine`,
which converged at first order only when it started from a zero stored
acceleration. With `cosine`, the Euler error converges at about second order
on the coarse levels and reaches its first-order range only beyond 640 time
steps, so the `Euler-*-cosine` variants run up to 2560 time steps.

The study is not run by `tutorials/Alltest`.

`verification/Allclean` removes the generated `work/` and `postProcessing/`
directories, as does `./Allclean all` in the case directory; the plain case
`./Allclean` keeps them.
