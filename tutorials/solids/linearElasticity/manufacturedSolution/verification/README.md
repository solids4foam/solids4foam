# Manufactured-solution verification study

This opt-in study is a convergence study. The default sweep
combines the segregated and PETSc SNES solution procedures with regular
hexahedral, dual-polyhedral, and distorted-hexahedral meshes. Their tetrahedral
variants remain available explicitly. The three high-order approaches,
`highOrder-movingLeastSquares`, `highOrder-pointLeastSquares` and
`highOrder-kExactLeastSquares`, are included on regular hexahedral and
tetrahedral meshes with polynomial degrees p=1, p=2, and p=3. The JSON `p`
entry sets `polynomialOrder` in each copied case. The per-variant JSON
`stencil_extra_cells` input sets `faceStencilExtraCells`, which all three
methods also use for the cell stencil when `cellStencilExtraCells` is absent.
It defaults to 45 for p=1, 55 for p=2, and 65 for p=3 in the supplied JSON, for
all three reconstruction methods. These correspond to nominal displacement
orders 2, 2 (instead of 3), and 4, respectively; stress involves a derivative,
with nominal orders 1, 2, and 3. High-order variants require a PETSc-enabled build.
Variant names include the polynomial degree, for example
`hex-highOrder-movingLeastSquares-p3`. The `tet-structured` mesh label identifies
the structured tetrahedral mesh from `gmsh/tet-structured.geo`; the driver maps
it to the `Allrun` mesh argument `tet`.

Source an OpenFOAM.com, OpenFOAM.org, or foam-extend environment, ensure the
tutorial library can be built, and run:

```bash
cd tutorials/solids/linearElasticity/manufacturedSolution/verification
./Allverify
```

The default levels use 5, 10, 20, and 40 cells per coordinate direction for
the hexahedral meshes and equivalent target spacings for Gmsh. Use `--quick`
for the first two levels, `--variants` for a comma-separated subset, `--levels`
for custom cell counts, and `--reuse` when resuming a sweep. For example:

```bash
./Allverify --quick
./Allverify --variants hex-segregated,poly-petscSnes
./Allverify --variants tet-structured-segregated,tet-structured-petscSnes --quick
./Allverify --variants hex-highOrder-movingLeastSquares-p3,tet-structured-highOrder-kExactLeastSquares-p2
```

Results are written under the ignored `verification/postProcessing/`
directory. Each variant must produce finite positive errors and, in a full
sweep, lower finest-mesh errors for the displacement and stress L2 and L-infinity
norms. Each variant has JSON `minimum_net_order` inputs for `displacement` and
`stress`, applied to both L2 and L-infinity. Full sweeps require the measured net
orders to meet or exceed these values. The net order uses the coarsest and
finest errors and effective mesh spacings; intermediate errors need not decrease
monotonically. The summary reports each measured order, threshold, and result.

The `hex-petscSnesPressure` variant runs the mixed displacement-pressure
approach and also records the pressure cell RMS and L-infinity errors
(`pressure_l2_pa`, `pressure_linf_pa`), the number of failed linear solves
(`failed_linear_solves`) and how many of those stopped at the iteration
limit, PETSc reason `DIVERGED_ITS` (`failed_linear_solves_iteration_limit`).
The RMS and L-infinity
pressure errors have separate thresholds, `pressure_l2` and `pressure_linf`
(other fields use one threshold for both norms). With levels 5, 10, 20 and 40
the measured net orders were 1.49 (RMS) and 0.90 (L-infinity) for the
pressure, and 1.48 and 0.91 for the stress, with no failed linear solve. The
pressure converges like the stress, not at second order, and for the same
reason: the O(h) treatment of the Dirichlet boundary (the normal gradient
from the boundary value and the first cell centre, the tangential gradient
from the cell, and a zero-gradient pressure) makes the gradient of the
displacement error, and so the pressure, first order in about three cell
layers next to the boundary, while the displacement stays second order
overall. The displacement-only `petscSnes` approach, with the pressure
reconstructed as $$-K \operatorname{tr}(\nabla \boldsymbol{u})$$, gives the same
orders (1.50 and 0.90). The largest errors are at the corners and edges;
excluding the cells within 0.05 m of the boundary gives second-order pressure
convergence (2.2 and 2.1), whereas excluding only the cells that own a
boundary face does not. The pressure stabilisation contributes about a tenth
of the error and does not change the orders, nor does its scale factor. The
thresholds, 1.25 (RMS) and 0.75 (L-infinity), are 0.24 and 0.15 below the
measured net orders; the successive orders were still increasing at the
finest level. On perturbed (`distHex`) meshes the least-squares gradient is
itself first order, so pressure thresholds there should not exceed about 1
(RMS) and 0.5 (L-infinity).

Initial thresholds are 1.5 for displacement and 0.5 for stress for standard
methods. High-order thresholds allow a 0.5 margin below the nominal orders:
1.5, 1.5, and 3.5 for displacement and 0.5, 1.5, and 2.5 for stress for p=1,
p=2, and p=3. These are editable expectations, not thresholds
calibrated against a completed full sweep.
Quick runs check finite positive errors and successful solver completion,
without enforcing the order thresholds. The CSV records p for high-order runs.
`--reuse` requires matching degree and stencil metadata; older runs without
it are rerun.
The kExact displacement errors compare cell averages; MLS errors compare
point values at cell centres. Stress errors use cell-centre values in both.
The study is not run by
`tutorials/Alltest` or `tutorials/Alltest-regression`.

`verification/Allclean` removes the generated `work/` and `postProcessing/`
directories, as does `./Allclean all` in the case directory; the plain case
`./Allclean` keeps them.
