# correctedGauss gradient scheme

`Test-correctedGaussGrad` checks that the converged `correctedGauss` gradient
(`src/solids4FoamModels/numerics/correctedGaussGrad`) is exact for linear
fields on a skewed mesh. The interior points of a unit box are moved by up to
a quarter of the cell size, as a function of their position only, which makes
the faces skewed and non-planar. The fields

```text
D = b + x & G,   q = c + a & x
```

are set in the cells and on the boundary, whose patches all take one
condition, given by `-bc`: `fixedValue`, `fixedGradient`, `mixed` (value
fraction 0.3) or `directionMixed` (value fraction `n n`, as a symmetry or
normal-displacement condition; vector only). The gradients selected in
`system/fvSchemes` are:

- `grad(D)`: `correctedGauss 1 0.5` with the default lagged start, called as
  a segregated solid model calls it, `gradD = fvc::grad(D)`, until a call
  changes it by less than `1e-15`;
- `grad(Dg)`: started from Gauss and iterated to a tolerance in one call;
- `grad(Dl)`: the same, wrapped by `cellLimited` with coefficient 0, which
  must leave the coefficient for the wrapper;
- `grad(q)`: the scalar field, as `grad(Dg)`;
- `grad(Dlin)`: `Gauss linear`.

`regressionTest.sh` runs every condition on the 3-D mesh in serial and on two
processors, and on a 2-D (one cell thick, `empty`) mesh in serial, and checks
that:

1. every `correctedGauss` gradient has a largest error, relative to the exact
   gradient, below `1e-10` (round-off is about `1e-14`);
2. `Gauss linear` has a relative error above `1e-2`, so that the mesh is
   skewed enough for the first check to mean something.

The check fails if a log lacks a result or gives one that is not a finite
number. The parallel runs are reported as skipped where `mpirun` is not
available. The logs and `log.checks` are in `regressionTests`.

Run it with:

```bash
./regressionTest.sh
```

`tutorials/Alltest-regression` runs it with the tutorial regression tests.
`correctedGauss` is not built for foam-extend, so the check is skipped there.
