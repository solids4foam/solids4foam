---
sort: 5
---

# Idealised Ventricle Inflation: `LandEtAl2015/problem2`

---

## Tutorial Aims

- Demonstrate the simulation of large-strain incompressible hyperelastic
  inflation of an idealised left ventricle.
- Show two solution approaches available in solids4foam:
  - PETSc SNES (default), as used in [1].
  - Block-coupled pressure-displacement (foam-extend), as used in [2].
- Show how the material law of the case can be changed, using the
  equivalent `isotropicFungElastic` law as an example.

---

## Case Overview

The case models the quasi-static inflation of an idealised, axisymmetric left
ventricle under an internal endocardial pressure that ramps linearly from
0 to 10 kPa over a unit pseudo-time. The myocardium is described with a
nearly-incompressible Guccione passive law; for the pressure-displacement
approach, an isotropic Guccione form is used (`cf = ct = cfs = 1`).

Four options are provided:

- `petsc` (default): solved with the
  `nonLinearGeometryTotalLagrangianTotalDisplacement` solid model and the
  PETSc SNES nonlinear solver. The mesh is generated with `blockMesh` and
  rotationally extruded with `extrudeMesh` to produce a full-revolution
  ventricle.
- `petscPressure`: the `petsc` case solved with the mixed
  displacement-pressure formulation (`solvePressure true`) of the same solid
  model, with the stabilisation of `LandEtAl2015/problem3`. Only
  `constant/solidProperties` and `system/fvSolution` differ; they are in
  `caseOptions/petscPressure`.
- `petscPressureQuasiStatic`: the mixed formulation solved quasi-statically,
  as published (described below).
- `pressureDisplacement`: solved with the foam-extend
  `coupledPressureDisplacementSolid` block-coupled solid model on a
  symmetric (one-quarter) tetrahedral mesh imported from a Fluent `.msh`
  file.

---

## Running the Case

The tutorial case is located at
`solids4foam/tutorials/solids/hyperelasticity/LandEtAl2015/problem2`. The
case can be run using the included `Allrun` script:

```bash
./Allrun
```

The default option uses the PETSc SNES approach. The script also supports
the mixed and the pressure-displacement solution options:

```bash
./Allrun petsc
./Allrun petscPressure
./Allrun petscPressureQuasiStatic
./Allrun pressureDisplacement
```

The `petsc`, `petscPressure` and `petscPressureQuasiStatic` cases require
OpenFOAM.com with PETSc enabled.
The `pressureDisplacement` option is foam-extend-only.

`petscPressureQuasiStatic` (`caseOptions/petscPressureQuasiStatic`) solves
the same problem quasi-statically, as published, with the mixed
displacement-pressure formulation of the total-Lagrangian solid model,
whereas `petsc` and `petscPressure` are dynamic. Only
`constant/solidProperties`, `system/fvSchemes` and its PETSc options differ
from the `petsc` case. It uses one representative stabilisation
configuration: momentum
`diffStencilLaplacian` (scale factor 20) and pressure
`generalisedEvenOrderLaplacian` with m = `laplacianPower` = 2 (counted from
zero; scale factor 0.1, Jacobian scale factor 1), and the published PETSc
settings (`petscOptions.split`: a Schur-complement field split with
BoomerAMG blocks and a relative linear tolerance of 1e-3). The
default mesh (1 620 cells) runs in under a minute in serial. Its apex
position is -27.56 mm, and -27.66 mm on the 12 960-cell level, 1.9% and
2.3% from the independent block-coupled solution below (which is fully
incompressible, whereas this material has a bulk modulus of 1 MPa).
`regressionTest.sh` checks it with the other approaches.

The factors quoted above are those tuned for an implicit stiffness of 2μ. The
solid model's `impK` is (4/3)μ, which multiplies the momentum stabilisation and
divides the pressure stabilisation, so
`caseOptions/petscPressureQuasiStatic/constant/solidProperties` holds the
momentum factors multiplied by 1.5 and the pressure factors by 2/3, which gives
the same stabilisation.

The default approach can also be run in parallel using:

```bash
./Allrun parallel
```

## Changing the Material Law

The material is defined in `constant/mechanicalProperties`, which `Allrun`
copies from `caseOptions/petsc/constant/mechanicalProperties`. To run the case
with a different law, edit that file. For example,
`caseOptions/isotropicFung/constant/mechanicalProperties` describes the
material with the isotropic Fung-type `isotropicFungElastic` law instead of
`GuccioneElastic`:

```text
heartTissue
{
    type            isotropicFungElastic;
    rho             rho [1 -3 0 0 0 0 0] 3000;
    c               c [1 -1 -2 0 0 0 0] 10e3;
    a               1.0;
    bulkModulus     bulkModulus [1 -1 -2 0 0 0 0] 1e6;
}
```

To run it, in a copy of the tutorial:

```bash
cp caseOptions/isotropicFung/constant/mechanicalProperties \
    caseOptions/petsc/constant/
./Allrun
```

With `c = k` and `a = cf = ct = cfs`, `isotropicFungElastic` is identical to
`GuccioneElastic`, so this gives the same results as the default case. The
regression test runs this variant to check that the two laws agree.

## Verification and Convergence Study

The opt-in [`verification/`](verification/) directory holds a mesh
convergence study. It refines the `blockMesh` divisions and the rotational
extrusion layers together, samples the deformed mid-wall line of Problem 2 of
Land et al. [3], and checks self-convergence of that line:

```bash
cd verification
./Allverify
./Allverify --variants petscPressureQuasiStatic   # the quasi-static mixed approach
```

The default sweep runs the 1 620-, 12 960-, and 103 680-cell levels; an
829 440-cell level is available explicitly. Over all four levels the mid-wall
line converges at a net order of 1.99, and the finest apex position differs
from an independent block-coupled mixed pressure-displacement solution by
0.99%. The study is separate from
`regressionTest.sh` and is not run by the normal tutorial test suites. See the
verification README for the mesh levels, options, and acceptance criteria.

---

## References

[1]
[P. Cardiff, D. Armfield, Ž. Tuković, and I. Batistić, "A Jacobian-Free
Newton-Krylov Method for Cell-Centred Finite Volume Solid Mechanics",
International Journal for Numerical Methods in Engineering, 127(3),
e70268, 2026.](https://doi.org/10.1002/nme.70268)

[2]
[A. Horvat, P. Milović, I. Karšaj, and Ž. Tuković, "A Block-Coupled
Finite Volume Method for Incompressible Hyperelastic Solids", Applied
Sciences, 15(23), 12660, 2025.](https://doi.org/10.3390/app152312660)

[3]
[S. Land, V. Gurev, S. Arens, et al., "Verification of cardiac mechanics
software: benchmark problems and solutions for testing active and passive
material behaviour", Proceedings of the Royal Society A, 471(2184), 20150641,
2015.](https://doi.org/10.1098/rspa.2015.0641)
