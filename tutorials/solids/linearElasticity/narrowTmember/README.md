---
sort: 2
---

# Stress analysis of a narrow T-section component: `narrowTmember`

Prepared by Philip Cardiff

---

## Tutorial Aims

- Demonstrate how to perform a linear-static stress analysis of a 3-D
  engineering component in solids4foam;
- Compare the performance of two variants of the same tutorial case:
  `petscSnes`, which uses the `linearGeometryTotalDisplacement` solid model
  with a PETSc SNES solution algorithm; and `segregated`, which uses the same
  solid model with an implicit segregated solution algorithm.

## Case Overview

This case comprises a narrow engineering component with a T cross-section
(Figure 1). This case was proposed as a benchmark by
[Demirdzic et al., 1997, Benchmark solutions of some structural analysis
problems using the finite-volume method and multigrid acceleration. Int J Numer
Methods Eng.](<http://refhub.elsevier.com/S0045-7949(16)30604-6/h0015>)
Due to symmetry, the solution domain consists of one-quarter of the component. A
constant negative pressure of 1 MPa is applied to the lower surface, and the
upper left surface is fully clamped (Figure 1). The Young’s modulus is 210 GPa,
and Poisson’s ratio is 0.3. A radius $$R = 5$$ mm hole is located at the
expected stress concentration. Four separate systematically refined hexahedral
meshes (624, 4992, 39 936, and 319 488 cells) are examined here, mimicking the
meshes employed by Demirdzic et al.; the coarsest mesh is shown in Figure 2.

![Geometry](images/narrowTmember-geometry.png)

Figure 1 - Geometry and loading with dimensions in mm

![Mesh](images/narrowTmember-mesh.png)

Figure 2 - Coarest hexahedral mesh (624 cells)

---

## Running the Case

The tutorial case is located at
`solids4foam/tutorials/solids/linearElasticity/narrowTmember`. The case can be
run using the included `Allrun` script. Two variants are available:

```bash
./Allrun                # Defaults to the petscSnes variant
./Allrun segregated     # Segregated variant
```

In both cases, the `Allrun` script simply creates the mesh using `blockMesh`
and then runs the solids4foam solver.

The default `petscSnes` variant uses the `linearGeometryTotalDisplacement`
solid model with PETSc SNES.

The `segregated` variant uses the same `linearGeometryTotalDisplacement`
solid model as `petscSnes`, but with `solutionAlgorithm implicitSegregated;`
in `constant/solidProperties` and a conjugate gradient linear solver in
`system/fvSolution`. This variant is intended for comparison with the PETSc SNES
path using the same geometry and boundary conditions. `Allrun` links the
`*.segregated` files in place of the default ones, and `Allclean` restores the
default files.

The case can then be run as before, i.e. `> blockMesh && solids4Foam`.

---

## Expected Results

Figure 3 shows the $$\sigma_{xx}$$ and $$\sigma_yy$$ stress distributions on the
plane z = 0 m (symmetry plane) for the finest mesh. The predictions agree
closely with the results of Demirdzic et al. Further comparisons can be found in
[Cardiff et al., 2016, A block-coupled Finite Volume methodology for linear
elasticity and unstructured meshes, Comp. and
Struct.](https://www.sciencedirect.com/science/article/pii/S0045794916306046)

![Stress](images/narrowTmember-stress-results.png)

**Figure 3: Predicted stress component distributions on the plane z = 0:0 m
(right) compared with results from Demirdzic et al. (left).**

The wall-clock times and memory requirements for each run are given in Table 1,
where the results of a block-coupled solver and the `segregated` variant are
compared. The block-coupled results were obtained with the
`coupledUnsLinearGeometryLinearElastic` solid model, which was available on
foam-extend only and was removed in solids4foam v3.0. The block-coupled solver
used a bi-conjugate gradient stabilised linear solver
with ILU(0) preconditioner, while the `segregated` variant used an implicit
segregated solve with the same convergence tolerance of
$$1 \times 10^{-6}$$. In this case, the block-coupled solver is approximately
four times faster than the `segregated` variant but requires about four times
more memory.

```note
The wall-clock times given in Table 1 were recorded in 2015 using one core of a
2.4 GHz Intel Ivy Bridge CPU. Better performance can be expected using a new
machine.
```

**Table 1: Wall-clock time (in s) and maximum memory usage (in MB).**

| Mesh    | block-coupled |            | segregated |            |
| ------- | ------------- | ---------- | ---------- | ---------- |
|         | **Time**      | **Memory** | **Time**   | **Memory** |
| 624     | 0.2           | 15         | 0.7        | 8          |
| 4 992   | 2             | 58         | 6          | 24         |
| 39 936  | 29            | 340        | 98         | 88         |
| 319 488 | 421           | 2 400      | 2 220      | 560        |

```note
PETSc timing and memory data for the `petscSnes` variant have not yet been
added. Based on the current setup, the PETSc results are expected to be close
to, or better than, the block-coupled solver.
```

---

## Verification and Convergence Study

The opt-in [`verification/`](verification/) directory holds a mesh study. It
refines the tutorial `blockMesh` through the same mesh family used in the table
above, samples the equivalent (von Mises) stress along the arc $$r = 1.5R$$ in
the $$z = 0$$ plane, and compares it with the published curve:

```bash
cd verification
./Allverify
```

On the finest 319 488-cell mesh the sampled profile agrees with the published
curve to 1.7% RMS and 0.68% at the peak stress, and the change in the profile
between successive meshes gives a net order of 1.76. The study is separate from
`regressionTest.sh` and is not run by the normal tutorial test suites. See the
verification README for the mesh levels, options, and acceptance criteria.
