---
sort: 4
---

# Annular plate with a curved free edge: `annularPlate`

---

Prepared by Ivan Batistić

---

## Tutorial Aims

- Demonstrate the free-edge boundary conditions of the finite area
  Kirchhoff-Love plate model on a curved edge, where the edge curvature enters
  the Kirchhoff shear force condition;
- Verify the predictions against closed-form solutions of the annular plate
  and measure the order of convergence.

---

## Case Overview

An annular plate with inner radius $$a = 1$$ m, outer radius $$b = 2$$ m and
thickness $$h = 0.1$$ m is loaded by a transverse pressure of amplitude $$p_0 =
1000$$ Pa, with Young's modulus $$E = 200$$ GPa and Poisson's ratio $$\nu =
0.3$$. The density is set to zero so that the single time step gives the static
solution. Three configurations are provided and selected by an argument of the
`Allrun` script:

| Configuration | Clamped edge | Free edge | Load |
| --- | :---: | :---: | --- |
| `clampedInner` (default) | $$r = a$$ | $$r = b$$ | uniform $$p_0$$ |
| `clampedInnerCosineLoad` | $$r = a$$ | $$r = b$$ | $$p_0 \cos\varphi$$ |
| `clampedOuter` | $$r = b$$ | $$r = a$$ | uniform $$p_0$$ |

The mesh has one block per quadrant with the circumferential edges as arcs;
the tutorial mesh has 16 radial and 152 circumferential cells. The fields `M`
and `w` in `0/finite-area` are symbolic links to the `*.clampedInner` or
`*.clampedOuter` versions, which `Allrun` sets. The cosine load varies over the
finite area faces, and since there is no field-expression utility for finite
area fields, `Allrun` compiles the small utility `setAnnularPlateCosineLoad`
from the `src` directory of the case and runs it after the finite area mesh is
created.

On a curved free edge with curvature $$\kappa$$ (positive on the convex outer
edge, negative on the concave inner edge) the Kirchhoff shear force condition
contains a curvature term, so the `freeEdgeMoment` condition imposes

$$
\frac{\partial M}{\partial n} = D (1 - \nu) \frac{\partial}{\partial s}
\left( \frac{\partial}{\partial s} \frac{\partial w}{\partial n}
- \kappa \frac{\partial w}{\partial s} \right),
$$

where the curvature is evaluated from the normals of the neighbouring edges.
For the axisymmetric configurations both terms vanish on the circular edge; the
cosine load exercises them, and the curvature term is about 40% of the
straight-edge term there. The `freeEdgeDisplacement` condition includes the
non-orthogonal correction of the normal slope, which matters on a curved edge.
The clamped edge uses `fixedValue` and `clampedMoment` as in the
`cantileverPlate` tutorial. On this geometry the explicit coupling of the
conditions is driven entirely by the clamped edge; a curved free edge alone
(for example with a simply supported inner edge) does not converge with the
present segregated scheme.

---

## Expected Results

The axisymmetric configurations have the classical solution [1]

$$
w(r) = C_1 + C_2 r^2 + C_3 \ln r + C_4 r^2 \ln r + \frac{p_0 r^4}{64 D},
$$

where $$C_4 = -p_0 r_f^2 / (8 D)$$ follows from the vanishing shear force at
the free edge $$r_f$$, and $$C_1$$ to $$C_3$$ from $$w = \partial w /
\partial r = 0$$ at the clamped edge and the vanishing radial moment $$w'' +
\nu w' / r = 0$$ at the free edge. The cosine load has the solution $$w =
f(r) \cos\varphi$$ with

$$
f(r) = A r + B r^3 + \frac{C}{r} + E\, r \ln r + \frac{p_0 r^4}{45 D},
$$

where the four constants follow from $$f = f' = 0$$ at the clamped edge and the
vanishing radial moment and Kirchhoff shear force at the free edge. The
verification script evaluates both solutions.

The deflection of the free edge is $$7.503 \times 10^{-6}$$ m for
`clampedInner`, $$7.214 \times 10^{-6}$$ m (amplitude of the $$\cos\varphi$$
mode) for `clampedInnerCosineLoad` and $$4.603 \times 10^{-6}$$ m for
`clampedOuter`. The tutorial mesh overpredicts them by 0.7%, 1.2% and 1.0%,
and the overprediction falls by a factor of two to five with every mesh
refinement (see the verification study below). The moment sum $$M$$ is
predicted to within 1% in the whole plate on the tutorial mesh, and for the
cosine load the normal gradient of $$M$$ on the free edge, which the curvature
term determines, is within 0.5% of the exact value.

---

## Running the Case

The case can be run using the included `Allrun` script, i.e. `> ./Allrun` for
the default
configuration or `> ./Allrun clampedInnerCosineLoad` and `> ./Allrun
clampedOuter` for the other two. The script links the boundary condition
files, creates the mesh using `blockMesh` (`> blockMesh`), creates the finite
area mesh using `makeFaMesh` (`> makeFaMesh`), writes the cosine load when
requested, and runs the case with the `solids4foam` solver (`> solids4Foam`).
The case runs with OpenFOAM.com v2412 or newer and takes a few seconds on the
tutorial mesh.

Setting `coupled yes;` in `constant/solidProperties` solves the `M` and `w`
equations with their edge conditions as one linear system with PETSc instead
of the segregated corrector loop; see the `cantileverPlate` tutorial. It takes
one solve and requires solids4foam to be compiled with PETSc. Its free edge
condition is more accurate than that of the segregated solver, so the two
solutions differ slightly; `strongFreeEdgeMoment no;` selects the condition
of the segregated solver, which gives the same solution.

---

## Verification and Convergence Study

The opt-in [`verification/`](verification/) directory adds the mesh-convergence
sweep for all three configurations. It scales the radial and circumferential
divisions by powers of two from $$8 \times 76$$ to $$64 \times 608$$ cells,
measures the error of the free-edge deflection, the relative $$L_2$$ errors of
$$w$$ and $$M$$ over the plate and, for the cosine load, the error of the
normal gradient of $$M$$ on the free edge against the closed-form solutions,
and reports the observed orders of convergence:

```bash
cd verification
./Allverify
```

The free-edge deflection converges to the exact solution in all three
configurations, at second order for `clampedInner` and between first and
second order for the other two (relative error against the exact solution):

| Mesh | Inner clamped | Inner clamped, cosine | Outer clamped |
|:---:|---:|---:|---:|
| 8 x 76 | 3.0% | 4.1% | 2.3% |
| 16 x 152 | 0.69% | 1.2% | 1.0% |
| 32 x 304 | 0.14% | 0.38% | 0.49% |
| 64 x 608 | 0.02% | 0.14% | 0.24% |
| Net order | 2.44 | 1.63 | 1.10 |

The relative $$L_2$$ error of $$w$$ follows the same trend (4.0% to 0.04% for
`clampedInner`), and the error of the free-edge normal gradient of $$M$$ for
the cosine load falls from 1.6% to 0.06% (net order 1.63). The whole
sweep takes about 35 minutes in serial on an Apple M4 Pro with the segregated
solver, almost all of it on the finest meshes.

The coupled solver imposes the vanishing bending moment on the free edge
through the edge value of `M` instead of through the extrapolated edge
displacement (see the `manufacturedSolutionPlate` tutorial).
`./Allverify --coupled` repeats the sweep with it in under a minute:

| Mesh | Inner clamped | Inner clamped, cosine | Outer clamped |
|:---:|---:|---:|---:|
| 8 x 76 | 3.2% | 3.3% | 0.66% |
| 16 x 152 | 0.80% | 0.83% | 0.17% |
| 32 x 304 | 0.20% | 0.21% | 0.04% |
| 64 x 608 | 0.05% | 0.05% | 0.01% |
| Net order | 2.00 | 2.00 | 1.99 |

All three configurations then converge at second order, also in the $$L_2$$
errors of $$w$$ and $$M$$. The gain is largest where the extrapolated edge
displacement is first order: the error of `clampedOuter` on the finest mesh
falls from 0.24% to 0.01%. For `clampedInner` the extrapolated edge
displacement is already second order and slightly more accurate.
`./Allverify --extrapolated` runs the coupled solver with
`strongFreeEdgeMoment no;`, the condition of the segregated solver.

The study is separate from `regressionTest.sh` and is not run by the normal
tutorial tests. See the verification README for the mesh levels, options and
acceptance criteria.

![Figure 1: Relative errors against the radial mesh
spacing](./images/annularPlate-convergence.png)

Figure 1: Relative errors of the free-edge deflection and of $$w$$ against the
radial mesh spacing for the three configurations with the segregated solver.

![Figure 2: Relative errors against the radial mesh spacing with the coupled
solver](./images/annularPlate-convergence-strong.png)

Figure 2: The same errors with the coupled solver.

---

### References

[1] [Timoshenko, S., & Woinowsky-Krieger, S., Theory of plates and shells.
1959.](https://www.cap-recifal.com/ccs_files/articles/cuveaqua1_denisio/Timoshenko_-_Theory_of_plates_and_shells.pdf)
