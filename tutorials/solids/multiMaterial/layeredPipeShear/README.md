---
sort: 3
---

# Bi-material thick-walled cylinder under tangential traction: `layeredPipeShear`

---

Prepared by Ivan Batistić and Željko Tuković

---

## Tutorial Aims

- Demonstrate the solution of a multi-material solid mechanics problem in
  which the load is carried by shear across the material interface;
- Show how a traction that is tangential to a curved surface can be
  prescribed;
- Compare the accuracy of a solid model against the available analytical
  solution.

---

## Case Overview

This case analyses the bi-material thick-walled cylinder of the `layeredPipe`
tutorial under a different load [1] (Figure 1): the inner bore surface is
fixed, and a tangential traction $$\tau = 4$$ MPa is applied along the outer
surface. The radii of the bore, the material interface and the outer surface
are $$r_1 = 50$$ mm, $$r_2 = 70$$ mm and $$r_3 = 100$$ mm. As the load is not
symmetric about a plane through the axis, the whole cylinder is modelled. The
problem is considered _plane strain_ and is simulated as a steady state using
one loading step. Gravity is neglected.

The inner material (region 1 in Figure 1) has a Young's modulus of
$$E_1 = 20$$ GPa and a Poisson's ratio of $$\nu_1 = 0.35$$, and the outer
material (region 2 in Figure 1) has a Poisson's ratio of $$\nu_2 = 0.3$$. The
Young's modulus of the outer material is $$E_2 = 10 E_1$$ by default, and the
other ratios analysed in [1], $$E_2/E_1 = 0.2$$, $$1$$, $$2$$ and $$5$$, can
be selected. The traction and $$E_1$$ are not given in [1]; the values used
here reproduce the displacements of its Figure 8.

![Figure 1: Problem geometry](./images/layeredPipeShear-geometry.png)

Figure 1: Problem geometry

The mesh follows [1], with $$480$$ cells in the circumferential direction and
$$50$$ cells in the radial direction, $$20$$ in the inner and $$30$$ in the
outer material, which results in $$24\,000$$ cells.

---

## Running the Case

The case can be run using the included `Allrun` script, i.e. `> ./Allrun`,
which runs the cylinder with $$E_2/E_1 = 10$$. The other ratios are selected
by passing $$E_2/E_1$$ to the script:

```bash
./Allrun 0.2
./Allrun 1
./Allrun 2
./Allrun 5
./Allrun 10
```

By default, the case is solved with the implicit segregated solution
algorithm. If solids4foam is built with PETSc, the Jacobian-free Newton-Krylov
algorithm of PETSc SNES can be selected instead by adding `petscSnes` to the
arguments, in any order. The case runs on one processor unless `parallel` is
added to the arguments:

```bash
./Allrun petscSnes
./Allrun parallel
./Allrun 0.2 petscSnes parallel
```

In parallel, the case is decomposed (`> decomposePar`) over the two processors
of `system/decomposeParDict`, whose boundary cuts across the material
interface, and the fields are reconstructed (`> reconstructPar`) for the
sampling. Run `> ./Allclean` before selecting another ratio, solution
algorithm or run mode.

The `Allrun` script first creates `constant/mechanicalProperties` from
`constant/mechanicalProperties.template`, where it sets the Young's modulus of
the outer material, and `constant/solidProperties` and `system/fvSolution`
from their `.segregated` or `.petscSnes` copies. It then creates the mesh
using `blockMesh` (`> blockMesh`), where each block in `system/blockMeshDict`
is given the name of its material:

```c++
hex (0 1 4 3 12 13 16 15) inner (20 120 1) simpleGrading (1 1 1)
hex (1 2 5 4 13 14 17 16) outer (30 120 1) simpleGrading (1 1 1)
```

so that `blockMesh` creates a cellZone for each material.

```note
For multi-material cases, solids4foam expects to find a cellZone for each
material defined in constant/mechanicalProperties, where the cellZone name is
assumed to be the same as the material name in constant/mechanicalProperties.
```

The `solidTraction` boundary condition takes the traction as a vector in the
global coordinate system, so a traction that follows a curved surface needs a
vector for each face. These are written by the `writeTangentialTraction`
utility, which the script compiles from the `src` directory of the case
(`> cd src && ./Allwmake`) and runs once the mesh is created
(`> writeTangentialTraction`). Its inputs are given in
`system/tangentialTractionDict`:

```c++
patch           outer;
traction        4e+6;
origin          (0 0 0);
axis            (0 0 1);
```

For each face of the patch, the utility writes a vector of this magnitude in
the circumferential direction about the axis, at the centre of the face, to
`constant/outerTraction`, which `0/D` includes:

```c++
outer
{
    type            solidTraction;
    #include        "../constant/outerTraction"
    pressure        uniform 0;
    value           uniform (0 0 0);
}
```

The case is then run with the `solids4Foam` solver (`> solids4Foam`), where
the `transformStressToCylindrical` function object in `system/controlDict`
writes the stress in cylindrical components. As the last step, the `sample`
utility is used to extract the stress and the displacement along a radius.
Optionally, if `gnuplot` is installed, the shear stress and the
circumferential displacement are plotted in the `sigmaRTheta.png` and
`uTheta.png` files. On one processor, the solver takes about 12 s with the
segregated algorithm and less than 1 s with PETSc SNES; the two give the same
distributions.

As in the `layeredPipe` tutorial, the two materials share one mesh, and the
gradient of the displacement is taken with the material-aware
`leastSquaresS4f` scheme, which keeps each cell's stencil within its own
material.

---

## Expected Results

The analytical solution follows from the analysis of Nie and Batra [2]. The
radial and circumferential stresses are zero, and the shear stress does not
depend on the materials [1]:

$$
\sigma_{r\theta}(r) = \tau \frac{r_3^2}{r^2}.
$$

The radial displacement is zero, and the circumferential displacement is [1]

$$
u_\theta(r) =
\begin{cases}
\dfrac{\tau r_3^2}{2 \mu_1}
\left( \dfrac{r}{r_1^2} - \dfrac{1}{r} \right),
& r_1 \le r < r_2, \\[2ex]
\dfrac{\tau r_3^2}{2}
\left[ \left( \dfrac{1}{\mu_1 r_1^2} - \dfrac{1}{\mu_1 r_2^2}
+ \dfrac{1}{\mu_2 r_2^2} \right) r - \dfrac{1}{\mu_2 r} \right],
& r_2 \le r \le r_3,
\end{cases}
$$

where $$\mu_1$$ and $$\mu_2$$ are the shear moduli of the two materials.

Figure 2 compares the shear stress along a radius with the analytical
solution. Inside the cylinder the two differ by at most $$0.55\%$$, in the
cells next to the bore, and the radial and circumferential stresses stay below
$$10^{-8} \tau$$.

![Figure 2: Shear stress along a radius](./images/layeredPipeShear-sigmaRTheta.png)

Figure 2: Shear stress along a radius

Figure 3 shows the circumferential displacement for $$E_2/E_1 = 10$$. Its
slope changes at the material interface, where the shear strain is
discontinuous. The sampled value at the interface is a face value, close to
the mean of the two cells next to it, so it lies slightly off the corner of
the analytical curve there, by about 1% on the regression test mesh; this
comes from the sampling, not from the solution in the cells. The predicted
displacement of the outer surface is given in Table 1 for the five ratios.

![Figure 3: Circumferential displacement along a radius for E2/E1 = 10](./images/layeredPipeShear-uTheta.png)

Figure 3: Circumferential displacement along a radius for $$E_2/E_1 = 10$$

Table 1: Circumferential displacement of the outer surface

| $$E_2/E_1$$ | Analytical, μm | solids4foam, μm | Difference |
| --- | --- | --- | --- |
| 0.2 | 188.20 | 188.17 | -0.02% |
| 1 | 79.96 | 79.96 | 0.01% |
| 2 | 66.43 | 66.44 | 0.02% |
| 5 | 58.31 | 58.32 | 0.02% |
| 10 | 55.60 | 55.62 | 0.03% |

---

## References

[1]
[Ž. Tuković, A. Ivanković, and A. Karač, “Finite-volume stress analysis in
multi-material linear elastic body,” International Journal for Numerical
Methods in Engineering, vol. 93, no. 4, pp. 400–419,
2013.](https://repozitorij.fsb.hr/4072/1/Finite_Tukovic.pdf)

[2]
G. Nie and R. C. Batra, “Material tailoring and analysis of functionally
graded isotropic and incompressible linear elastic cylinders,” Composite
Structures, vol. 92, pp. 265–274, 2010.
