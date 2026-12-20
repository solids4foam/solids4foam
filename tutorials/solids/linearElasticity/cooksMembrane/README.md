---
sort: 3
---

# Linear Elastic Cook's Membrane: `cooksMembrane`

Prepared by Ivan Batistić

---

## Tutorial Aims

- Demonstrate how to perform a solid-only analysis in solids4foam.
- To demonstrate solver performance under both shear and bending conditions in
  combination with a skew numerical mesh.

```note
A finite-strain elastoplastic version of this tutorial is also available in
solids4foam at tutorials/elastoplasticity/cooksMembrane
```

## Case Overview

Cook's membrane is a well-known bending-dominated benchmark case. The tapered
panel (trapezoid) is fixed on one side and subjected to uniform shear traction
on the opposite side. The prescribed shear traction is 6.25 MPa. The vertices of
the trapezoid (in mm) are (0, 0), (48, 44), (48, 60), and (0, 44), as shown in
Figure 1. The Young's modulus is 70 MPa, and the Poisson's ratio is 1/3.
Gravitation effects are neglected, and there are no body forces. The problem is
solved as static, using one loading increment.

![Figure 1: Problem geometry](./images/cooksMembrane-geometry.png)

Figure 1: Problem geometry

---

## Expected Results

- Around the top-left corner, the elastic body is squeezed the most (positive
  hydrostatic compression).
- The body is most stretched near the bottom side (negative hydrostatic
  compression).
- There is no known analytical solution for this problem, but results from
  various codes and procedures are available in the literature [[1](https://cofea.readthedocs.io/en/latest/benchmarks/002-cook-membrane/results.html),
  [2](https://www.sciencedirect.com/science/article/abs/pii/S0045794999001340), [3](https://www.tandfonline.com/doi/abs/10.1080/10407782.2017.1372665?journalCode=unht20),
  [4](https://www.sciencedirect.com/science/article/abs/pii/S0045782506000387)].

Table 1 summarises predictions from various finite element codes for the
top-right corner vertical displacement
[[1](https://cofea.readthedocs.io/en/latest/benchmarks/002-cook-membrane/results
.html)].
For the mesh consisting of $$20 \times 20$$ cells, the `solids4foam` prediction
is 32.12 mm (using `foam-extend-4.1`). As the mesh is refined, the `solids4foam`
prediction converges to the values reported in Table 1.

**Table 1: Finite element predictions for the top-right corner vertical
displacement, reported at [CoFEA [1]](https://cofea.readthedocs.io/en/latest/benchmarks/002-cook-membrane/results.html)**

| Solver | Very Fine Quadratic Mesh (mm) | Very Fine Tetrahedral Mesh (mm) |
| :---: | :---: | :---: |
| Calculix | 32.27 | 32.27 |
| Code_Aster | 32.20 | 32.20 |
| Elmer | 32.28 | 32.27 |

In the `solids4foam` case, the vertical displacement at the top right corner is
extracted using the `solidPointDisplacement` function object placed in the
`controlDict`:

```c++
functions
{
    pointDisp
    {
        type    solidPointDisplacement;
        point   (0.048 0.060 0);
    }
}

```

The `solidPointDisplacement` function finds the mesh vertex nearest to the
specified `point` and writes the displacement of this vertex to
`postProcessing/0/solidPointDisplacement_pointDisp.dat`.

---

## Running the Case

The tutorial case is located at
`solids4foam/tutorials/solids/linearElasticity/cooksMembrane`. The case can be
run using the included `Allrun` script. The `Allrun` script optionally takes an
argument which specifies the solution approach:

```bash
./Allrun             # Defaults to the segregated approach
./Allrun segregated  # Segregated second-order approach
./Allrun petscSnes   # PETSc SNES second-order approach [5]
./Allrun petscSnesPressure # mixed displacement-pressure, nearly incompressible
./Allrun highOrder   # PETSc SNES high-order approach [6]
```

The `Allrun` script starts by updating the files in the case to match the
selected approach; the following files are updated:
`constant/solidProperties`, `constant/mechanicalProperties` (the
`segregated` file unless the approach has its own), `system/fvSchemes`, and
`system/fvSolution`.
Subsequently, the mesh is created with `blockMesh`, followed by running the
solver `solids4Foam`.

### Nearly incompressible mixed approach

`./Allrun petscSnesPressure` solves the nearly incompressible membrane
(`mechanicalProperties.petscSnesPressure`: ν = 0.4999, E = 250 MPa, with the
same traction) with the mixed displacement-pressure formulation
(`solvePressure yes`), the setting it is designed for, where a
displacement-only formulation locks. With these values the top-right
vertical displacement converges to the 7.73 mm of Bijelonja et al. [4]. The
case uses one representative stabilisation configuration: momentum
`diffStencilLaplacian` (scale factor 0.1), and pressure
`generalisedEvenOrderLaplacian` with m = `laplacianPower` = 2 (counted from
zero), scale factor 0.01953125 and Jacobian scale factor 1. The scale factor
is 10/512: on a uniform mesh of spacing h the response of this operator to
the mode that alternates from cell to cell in both directions is
512 = (4*2)^3 times `scaleFactor`/h^2. The PETSc
options are those of the published configuration: a Schur-complement field
split with BoomerAMG blocks and a relative linear tolerance of 1e-3. For this
material the linear iterations grow with refinement, to several hundred per
solve on the finer meshes; no failed linear solve is allowed.

These stabilisation factors are those tuned for an implicit stiffness of 2μ. The
solid model's `impK` is (4/3)μ, which multiplies the momentum stabilisation and
divides the pressure stabilisation, so
`constant/solidProperties.petscSnesPressure` holds the momentum factors
multiplied by 1.5 and the pressure factors by 2/3, which gives the same
stabilisation.

The default 20 x 20 mesh gives 7.53 mm, and the regression test checks it.
`verification/Allverify --approach petscSnesPressure` runs the 3 to 96 cells
per side sweep against the digitised series of Bijelonja et al. [4]
(`verification/reference/Bijelonja2006.csv`): the 96 x 96 mesh gives 7.722 mm,
0.1% from the reference, with a net order of 1.69.

## Verification study

The opt-in [`verification/`](verification/) directory contains a structured
mesh-convergence study. It checks the top-right vertical displacement against
the very-fine finite-element range in Table 1 and is not run by normal
regression testing. See its README for commands, acceptance criteria, and
runtime details.

---

## References

[1]
[CoFEA documentation](https://cofea.readthedocs.io/en/latest/benchmarks/002-cook-membrane/results.html)

[2]
[Kasper EP, Taylor RL. A mixed-enhanced strain method: Part I: Geometrically
linear problems. Computers & Structures. 2000 Apr 1;75(3):237-50.](https://www.sciencedirect.com/science/article/abs/pii/S0045794999001340)

[3]
[Bijelonja I, Demirdžić I, Muzaferija S. Mixed finite volume method for linear
thermoelasticity at all Poisson’s ratios. Numerical Heat Transfer, Part A:
Applications. 2017 Aug 3;72(3):215-35.](https://www.tandfonline.com/doi/abs/10.1080/10407782.2017.1372665?journalCode=unht20)

[4]
[Bijelonja I, Demirdžić I, Muzaferija S. A finite volume method for
incompressible linear elasticity. Computer methods in applied mechanics and
engineering. 2006 Sep 15;195(44-47):6378-90.](https://www.sciencedirect.com/science/article/abs/pii/S0045782506000387)

[5] [P. Cardiff, D. Armfield, Ž. Tuković, I. Batistić, A Jacobian-free
Newton-Krylov method for cell-centred finite volume solid mechanics.
_International Journal for Numerical Methods in Engineering_, 127, e70268,
2026, 10.1002/nme.70268.](https://doi.org/10.1002/nme.70268)

[6]
[IBatistić, Ivan, Pablo Castrillo, and Philip Cardiff. High-order cell-centred
finite-volume solid mechanics using a Jacobian-free Newton-Krylov method,
Journal of computational physics, (2026): 115056](https://doi.org/10.1016/j.jcp.2026.115056)
