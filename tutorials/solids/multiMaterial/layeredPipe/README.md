---
sort: 1
---

# Internally pressurised bi-material thick-walled cylinder: `layeredPipe`

---

Prepared by Željko Tukovic, Philip Cardiff and Ivan Batistić

---

## Tutorial Aims

- Demonstrate the solution of a multi-material solid mechanics problem;
- Compare the accuracy of a solid model against the available analytical
  solution.

---

## Case Overview

In this case, an internally pressurised bi-material thick-walled cylinder is
analysed (Figure 1). The problem is considered _plane stress_, with a quarter of
the domain modelled because of symmetry. The case is simulated as a steady state
using one loading step. The outside surface is modelled as stress-free, and the
left and bottom boundaries are symmetry planes. The inner bore surface has a
prescribed constant pressure $$p_i=1\times 10^5$$ Pa. The inner material (region
1 in Figure 1) has a Poisson’s ratio of $$\nu_1=0.35$$ and a Young's modulus of
$$E_1 = 20$$ GPa, while the outer material (region 2 in Figure 1) has a
Poisson’s ratio of $$\nu_2=0.3$$ and a Young's modulus of $$E_2 = 200$$ GPa;
this results in an order of magnitude difference between the Young's modulii,
i.e., $$E_2/E_1=10$$. The number of cells is set to $$120$$ circumferentially
and $$50$$ radially.

![Figure 1: Problem geometry [1]](./images/layeredPipe-geometry.png)

Figure 1 - Problem geometry [1]

---

## Expected Results

Comparison between numerical and analytical solutions is performed in terms of
circumferential and radial stresses in the radial direction through the
cylinder, for which the analytical solutions are as follows [1]:

$$
\sigma_r =
\frac{r_1^2p_i-r_2^2p_{12}+(p_{12}-p_i)\left(\dfrac{r_1r_2}{r}\right)^2}{r_2^2-r
_1^2} \qquad \text{for } r_1 \leq r < r_2,
$$

$$
\sigma_r =
\frac{r_2^2p_{12}-p_{12}\left(\dfrac{r_2r_3}{r}\right)^2}{r_3^2-r_2^2} \qquad
\text{for } r_2 < r \leq r_3,
$$

$$
\sigma_{\theta} =
\frac{r_1^2p_i-r_2^2p_{12}-(p_{12}-p_i)\left(\dfrac{r_1r_2}{r}\right)^2}{r_2^2-r
_1^2} \qquad \text{for } r_1 \leq r < r_2,
$$

$$
\sigma_{\theta} =
\frac{r_2^2p_{12}+p_{12}\left(\dfrac{r_2r_3}{r}\right)^2}{r_3^2-r_2^2} \qquad
\text{for } r_2 < r \leq r_3,
$$

where the pressure at the interface, $$p_{12}$$ is given as follows:

$$
p_{12}=\dfrac{\dfrac{2r_1^2p_i}{E_1(r_2^2-r_1^2)}}{\dfrac{1}{E_2}\left(\dfrac{r_
3^2+r_2^2}{r_3^2-r_2^2}+\nu_2  \right) +
\dfrac{1}{E_1}\left(\dfrac{r_2^2+r_1^2}{r_2^2-r_1^2}-\nu_1  \right)}.
$$

Figures 2 and 3 show a comparison between the analytical and numerical solutions
of radial $$\sigma_r$$ and circumferential $$\sigma_{\theta}$$ stress
distributions. One can see that the numerical solution closely matches the
analytical one.

![Figure 2: Comparison of numerical (circles) and analytical (line) radial
stress distributions](./images/layeredPipe-sigmaR.png)

Figure 2: Comparison of numerical (circles) and analytical (line) radial stress
distributions

![Figure 3: Comparison of numerical (circles) and analytical (line)
circumferential stress distributions](./images/layeredPipe-sigmaTheta.png)

Figure 3: Comparison of numerical (circles) and analytical (line)
circumferential stress distributions

The plots above are created automatically within the `Allrun` script using
`sample` utility and `gnuplot`. The `transformStressToCylindrical` function
object in `system/controlDict` is used to transform the $$\sigma$$ stress tensor
from Cartesian coordinates to the cylindrical:

```c++
functions
{
    transformStressToCylindrical
    {
        type        transformStressToCylindrical;
        origin      (0 0 0);
        axis        (0 0 1);
    }
}
```

The cylindrical stresses (`sigma:Transformed`) are plotted along a
$$\theta=45^{\circ}$$ line using the `sample` utility:

```c++
fields( sigma:Transformed );

sets
(
    line
    {
        type       face;
        axis       distance;
        start      (0.0 0.0 0.0005);
        end        (0.07 0.07 0.0005);
    }
);
```

---

## Running the Case

The tutorial case is located at
`solids4foam/tutorials/solids/multiMaterial/layeredPipe`. The case can be run
using the included `Allrun` script, i.e. `> ./Allrun`. In this case, the
`Allrun` creates the mesh using `blockMesh` (`> blockMesh`) followed by calls to
the `setSet` and `setsToZones` utilities to create cell zones for inner and
outer cylinder materials. After that, the case is run with the `solids4Foam`
solver (`> solids4Foam`). As the last step, the `sample` utility is used to
extract data. Optionally, if `gnuplot` is installed, the radial and
circumferential stress distributions are plotted in the `sigmaR.png` and
`sigmaTheta.png` files.

The two materials share one mesh, and the gradient of the displacement is
taken with the material-aware `leastSquaresS4f` scheme, which keeps each cell's
stencil within its own material; any case with more than one material needs
it. `./Allrun parallel` runs the case in parallel: by default on two
processors whose boundary is the material interface
(`system/decomposeParDict.interface`, with `constant/cellDecomposition` written
from the `inner` cellSet), or with `./Allrun parallel simple` on two
processors whose boundary cuts across it (`system/decomposeParDict.simple`).

The case can also be run with the high-order face-quadrature discretisation,
by copying `constant/solidProperties.highOrder`,
`system/fvSchemes.highOrder` and `system/fvSolution.highOrder` over
`constant/solidProperties`, `system/fvSchemes` and `system/fvSolution`. A face
between the two materials is then evaluated from each side, each side
reconstructed only from cells of its own material and evaluated by its own
law, and the face traction is a weighted mean of the two sides' tractions
(`interfaceTractionWeighting`: `average`, the default, `harmonic`,
`stiffnessWeighted`, `stiffer` or `softer`). The two sides are held together by
the momentum stabilisation, which on these faces uses
`interfaceStabilisationScaleFactor` (default 1) in place of its own
`scaleFactor`: with a weaker penalty the Krylov solver can stall. The result
does not depend on the order in which the materials are listed. A material
interface may lie on a processor boundary, as with the `interface`
decomposition: each processor then evaluates its own side, and the two sides'
tractions are exchanged, giving the serial answer. A material interface on a
cyclic patch is not supported, nor is the `multiple` momentum stabilisation.

With `highOrderJacobian true` the Krylov solver is preconditioned with the
high-order Jacobian, which assembles each side of an interface face with its
own stencil and stiffness, weighted as the two sides' tractions are, and scales
the stabilisation of the interface faces as the residual does. On a processor
face each processor assembles its own side only, with its own material and
weight, so in parallel the Jacobian is approximate there; it is a
preconditioner, so the answer does not change.
`regressionTest.sh` runs it with the three schemes, in serial and with the
`interface` decomposition.

Whether it is worth using depends on how much of the run the Krylov solver
takes. Measured on this case with OpenFOAM.com v2606 (two ranks with block
Jacobi in parallel), the linear iterations of the whole solve are:

| Scheme | Jacobian | serial | `interface` | `simple` |
| --- | --- | --- | --- | --- |
| `movingLeastSquares` | compact | 22 | 46 | 248 |
| `movingLeastSquares` | high-order | 1 | 40 | 192 |
| `kExactLeastSquares` | compact | 20 | 90 | 260 |
| `kExactLeastSquares` | high-order | 1 | 45 | 160 |
| `pointLeastSquares` | compact | 20 | 90 | 256 |
| `pointLeastSquares` | high-order | 1 | 45 | 248 |

In serial the high-order Jacobian leaves one iteration, as the problem is
linear; in parallel it removes up to a half of them, and almost none with
`pointLeastSquares` on the `simple` decomposition, as block Jacobi drops the
coupling between the ranks and a processor face is assembled from one side
only. Assembling it costs more than the compact Jacobian, and on this small
case, with one load step, the run took longer with it in every
configuration, by about 1.1 to 1.7 times in serial and 1.3 to 2 times in
parallel. It pays off in serial when the compact Jacobian needs many
iterations, as it does more and more as the stiffness contrast grows. In
parallel the compact Jacobian is the better default.

The parallel counts above are with `./Allrun parallel blockJacobi`. By default
`./Allrun parallel` uses hypre BoomerAMG with the high-order variant (see
below), and it suits the compact Jacobian much better: on two ranks the compact
Jacobian then takes 65 to 70 iterations with every scheme and either
decomposition, and the high-order Jacobian between 26 and several hundred.

The high-order variant uses `kExactLeastSquares`, and `pointLeastSquares` works
equally well with more than one material. `movingLeastSquares` also runs, but
can converge more slowly at a material interface: on a manufactured solution
on a hex mesh with a planar interface, at polynomial order 3 with 65 extra
stencil cells (`faceStencilExtraCells`), its displacement error falls at about
order 2.5 where the other two keep order 4. The cause is that the one-sided
fit at an interface face is rank-deficient: its stencil, which keeps to one
material, has three cell layers there, and a cubic needs four. With 68 or more
extra cells on that mesh the order returns to 4 (with 80, order 4.0 and an
error within 7 % of the one-material error). These figures are for that mesh
and polynomial order; with `movingLeastSquares` at an interface, check that
the extra cells give the one-sided stencils enough layers for the polynomial
order, or use `kExactLeastSquares` or `pointLeastSquares`.
This tutorial cannot show the difference, as on its mesh every scheme's error
is set by the second-order faceted representation of the circular interface.

In serial, the high-order variant preconditions its Krylov solver with an LU
factorisation of the compact Jacobian (`pc_type bjacobi` with `sub_pc_type lu`,
which on one processor is a full LU). In parallel, block Jacobi factorises only
each processor's block, so it weakens as processors are added, and the Krylov
iterations grow from about 20 to over a thousand. Where PETSc is built with
hypre, `./Allrun parallel` therefore preconditions the high-order variant with
hypre BoomerAMG: it copies `system/fvSolution.highOrderParallel` over
`system/fvSolution` for the run, and copies `system/fvSolution.highOrder` back
afterwards. It does so only when `system/fvSolution` is the unedited
`system/fvSolution.highOrder`. Where PETSc has no hypre, the `Allrun` says so
and keeps block Jacobi; `./Allrun parallel blockJacobi` keeps it by choice.

The table gives the wall times of the high-order variant (`kExactLeastSquares`,
one loading step) on meshes refined from this case, on an Apple M1 Ultra Mac
Studio (20 cores, 64 GB, macOS) with OpenFOAM v2512, PETSc 3.22 and hypre 2.31.
The parallel runs use four processors and the `scotch` decomposition.

| Cells | Processors | Block Jacobi with LU | BoomerAMG |
| --- | --- | --- | --- |
| 24 000 | 1 | 3.3 s (19 iterations) | 5.6 s (70 iterations) |
| 96 000 | 1 | 10.2 s (19 iterations) | 19.7 s (70 iterations) |
| 96 000 | 4 | 80.8 s (1543 iterations) | 7.6 s (67 iterations) |

So in serial use LU, and in parallel use BoomerAMG. `movingLeastSquares`
gives the same picture (on 96 000 cells, 13.2 s against 20.0 s in serial, and
64.2 s against 7.7 s on four processors), and the displacements of the two
preconditioners agree to within 1e-6 of the largest displacement.

```note
For multi-material cases, solids4foam expects to find a cellZone for each
material defined in constant/mechanicalProperties, where the cellZone name is
assumed to be the same as the material name in constant/mechanicalProperties.
```

---

### References

[1]
[Ž. Tuković, A. Ivanković, and A. Karač, “Finite-volume stress analysis in
multi-material linear elastic body,” International Journal for Numerical
Methods in Engineering, vol. 93, no. 4, pp. 400–419,
2013.](https://repozitorij.fsb.hr/4072/1/Finite_Tukovic.pdf)
