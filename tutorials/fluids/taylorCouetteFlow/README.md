---
sort: 6
---

# Taylor-Couette flow: `taylorCouetteFlow`

Prepared by Amirhossein Taran

---

## Tutorial Aims

- Verifies the high-order (k-exact) residual of the `newtonIcoFluid` coupled
  Newton-Raphson fluid solver on a mesh with curved walls, against the exact
  steady flow between two rotating cylinders.
- Shows what the flat faces of a mesh wall cost. With the exact velocity on
  the wall faces the k = 3 residual stays fourth order, while with the
  velocity of the rotating wall the error is second order. Imposing the wall
  velocity at points on the cylinders instead keeps it fourth order.
- Checks that the k = 3 residual reproduces a rigid rotation to round-off on
  the curved mesh.

---

## Case Overview

![Taylor-Couette flow domain, mesh walls and exact solution](images/taylorCouetteFlowSchematic.png)

The fluid fills the gap between two concentric cylinders. The inner cylinder,
of radius $$R_1 = 0.5$$ m, rotates anticlockwise at $$\omega_1 = 1$$ rad/s,
and the outer cylinder, of radius $$R_2 = 1$$ m, is at rest. The kinematic
viscosity is $$\nu = 0.01$$ m$$^2$$/s, so the Reynolds number
$$\omega_1 R_1 (R_2 - R_1)/\nu$$ is 25. The flow is steady and circular, with
the circumferential velocity [^batchelor1967]

$$
u_\theta = A r + \frac{B}{r}, \qquad
A = \frac{\omega_2 R_2^2 - \omega_1 R_1^2}{R_2^2 - R_1^2}, \qquad
B = \frac{(\omega_1 - \omega_2) R_1^2 R_2^2}{R_2^2 - R_1^2}
$$

so $$A = -1/3$$ and $$B = 1/3$$ here. The viscous term of this velocity is
zero, so the velocity and pressure do not depend on $$\nu$$. The pressure
balances the centripetal acceleration, $$dp/dr = u_\theta^2/r$$, which gives

$$
p = \frac{A^2 r^2}{2} + 2 A B \ln r - \frac{B^2}{2 r^2} + C.
$$

The domain is closed, so the pressure is set to zero in the cell containing
`pRefPoint`, and it is compared with the exact one up to a constant.

The mesh is an O-grid of four blocks, with 8 cells across the gap and 20 in
each quarter, 640 cells in all. The cell edges are straight, so each wall is
a polygon with its vertices on the cylinder. A wall face of length $$h$$ lies
up to $$h^2/(8R)$$ inside its cylinder, about $$4 \times 10^{-4}$$ m on the
inner cylinder of this mesh. The figure shows the walls of a coarser mesh,
with 20 faces on each cylinder, as solid lines, and the cylinders dashed.
The arrows show the exact velocity along a radius.

| Patch | `U` | `p` |
| --- | --- | --- |
| `inner` | `taylorCouetteVelocity` | `fixedGradientCorrected`, $$-0.5$$ |
| `outer` | `taylorCouetteVelocity` | `fixedGradientCorrected`, $$0$$ |
| `frontAndBack` | `empty` | `empty` |

The `taylorCouetteVelocity` condition, built from the tutorial's `src`
directory, reads the radii and angular velocities from
`constant/taylorCouetteProperties`. It gives the velocity at the face centres
and at the face quadrature points of the high-order residual, and its
`boundaryData` entry selects which velocity:

- `exact` (the default): the exact solution at the points. The points lie
  inside the cylinders, but the exact solution is defined there too, so the
  flat faces carry no geometric error. This tests the residual alone.
- `wall`: the velocity of the nearer cylinder wall, $$\omega r$$, as a wall
  condition gives it. On a flat face this differs from the exact velocity by
  $$O(h^2)$$, the distance between the face and the cylinder.
- `curvedWall`: as `wall` at the face points, and in addition the velocity of
  the cylinder wall, $$\omega R$$, at the point of the cylinder on the radius
  through each face quadrature point. The k-exact residual imposes this
  velocity there, in the reconstruction it uses for the velocity gradient at
  the wall faces.

All three give the velocity of a circular motion at points on the flat
faces. Its component normal to a face is odd about the face centre, so the
net mass flux through each face is zero, but the faces are not impermeable
point by point. The `wall` and `curvedWall` studies therefore prescribe the
motion of the wall on the flat faces, not zero normal velocity on each of
them.

The pressure gradients are the exact $$dp/dr$$ on the cylinders, with the
normal pointing out of the domain. The high-order residual takes the
boundary pressure from the owner cell reconstruction and does not use them;
the second-order residual does.

The [`immersedTaylorCouette`](../immersedBoundary/immersedTaylorCouette/README.md)
tutorial solves the same flow with immersed boundaries on a Cartesian mesh.

---

## Running the Case

The case is run with the included `Allrun` script, which needs OpenFOAM.com
and PETSc built with hypre, for the BoomerAMG preconditioner of the pressure
block; otherwise it exits without running:

```bash
# Build the exact velocity boundary condition
(cd src && ./Allwmake) || exit 1

# Copy 0.orig to 0
restore0Dir

# Create the mesh
runApplication blockMesh

# Run the solver
runApplication solids4Foam
```

---

## Expected Results

Newton's method converges in three iterations from the fluid at rest:

```console
Time = 1

Evolving fluid model: newtonIcoFluid
Solving the fluid for U and p
Reading the PETSc options from "fvSolution" for Up
  0 SNES Function norm 9.901829774950e-03
    Linear solve converged due to CONVERGED_RTOL iterations 29
  1 SNES Function norm 1.159476281632e-03
    Linear solve converged due to CONVERGED_RTOL iterations 53
  2 SNES Function norm 1.816925244633e-09
    Linear solve converged due to CONVERGED_RTOL iterations 67
  3 SNES Function norm 1.848152208511e-15
  Nonlinear solve converged due to CONVERGED_FNORM_ABS iterations 3
```

On this mesh the L2 errors of the cell values against the exact cell averages
are $$2.1 \times 10^{-4}$$ in the velocity and $$2.0 \times 10^{-5}$$ in the
pressure (up to a constant). The second-order residual
(`highOrderResidual no`) gives $$1.3 \times 10^{-2}$$ and
$$6.9 \times 10^{-3}$$.

The figure shows the k = 3 solution on 2560 cells of the verification study.
The fluid circles anticlockwise with the inner cylinder, and its speed falls
from 0.5 m/s at the inner cylinder to zero at the outer one. The pressure
rises outwards, most steeply next to the inner cylinder, where the flow is
fastest and the streamlines curve most.

![Taylor-Couette velocity magnitude and direction, and pressure contours, k = 3 on 2560 cells](images/taylorCouetteFlowFields.png)

---

## Verification and Convergence Study

The opt-in `verification/Allverify` script runs four studies on meshes of
level $$L$$, with $$2^L$$ cells across the gap and $$5 \cdot 2^{L-1}$$ in each
quarter, so $$10 \cdot 4^L$$ cells. It compares the cell values with the
exact cell averages, which it integrates over each cell with Gauss
quadrature, and the pressure up to a constant. The L2 norms are weighted by
the cell areas.

The first study, `exactness`, rotates the outer cylinder with the inner one,
so the fluid rotates as a rigid body, with $$u_\theta = \omega r$$ and
$$p = \omega^2 r^2/2$$. The velocity is linear and the pressure quadratic, so
the k = 3 residual must reproduce them to round-off on any mesh, here one
with curved walls. For this flow the wall velocity equals the exact velocity
on the flat faces too. The L2 errors are:

| Cells | U | p |
| --- | --- | --- |
| 40 | 1.8e-12 | 6.2e-13 |
| 160 | 8.7e-13 | 1.1e-13 |
| 640 | 1.1e-13 | 4.2e-14 |

The second study, `order`, solves the Taylor-Couette flow with the exact wall
data. The third, `wall`, gives the rotating wall data on the flat faces, and
the fourth, `curvedWall`, gives them on the cylinders. The L2 errors of the
`order` study are:

| Cells | 2nd-order U | 2nd-order p | k = 3 U | k = 3 p |
| --- | --- | --- | --- | --- |
| 160 | 5.7e-2 | 3.0e-2 | 3.8e-3 | 1.9e-4 |
| 640 | 1.3e-2 | 6.9e-3 | 2.1e-4 | 2.0e-5 |
| 2560 | 2.3e-3 | 1.3e-3 | 1.1e-5 | 1.3e-6 |
| 10240 | 3.7e-4 | 2.6e-4 | 6.7e-7 | 7.6e-8 |
| 40960 | 5.6e-5 | 5.8e-5 | 4.2e-8 | 4.3e-9 |
| Order, two finest | 2.73 | 2.17 | 3.98 | 4.14 |

and the k = 3 L2 errors of the `wall` and `curvedWall` studies are:

| Cells | `wall` U | `wall` p | `curvedWall` U | `curvedWall` p |
| --- | --- | --- | --- | --- |
| 160 | 4.4e-3 | 1.4e-4 | 3.8e-3 | 1.7e-4 |
| 640 | 4.5e-4 | 3.1e-5 | 2.1e-4 | 1.9e-5 |
| 2560 | 1.1e-4 | 1.0e-5 | 1.1e-5 | 1.3e-6 |
| 10240 | 2.9e-5 | 2.8e-6 | 6.7e-7 | 7.6e-8 |
| 40960 | 7.2e-6 | 7.0e-7 | 4.3e-8 | 4.3e-9 |
| Order, two finest | 1.98 | 1.98 | 3.98 | 4.14 |

![Taylor-Couette flow mesh convergence of the second-order and k = 3 residuals, with exact wall data and with rotating wall data on the flat faces and on the cylinders](images/taylorCouetteFlowConvergence.png)

With the exact wall data the k = 3 residual converges at fourth order in the
velocity and in the pressure, on a mesh with trapezoidal cells and polygonal
walls. The pressure is in general one order below the velocity, as recorded
in [issue #868](https://github.com/solids4foam/solids4foam/issues/868), but
this mesh is smooth, so the leading gradient errors from the two sides of a
face still cancel. The largest pressure error is in the cells next to the
inner cylinder, where the exact pressure has a normal gradient. Its order
rises more slowly, from 2.7 to 3.7 over the meshes of the table. An error of
order q in one cell layer adds an error of order q + 1/2 to the L2 norm, so
the L2 order stays at four. The second-order residual converges
at second order. The rotating wall data change its velocity errors by at
most 13% and its pressure errors by less than 1%.

With the rotating wall data the k = 3 errors converge at second order. The
flat faces lie $$O(h^2)$$ inside the cylinders, so the wall velocity differs
from the exact velocity at the face points by $$O(h^2)$$, and this error
spreads across the whole gap. On the finest mesh the k = 3 velocity error is
then 170 times that with the exact wall data, though still 9 times below the
second-order one. A high-order solution next to a curved wall needs boundary
data that accounts for the curvature.

The `curvedWall` study gives it, by imposing the wall velocity at points on
the true wall in the reconstructions next to it [^ollivier2002]. The k-exact
residual reconstructs the velocity gradient at each wall face quadrature
point from the cell averages around the face and the wall velocity. With
`curvedWall` the wall velocity enters this reconstruction at the points of
the cylinders, where it is exact, instead of at the face points. The k = 3
residual then converges at fourth order again, and from 2560 cells on its
errors are within 1% of those with the exact wall data. The velocity in the
convective and mass fluxes at the face points is still $$\omega r$$. Here
that does not limit the order, because the wall velocity is tangential to the
cylinders and its error normal to a flat face is odd about the face centre.
On other curved walls these fluxes will need the velocity from the
reconstruction too.

The default levels run the four studies, with the first four rows of the
tables, in about two and a half minutes. The 40960-cell rows and their
orders need the 10240-cell mesh too
(`--studies order wall curvedWall --configs secondOrder k3 --levels 5 6`).
Each 40960-cell k = 3 run takes about 5 minutes, with at most 600 GMRES
iterations per linear solve.

An observed order passes when it is at most 0.2 below the expected one, so
the k = 3 orders with the exact wall data and with `curvedWall` must reach
3.8 and the second-order ones 1.8.

Run some of the studies with `--studies exactness order wall curvedWall`,
other residuals with `--configs secondOrder k2 k3` and other meshes with
`--levels`. The errors are written to
`verification/postProcessing/taylor_couette_errors.csv`.

The case's `regressionTest.sh` runs the tutorial and checks that Newton's
method converges, that the `exactness` study passes, and that the k = 3
errors of the `order` and `curvedWall` studies on 160 and 640 cells match
reference values to within 1%. It takes about 20 seconds, and it skips the
last three checks when `python3` is not available.

---

## References

[^batchelor1967]: Batchelor, G. K. (1967). An Introduction to Fluid
 Dynamics, Cambridge University Press

[^ollivier2002]: [Ollivier-Gooch, C., Van Altena, M. (2002). A high-order
 accurate unstructured mesh finite-volume scheme for the advection-diffusion
 equation, Journal of Computational Physics 181(2), 729–752](https://doi.org/10.1006/jcph.2002.7159)
