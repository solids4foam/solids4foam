---
sort: 5
---

# Kovasznay flow: `kovasznayFlow`

Prepared by Amirhossein Taran

---

## Tutorial Aims

- Verifies the high-order (k-exact) residual of the `newtonIcoFluid` coupled
  Newton-Raphson fluid solver with convection, on a steady Navier-Stokes flow
  with inflow and outflow boundaries.
- Checks that the k = 3 residual reproduces a polynomial flow, the plane
  stagnation-point flow, to round-off.

---

## Case Overview

The Kovasznay flow [^kovasznay1948] is an exact steady solution of the
incompressible Navier-Stokes equations, resembling the laminar wake behind a
row of cylinders. A uniform stream moves in the $$x$$ direction, carrying a
disturbance that is periodic in $$y$$, with a period of 1 m, and decays
downstream.

![Kovasznay flow domain, patches, boundary conditions and the exact velocity profiles on left and right](images/kovasznayFlowSchematic.png)

The arrows on `left` and `right` show the exact $$u$$, 0.12 m long per m/s.
Blue arrows ($$u > 0$$) point into the domain on `left` and out of it on
`right`. Red arrows ($$u < 0$$) show the backflow out of the domain through
`left`. On all four boundaries the velocity is the exact value
(`kovasznayFlowVelocity`) and the pressure has the exact normal gradient
(`fixedGradientCorrected`).

The domain, shown above, is the rectangle $$-0.5 \le x \le 1$$ m,
$$-0.5 \le y \le 1.5$$ m, two periods high, meshed with $$24 \times 32$$
square cells ($$h = 1/16$$ m). The exact solution is

$$
u = 1 - e^{\lambda x} \cos(2 \pi y), \qquad
v = \frac{\lambda}{2 \pi} e^{\lambda x} \sin(2 \pi y), \qquad
p = \frac{1}{2}\left(1 - e^{2 \lambda x}\right),
$$

$$
\lambda = \frac{Re}{2} - \sqrt{\frac{Re^2}{4} + 4 \pi^2},
$$

with $$Re = 1/\nu$$ for unit velocity and length scales. The case uses
$$Re = 40$$ ($$\nu = 0.025$$ m$$^2$$/s), so $$\lambda \approx -0.9637$$, and
the disturbance decays as $$e^{\lambda x}$$ from `left` to `right`. On each
boundary:

- `left` ($$x = -0.5$$ m): the flow enters, except near $$y = 0$$ and
  $$y = 1$$ ($$|y| < 0.144$$ and $$|y - 1| < 0.144$$), where the disturbance
  reverses it and it leaves the domain. $$u$$ ranges from $$-0.62$$ to
  $$2.62$$ m/s.
- `right` ($$x = 1$$ m): the flow leaves the domain, with $$u$$ from $$0.62$$
  to $$1.38$$ m/s.
- `bottom` and `top` ($$y = -0.5$$ and $$1.5$$ m): $$v = 0$$, so no flow
  crosses them, and the flow is tangential to them.

The pressure depends on $$x$$ only. Its normal gradient is zero on `bottom`
and `top`, and non-zero on `left` and `right`.

| Boundary | Velocity | Pressure |
| --- | --- | --- |
| `left`, `right`, `bottom`, `top` | exact value | exact normal gradient |

The exact velocity is set by the `kovasznayFlowVelocity` condition, built in
the case's `src`, which also gives the exact velocity at the face quadrature
points of the high-order residual. The exact normal pressure gradient is
uniform on each patch, so it is a uniform `fixedGradientCorrected` value. The
high-order residual takes the boundary pressure from the reconstruction in
the boundary cell and does not use these gradients. The second-order residual
does.

In the decaying Taylor-Green vortex the convection term
$$(\mathbf{u} \cdot \nabla)\mathbf{u}$$ is a gradient, which the pressure
balances, so it tests the convective flux only weakly. Here the convection is
not a gradient: its rotational part balances the viscous term.

`constant/fluidProperties` selects the high-order residual
(`highOrderCoeffs`) with cubic reconstructions (`polynomialOrder 3`),
convection (`convection yes`) and the `alpha` pressure stabilisation. The
high-order convective flux is central, selected with `div(phi,U) Gauss linear`
in `system/fvSchemes`. The verification's second-order runs use
`Gauss linearUpwind grad(U)` instead. The pressure is set to zero in the cell
at `pRefPoint`.

The steady problem is solved in one step of the `steadyState` time scheme,
starting from $$\mathbf{u} = (1, 0, 0)$$ and $$p = 0$$. In `system/fvSolution`
PETSc's Newton method applies the high-order Jacobian matrix-free
(`snes_mf_operator`), and LGMRES is preconditioned by the assembled
second-order Jacobian, with a Schur `fieldsplit`, ILU(0) on the velocity
block and BoomerAMG (hypre) on the pressure block. `mat_mffd_err 1e-6` sets a
larger differencing parameter for the matrix-free product than the default,
with which rounding stops the linear residual above `ksp_rtol` on fine meshes
and GMRES stalls at its iteration limit.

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

Newton's method converges in four iterations from the uniform initial
fields:

```console
Time = 1

Evolving fluid model: newtonIcoFluid
Solving the fluid for U and p
Reading the PETSc options from "fvSolution" for Up
  0 SNES Function norm 1.991524673611e-01
    Linear solve converged due to CONVERGED_RTOL iterations 52
  1 SNES Function norm 5.359664539451e-02
    Linear solve converged due to CONVERGED_RTOL iterations 56
  2 SNES Function norm 2.126741673988e-04
    Linear solve converged due to CONVERGED_RTOL iterations 59
  3 SNES Function norm 5.456597487247e-08
    Linear solve converged due to CONVERGED_RTOL iterations 60
  4 SNES Function norm 5.398583303005e-14
  Nonlinear solve converged due to CONVERGED_FNORM_ABS iterations 4
```

On this mesh the L2 errors of the cell values against the exact cell averages
are $$7.2 \times 10^{-4}$$ in the velocity and $$3.8 \times 10^{-4}$$ in the
pressure (up to a constant). The second-order residual
(`highOrderResidual no`) gives $$1.3 \times 10^{-2}$$ and
$$8.8 \times 10^{-3}$$.

The figure shows the k = 3 velocity on the 96 $$\times$$ 128 mesh of the
verification study. Next to `left` the flow reverses around $$y = 0$$ and
$$y = 1$$, and downstream it recovers towards $$u = 1$$.

![Kovasznay flow velocity magnitude and streamlines, k = 3 on 96 x 128 cells](images/kovasznayFlowVelocity.png)

---

## Verification and Convergence Study

The opt-in `verification/Allverify` script runs two studies on uniform meshes
of $$3 \cdot 2^L \times 4 \cdot 2^L$$ cells for level $$L$$. It compares the
cell values with the exact cell averages, and the pressure up to a constant.

The first study, `exactness`, solves the plane stagnation-point flow
$$u = x$$, $$v = -y$$, $$p = -(x^2 + y^2)/2$$ on the same domain, selected
with `solution stagnationPoint` in the velocity condition. The velocity is
linear and the pressure quadratic, so the k = 3 residual must reproduce them
to round-off on any mesh. This checks the face integration of the
convective flux and the boundary data. The L2 errors are:

| Cells | U | p |
| --- | --- | --- |
| 6 $$\times$$ 8 | 5.5e-14 | 2.2e-14 |
| 12 $$\times$$ 16 | 1.8e-12 | 1.4e-12 |
| 24 $$\times$$ 32 | 9.5e-13 | 5.5e-13 |

Started from the exact cell averages, k = 2 reproduces the flow too. From
the uniform initial fields, Newton's method does not converge for k = 2 on
the two coarsest meshes, or for the second-order residual on the coarsest, so
the study runs k = 3 only.

The second study, `order`, solves the Kovasznay flow with the second-order
and k = 3 residuals. The L2 errors are:

| Cells | Second-order U | Second-order p | k = 3 U | k = 3 p |
| --- | --- | --- | --- | --- |
| 12 $$\times$$ 16 | 5.6e-2 | 3.1e-2 | 7.6e-3 | 3.7e-3 |
| 24 $$\times$$ 32 | 1.3e-2 | 8.8e-3 | 7.2e-4 | 3.8e-4 |
| 48 $$\times$$ 64 | 2.7e-3 | 1.7e-3 | 5.8e-5 | 4.0e-5 |
| 96 $$\times$$ 128 | 6.4e-4 | 3.4e-4 | 4.1e-6 | 3.2e-6 |
| 192 $$\times$$ 256 | | | 2.6e-7 | 2.5e-7 |
| Order, two finest | 2.07 | 2.30 | 3.96 | 3.68 |

![Kovasznay flow mesh convergence of the second-order and k = 3 residuals](images/kovasznayFlowConvergence.png)

The second-order residual converges at second order. With k = 3 the velocity
reaches fourth order. Its order is still rising on the default meshes, 3.83
between the two finest, so the study expects at least 3.5 for it, which
leaves room for other compilers and PETSc versions.

The k = 3 pressure is in general third order, one order below the velocity.
It balances the viscous flux, and the velocity gradient at the faces is third
order. On a uniform mesh the leading gradient errors from the two sides of a
face cancel where the stencils are symmetric, and the pressure is then
fourth order. This holds in the interior, and next to `bottom` and `top`,
about which the exact solution is mirror-symmetric. Next to `left` and
`right`, where the exact pressure has a normal gradient, the stencils are
one-sided, and the pressure error is third order in the three cell layers
next to these boundaries. The L2 order of the whole pressure field therefore
tends to 3.5, and the study expects at least 3.5 for it. On randomly
perturbed meshes of the decayingTaylorGreenVortex problem the k = 3 pressure
is third order everywhere, as recorded in
[issue #868](https://github.com/solids4foam/solids4foam/issues/868). A
fourth-order pressure in general needs a velocity reconstruction one order
higher than the pressure reconstruction.

The default levels give the first four rows in about two minutes. The
192 $$\times$$ 256 row and its order need the 96 $$\times$$ 128 mesh too
(`--studies order --configs k3 --levels 5 6`). The 192 $$\times$$ 256 run
takes 12 minutes, with at most 494 GMRES iterations per linear solve. With
the default differencing parameter one of its linear solves stops at a limit
of 3000 iterations, and the run takes 49 minutes, for the same errors.

An observed order passes when it is at most 0.2 below the expected one, so
the k = 3 orders must reach 3.3 and the second-order ones 1.8.

Run one study with `--studies exactness` or `--studies order`, other
residuals with `--configs secondOrder k2 k3` and other meshes with
`--levels`. The errors are written to
`verification/postProcessing/kovasznay_errors.csv`.

The case's `regressionTest.sh` runs the tutorial and checks that Newton's
method converges, that the `exactness` study passes, and that the k = 3
errors of the `order` study on 12 $$\times$$ 16 and 24 $$\times$$ 32 cells
match reference values to within 1%. It takes about 20 seconds, and it skips
the last two checks when `python3` is not available.

---

## References

[^kovasznay1948]: [Kovasznay, L. I. G. (1948). Laminar flow behind a
    two-dimensional grid, Mathematical Proceedings of the Cambridge Philosophical
    Society 44(1), 58–62](https://doi.org/10.1017/S0305004100023999)
