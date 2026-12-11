# decayingTaylorGreenVortex high-order verification

These opt-in studies verify the high-order (k-exact) finite volume residual of
`newtonIcoFluid`. The reconstruction check tests the data the residual needs
without running the solver. The Stokes and Navier-Stokes studies run the
solver.

A k-exact scheme treats the cell values as cell averages and reconstructs a
polynomial of degree k in each cell. The cell average differs from the
cell-centre value by a term of second order in the cell size, so second-order
initial fields or error norms would hide any gain in accuracy. The boundary
data must also be exact at the face quadrature points, not only at the face
centres.

The studies are not run by `tutorials/Alltest` or
`tutorials/Alltest-regression`, except a coarse part of the steady Stokes and
Navier-Stokes studies (k = 3 on 20 and 40 cells per side), which
`regressionTest.sh` runs and compares with reference errors.

## Reconstruction check

### What is checked

`checkTaylorGreenVortexReconstruction` sets U and p to the exact cell averages
of the Taylor-Green solution, computed with a cell quadrature that is exact
for polynomials of degree 6. It reconstructs both fields with the
`kExactLeastSquares` scheme in `reconstructionCheckDict`, for
`polynomialOrder` 1, 2 and 3, and prints the L2 and maximum errors of

- the values and gradients at the cell centres,
- the values (from both sides) and gradients at the internal-face quadrature
  points,
- the values and gradients at the boundary-face quadrature points.

The velocity walls are in the U stencils, and the
`decayingTaylorGreenVortexVelocity` condition gives the exact velocity at their
quadrature points. The utility checks these values directly, through the same
call the high-order schemes use, and the driver requires their maximum error
to be below $$10^{-12}$$ on every mesh and for every k. The pressure walls
have a fixed gradient, so the pressure reconstruction is one-sided there.

The driver runs the utility on the uniform and graded meshes of the tutorial
(levels 2 to 6, from 100 to 25,600 cells) at $$t = 0$$, where the decay
factors of the exact solution are one. The decayed family runs the uniform
meshes again at $$t = 0.1$$ with $$\nu = 0.05$$ instead of 0.1, so that the
decay of the exact solution and of the wall velocity with $$\nu$$ is checked
too. The driver computes the observed order of each L2 error, with the cell
size taken as $$h \propto N^{-1/2}$$. On the two finest meshes, the orders
must be at least $$k + 1 - 0.2$$ for the values and $$k - 0.2$$ for the
gradients, at the cell centres and at the internal and boundary faces.

### Running the check

```bash
./Allverify
./Allverify --families uniform --levels 2 3 4
./Allclean
```

`Allverify` builds the utility and the boundary condition library, runs the
meshes in `work/`, with `reconstructionCheckDict` copied into their `system`,
and writes all errors to
`postProcessing/reconstruction_errors.csv`. It exits with 1 if a check fails.
The full study takes under a minute.

### Results

Observed orders of the L2 errors between the two finest meshes (6,400 and
25,600 cells), written as uniform / graded.

| k | Field | Cell value | Cell gradient | Face value | Face gradient |
| - | ----- | ---------- | ------------- | ---------- | ------------- |
| 1 | U | 2.00 / 2.00 | 1.51 / 1.59 | 2.31 / 2.10 | 1.52 / 1.55 |
| 1 | p | 2.00 / 2.00 | 1.50 / 1.62 | 2.08 / 2.03 | 1.51 / 1.60 |
| 2 | U | 3.53 / 3.67 | 1.99 / 1.98 | 2.99 / 2.99 | 2.00 / 1.98 |
| 2 | p | 4.35 / 3.92 | 2.01 / 1.98 | 3.02 / 2.98 | 2.01 / 1.98 |
| 3 | U | 3.98 / 3.98 | 3.50 / 3.67 | 4.04 / 4.00 | 3.07 / 2.99 |
| 3 | p | 4.22 / 3.99 | 3.52 / 3.58 | 4.27 / 4.03 | 3.28 / 3.02 |

Every measure reaches the k-exact order, and several exceed it. For k = 1 and
3, the cell-centre gradients converge at about k + 1/2, and for k = 1 so do
the face gradients. For k = 2, the cell-centre values converge at 3.5 to 4.4.
This is most likely because the stencils on these smooth meshes are nearly
symmetric, so part of the leading error cancels. For k = 2 and 3, the face
values and gradients are close to the plain k-exact orders.

At the boundary-face quadrature points the orders are

| k | Field | Boundary value | Boundary gradient |
| - | ----- | -------------- | ----------------- |
| 1 | U | 2.00 / 2.02 | 1.00 / 1.00 |
| 1 | p | 2.00 / 2.00 | 1.00 / 1.01 |
| 2 | U | 3.15 / 2.85 | 2.15 / 2.05 |
| 2 | p | 4.04 / 3.92 | 2.06 / 2.00 |
| 3 | U | 4.02 / 3.97 | 3.00 / 3.12 |
| 3 | p | 4.02 / 4.28 | 3.02 / 3.14 |

They reach the k-exact orders too, for the pressure as well, although its
reconstruction is one-sided there. The graded k = 2 velocity values are the
closest to the limit, at 2.85 against 2.8. The decayed family gives the same
orders as the uniform one, to two decimals, and its errors are smaller by the
decay factors of the exact solution, 0.906 for U and 0.821 for p.

### Stencil size

With `faceStencilExtraCells 15`, some stencils in the stretched cells near
the walls of the graded meshes are rank-deficient for `polynomialOrder 3`
(condition numbers near $$10^{16}$$ on `graded.4`), and the gradients in those
cells are wrong by many orders of magnitude while the cell values look
correct. The check uses 20 extra cells, which removes them on all levels. The
scheme does not warn about such stencils.

## Stokes studies

`./Allverify stokes` runs `newtonIcoFluid` with `convection no`, the `alpha`
pressure stabilisation and either the second-order residual or the high-order
residual (`highOrderCoeffs`, `kExactLeastSquares` with 20 extra stencil
cells), on the static uniform meshes. The fields start from exact cell
averages (`initialiseTaylorGreenVortex -cellAverage`), and the errors are those
of the cell averages. The body force, the wall velocity and the exact solution
take the viscosity from `constant/transportProperties`.

- **Steady forced Stokes (step 7).** The `taylorGreenVortexSource` fvOption
  (`fvOptions.steady`, built in the case's `src`) adds the body force
  $$\mathbf{f} = 2 \pi^2 \nu A(t) \mathbf{u}_0 + \nabla p_0$$, with
  $$A(t) = e^{-2 \pi^2 \nu t}$$ at the current time, as its exact cell
  averages. One step of the `steadyState` time scheme to $$t = 0.1$$ then
  has the exact solution $$\mathbf{u} = A(t) \mathbf{u}_0$$, the Taylor-Green
  velocity that the walls impose, and
  $$p = p_0 = \tfrac{1}{4} [\cos(2 \pi x) + \cos(2 \pi y)]$$. This
  pressure is not constant, so the study tests the pressure force, the mass
  flux and the stabilisation, and its normal
  gradient is zero on the walls, so the wall condition of the second-order
  residual is exact. The velocity and pressure errors are checked, the
  pressure up to a constant, on 10 to 80 cells per side.
- **Unsteady Stokes (step 8).** The decaying Taylor-Green vortex without
  convection, whose exact pressure is constant, with the `backward` scheme to
  $$t = 0.04$$ and $$\Delta t = 0.2 h^2$$. The second-order time error then
  falls like $$h^4$$ and does not hide the spatial order. The velocity error is
  checked on 10 to 40 cells per side.

The observed order between the two finest meshes must be at least the
expected order minus 0.2. By default the steady study runs the second-order,
k = 2 and k = 3 residuals and the unsteady study the second-order and k = 3
residuals; `--configs` selects others.

```bash
./Allverify stokes
./Allverify stokes --studies steady --configs secondOrder k1 k2 k3
```

### Stokes results

L2 errors on the finest mesh and observed orders between the two finest
meshes, from a run with all four residuals. The steady study's finest mesh
has 80 cells per side and the unsteady study's 40.

| Residual | Steady U | Order | Steady p | Order | Unsteady U | Order |
| -------- | -------- | ----- | -------- | ----- | ---------- | ----- |
| second order | 1.81e-4 | 2.36 | 9.58e-4 | 1.98 | 3.56e-4 | 1.94 |
| k = 1 | 4.14e-4 | 2.26 | 3.79e-4 | 2.39 | 1.11e-3 | 1.76 |
| k = 2 | 1.20e-4 | 1.99 | 5.88e-5 | 2.46 | 1.14e-4 | 2.23 |
| k = 3 | 9.52e-8 | 4.26 | 2.33e-7 | 4.16 | 1.31e-6 | 4.33 |

![High-order Stokes convergence](../images/highOrderStokesConvergence.png)

With k = 3 the velocity and the pressure converge at fourth order, and on
80 cells per side the velocity error is about 2,000 times smaller than with
the second-order residual. k = 1 and k = 2 are second order. For k = 2 this
is not specific to the fluid. The solid manufactured solution
(`solids/hyperelasticity/manufacturedSolution`) with a quadratic
`kExactLeastSquares` reconstruction also converges at second order
(displacement order 1.96 on 5 to 20 cells per side), while its cubic one
converges at fourth order. k = 1 on the unsteady meshes has not reached its
asymptotic order; with a small fixed time step it reaches 2.26 on 80 cells
per side.

Run times on one core, finest meshes: steady 1.4 s (second order), 11 s
(k = 2) and 33 s (k = 3); unsteady 11 s (second order) and 330 s (k = 3).
Newton converges in two iterations in all of these. The steady k = 1 run is
the exception. Its linear solves stop at the 10,000 iteration limit before
reaching the tolerance, Newton needs 11 iterations, and the run takes 30
minutes, although the solution converges. Most of the high-order cost is
the residual, which evaluates the reconstructions at every face quadrature
point from both sides once per Krylov iteration.

## Navier-Stokes studies

`./Allverify navierStokes` runs the two Stokes problems with convection
(`convection yes`), on the same meshes and with the same settings. The
Taylor-Green convection is a gradient,
$$(\mathbf{u}_0 \cdot \nabla) \mathbf{u}_0 = -\nabla p_0$$, which shapes
both problems.

- **Steady forced Navier-Stokes.** With `convection yes`,
  `taylorGreenVortexSource` adds the convection of the exact velocity to the
  Stokes body force,
  $$\mathbf{f} = 2 \pi^2 \nu A \mathbf{u}_0 +
  A^2 (\mathbf{u}_0 \cdot \nabla) \mathbf{u}_0 + \nabla p_0$$, so the
  exact solution is the same, $$\mathbf{u} = A \mathbf{u}_0$$ and
  $$p = p_0$$.
- **Unsteady Navier-Stokes.** The decaying vortex with convection is an exact
  solution of the Navier-Stokes equations with the same velocity and the
  pressure $$p = A(t)^2 p_0$$. The pressure is no longer constant, so its
  error is checked too, up to a constant.

Because the convection is a gradient, an error in the convection term that is
itself a gradient, such as a missing or wrongly scaled term, changes only the
pressure. Running the steady problem with convection on and the Stokes source
shows it. The velocity still converges (order 2.6 between 40 and 80 cells per
side), while the pressure error stays at 0.169 on 20 to 80 cells per side,
which is $$A^2$$ times the L2 norm of $$p_0$$. Other errors, such as the
discretisation error of the term, show in both fields, so both are checked.

The high-order residual includes convection with a central flux. At each
face quadrature point the convective flux uses the average of the
reconstructions of the two cells, the same face velocity as the volume flux.
By default both studies run the second-order and k = 3 residuals.

```bash
./Allverify navierStokes
./Allverify navierStokes --studies steady --levels 2 3 4
```

### Navier-Stokes results

L2 errors on the finest mesh (steady 80 cells per side, unsteady 40) and
observed orders between the two finest meshes.

| Study | Residual | Field | L2 error | Order |
| ----- | -------- | ----- | -------- | ----- |
| steady | second order | U | 1.61e-4 | 2.36 |
| steady | second order | p | 9.51e-4 | 1.96 |
| steady | k = 3 | U | 9.46e-8 | 4.24 |
| steady | k = 3 | p | 1.82e-7 | 4.29 |
| unsteady | second order | U | 3.58e-4 | 1.97 |
| unsteady | second order | p | 1.15e-3 | 2.07 |
| unsteady | k = 3 | U | 1.33e-6 | 4.41 |
| unsteady | k = 3 | p | 3.45e-6 | 4.10 |

The errors are close to the Stokes ones. Both fields converge at second order
with the second-order residual and at fourth order with k = 3. Newton needs
three iterations on the steady problem, against two for Stokes, and two per
time step in the unsteady one, as for Stokes. The steady study takes 4 to 12
minutes on one core, depending on how many GMRES iterations the second Newton
step of the k = 3 run on the finest mesh needs, and the unsteady one about 7.

The central flux has no upwind dissipation, so it relies on the viscosity to
damp what the mesh does not resolve. Lowering ν in
`constant/transportProperties`, which the initialiser, the source, the
velocity condition and the error check all read, shows how far that goes. The
steady k = 3 study keeps fourth order or better down to ν = 0.001, a cell
Reynolds number h|u|/ν of 25 on 40 cells per side, and the grid-scale part of
its error shrinks as the mesh is refined. On 20 cells per side, where the cell
Reynolds number reaches 50 at ν = 0.001, the GMRES solves do not converge in
10000 iterations and Newton stops. An upwind term for the high-order flux is
left for later.

![High-order Navier-Stokes convergence for three viscosities](../images/highOrderNavierStokesViscositySweep.png)
