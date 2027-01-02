# Prestress with the high-order residual

This case checks that the high-order residual of the total Lagrangian solid
models applies the prestress deformation gradient `Fpre`.

## The case

A block of 0.1 m x 0.05 m x 0.05 m is clamped at `x = 0` and free on the other
sides. Its prestress makes it stress free in the configuration `X + D(X)`, so
when it is released, it moves there. With `F` the deformation gradient of that
motion,

$$
\mathbf{F}_{pre} = \mathbf{F}^{-1}, \qquad
\mathbf{F} = \mathbf{I} + \frac{d\mathbf{D}}{dx} \otimes \mathbf{e}_x
$$

and the stress is zero everywhere. `Fpre` is not symmetric, so its transpose
would give another displacement. There are two prestress fields, with the same
displacement (-8, 5, -3) mm of the face `x = 0.1 m`:

- `uniform`: `D = (-0.08, 0.05, -0.03) x`. The quadratic reconstruction holds
  this displacement exactly, so the error is that of the solver.
- `graded`: `D = (-0.8, 0.5, -0.3) x^2`. The reconstruction holds this
  displacement exactly too, but `Fpre` is interpolated linearly to the faces,
  so the error is second order in the cell size.

The density is small, so the inertia of the velocity model is negligible.

## The check

`./regressionTest.sh` compares the displacement of the face `x = 0.1 m` with the
exact solution:

- `uniform` with `nonLinearGeometryTotalLagrangianTotalDisplacement` and
  `nonLinearGeometryTotalLagrangianVelocity`, in serial and on 2 processors,
  and after a restart of the velocity model: relative error below 1e-6;
- `graded` with both models, on 8 and 16 cells along the block: the relative
  errors are 5.6e-3 and 1.4e-3, a ratio of 4.

In the released block, `F` and `Fpre` are each other's inverse, so their order
does not matter. It is checked by `Test-prestress`, which the script also runs
on the mesh of the block: it compares the stress at the face quadrature points
with that of a manager without prestress that is given `F & Fpre`, for
deformation gradients that do not commute.
