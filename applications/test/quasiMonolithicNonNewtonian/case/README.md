# Non-Newtonian flow and a Windkessel outlet in the quasi-monolithic coupling

This case checks that the quasi-monolithic fluid-solid coupling updates the
viscosity of a non-Newtonian fluid, and that a pressure condition that depends
on the outlet flow rate works with its Newton solver. Both have exact
solutions here.

## The case

- **Fluid:** the lower half of a plane channel, 6 m long, with half height
  1 m and thickness 0.1 m (`newtonIcoFluid`, 30 x 20 cells), a symmetry plane
  at `y = 1`, and a power-law fluid with `nu = k (du/dy)^(n - 1)`, `k = 1`,
  `n = 0.5` and a density of 1 kg/m^3.
- **Solid:** a wall below the channel, clamped at its base and ends. It is so
  stiff that it moves by about 1e-6 m, which does not affect the flow.
- **Inlet:** the flow rate `Q` rises linearly from zero to 0.1 m^3/s, a mean
  velocity of 1 m/s, in the first second and is then constant.
- **Outlet:** a three-element Windkessel (`windkesselPressure`) with `R = 100`,
  `Rch = 20` and `C = 0.01`.

The case needs OpenFOAM.com and PETSc with hypre.

## Exact solutions

The outlet pressure follows from the flow rate and the Windkessel equation,

$$
p + R C \frac{dp}{dt} = (R + R_{ch}) Q + C R R_{ch} \frac{dQ}{dt}, \qquad
p(0) = 0
$$

With $$\tau = R C = 1$$ s and $$Q = q t$$, it is
$$p = (R + R_{ch}) q t - \tau R q (1 - e^{-t/\tau})$$ up to $$t = 1$$ s. After
that, with $$Q$$ constant, $$p - (R + R_{ch}) Q$$ decays as
$$e^{-(t - 1)/\tau}$$.

The developed flow at the end of the run is the steady power-law solution. With
the mean velocity $$U = 1$$ m/s and the half height $$H = 1$$ m,

$$
-\frac{dp}{dx} = \frac{k}{H} \left( \frac{2n + 1}{n} \frac{U}{H} \right)^n
= 2, \qquad
u = \frac{4}{3} \left[ 1 - (1 - y)^3 \right]
$$

## The checks

`./regressionTest.sh` runs the case to 2 s in 100 time steps and checks:

- the outlet pressure over the whole run (largest error 0.03 % of its final
  value);
- the pressure gradient at the end of the run between `x = 3.1` and `5.1` m
  (error 0.3 %);
- the velocity profile at `x = 4.1` m (largest error 0.24 % of the centreline
  velocity).

With the viscosity of the fluid at rest, which `powerLaw` limits to `nuMax`,
the pressure gradient would be 300 instead of 2.

Two further runs check the Windkessel condition:

- `./Allrun parallel` runs the case on two processors, with the outlet on one of
  them. The pressure at the first probe agrees with that of the serial run;
- `./Allrun adaptive` runs the fluid alone with `newtonIcoFluid` and a time step
  that grows from 1 to 20 ms, during the ramp of the flow rate. The largest
  error of the outlet pressure is 0.008 %. It is 0.023 % with the
  backward-scheme coefficients of a constant time step.

The test then checks that `newtonIcoFluid` stops with an error for a
`pressureInletVelocity` condition and a `meanVelocityForce` option, which it
does not support.

`tutorials/Alltest-regression` runs the test with the tutorial regression
tests. It is skipped without PETSc or hypre and on OpenFOAM.org and
foam-extend.
