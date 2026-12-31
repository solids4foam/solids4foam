# Windkessel on a moving outlet

This case checks that `pimpleFluid` gives a `windkesselPressure` condition the
flow rate relative to a moving outlet in every pressure corrector.

## The case

Fluid flows at a uniform velocity of 1 m/s through a duct with symmetry planes
as walls, 1 m long, with an outlet of 0.1 m^2. The outlet moves outwards at
0.1 m/s, so the duct becomes 10 % longer in 1 s. The flow rate is
`Q0 = 0.1 m^3/s`, and the flow rate relative to the outlet, which enters the
Windkessel, is `Q = 0.09 m^3/s`. The Windkessel has `R = 100`, `Rch = 20` and
`C = 0.01`.

The velocity does not change, so the pressure is uniform and equal to the
outlet pressure. It has an exact solution,

$$
p = (R + R_{ch}) Q - (R_{ch} Q_0 + R Q) e^{-t/(RC)}
$$

The second term follows from the start: the pressure is zero with the flow rate
`Q0`, before the outlet moves.

## The check

`./regressionTest.sh` runs 100 time steps, with three pressure correctors in
each of two outer correctors, and compares the pressure with the exact solution
at every time step. The largest error is 0.011 % of the final pressure, which is
6.753.

If the second and third correctors use the absolute flow rate, the Windkessel
sees the flow rate change by `Q0 - Q` in every time step. The pressure then
drifts, faster for smaller time steps, and is 26.4 at the end.

The case runs on OpenFOAM.com and OpenFOAM.org, without PETSc. It is skipped on
foam-extend, for which `windkesselPressure` is not compiled.
`tutorials/Alltest-regression` runs it with the tutorial regression tests.
