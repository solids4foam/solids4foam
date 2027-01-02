# newMovingWallVelocity with the Euler, backward and BDF ddt schemes

`Test-newMovingWallVelocity` checks the wall velocity and acceleration of the
`newMovingWallVelocity` condition, with the ddt scheme of `ddt(U)` set in
`system/fvSchemes`. The points of a 2-D box of 4x4 cells are translated
rigidly every step by

```text
d(t) = (A sin(omega t), B sin(omega t), 0),   A = 0.05, B = 0.02, omega = 2 pi
```

so that the top wall slides in its own plane, which the condition takes from
its face-centre history, and moves along its normal, which it takes from the
mesh flux. The wall velocity and `acceleration()` are compared with the exact
`d'(t)` and `d''(t)` over the second half of the run, after the order of the
scheme has ramped up.

`regressionTest.sh` runs the application in a copy of the case and checks:

1. the observed orders of the velocity and the acceleration for `Euler`,
   `backward` and `BDF 1` to `BDF 4`, from the time steps `0.01`, `0.005`,
   `0.0025` and `0.00125`: the order from the two smallest steps above the
   round-off floor must be at least `q - 0.5`;
2. that `BDF 1` gives the errors of `Euler`, and `BDF 2` those of `backward`,
   to a relative `1e-6`;
3. a `BDF 4` restart on a static mesh (`-static`): the condition is
   evaluated at the loaded time, where the scheme resumes at full order
   before the condition has advanced a step, and the velocity and
   acceleration must be zero to `1e-9`.

The logs, and the table of errors and observed orders in `log.checks`, are
in `regressionTests/main`.

Run it with:

```bash
./regressionTest.sh
```

`tutorials/Alltest-regression` runs it with the tutorial regression tests.
The `BDF` scheme is built for OpenFOAM.com only, so the check is skipped on
the other forks.
