# Parallel restart of the quasi-monolithic coupling

This test checks that a parallel run of the quasi-monolithic (QM) coupling
restarted from a written time continues as the uninterrupted run does. It
copies the QM variant of the `TurekHron2006` (FSI3) tutorial of the same source
tree, found by searching upwards from the test directory, couples it from the
start with a gently ramped inflow, and runs it on two MPI processes.

`./regressionTest.sh` runs the case to t = 0.03 s, and again from t = 0.02 s:

- on the same decomposition, the tip displacement must agree with the
  uninterrupted run to 1e-6 (the fields are written with full precision), and
  the run references of the per-block Newton convergence test read back from
  `<time>/fluid/uniform/blockConvergenceReferences` (the case is written in
  binary) must equal, block by block, those the uninterrupted run wrote;
- restarted with `writePrecision 6`, the run references must still be written
  at full precision: a one-step restart must report them digit for digit as
  stored;
- restarted with the stored run references deleted, the run must reach the end
  time and warn that they are missing (a new run must not warn);
- decomposed again region by region (`decomposePar -region`), which does not
  copy `<time>/uniform`, `solids4Foam` must stop with an error rather than
  continue as a new run;
- decomposed again for all regions in one call with `-copyUniform`, the tip
  displacement must agree to 1e-5, as the decomposition changes the Krylov
  iterates but not the converged solution, and the run references read back
  must again equal those written.

The test writes `constant/regionProperties` with the names of the two regions.
OpenFOAM versions older than v2512 need this file for
`decomposePar -regions '(fluid solid)'`.

The test needs OpenFOAM.com built with PETSc, and is skipped otherwise.
