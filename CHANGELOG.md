# Changelog

This changelog highlights significant user-facing changes in each solids4foam
release. For complete commit-level details and contributor information, see the
[GitHub Releases](https://github.com/solids4foam/solids4foam/releases) page.

## [Unreleased]

### Added

- Adaptive stencils for the high-order least-squares reconstructions
  (`movingLeastSquares`, `kExactLeastSquares` and `pointLeastSquares`). With
  the optional `adaptiveStencilCoeffs` dictionary (`maxConditionNumber`, and
  optionally `maxExtraCells`), only the stencils with a poor condition number
  estimate are enlarged, instead of a larger `faceStencilExtraCells` or
  `cellStencilExtraCells` for the whole mesh. On the `plateHole` tutorial
  with `polynomialOrder 3`, 15 extra cells stall the linear solver, and with
  `maxConditionNumber 100` they converge in about as many iterations as 25
  extra cells, with at most 3 % of the stencils enlarged. The enlarged
  stencils are the same in serial and parallel runs. With this option, a
  stencil that cannot determine the polynomial at any size tried, such as
  one in a part of the mesh with fewer cells across its thickness than the
  polynomial order plus one, stops the run with a message instead of a
  stalled or diverged solver. The high-order approach of the `plateHole`
  tutorial now uses 15 extra cells with the option, so its regression test
  covers it (#983). See
  `src/solids4FoamModels/higherOrderHelpers/adaptiveStencil/README.md`.
- `hessenthalerFsi` gains an `./Allrun rbf` option, which moves the fluid mesh
  with the RBF mesh motion solver and its default boundary error blending. On
  the coarse mesh it runs to t = 1 s with a valid mesh, while without the
  blending the cells at the flap tip edges and the outlet pipe wall fold at
  t = 0.6-0.7 s (#823).
- Support for OpenFOAM.com v2612: solids4foam builds on it, and the Docker
  images `.docker/base/Dockerfile.openfoamv2612-ubuntu24.04` (OpenFOAM
  compiled from the release source, until Debian packages are available) and
  `.docker/Dockerfile.openfoamv2612` are added to the workflows that build,
  release and promote the images. v2612 stores the boundary coefficients of an
  `fvMatrix` in one flat field, so `internalCoeffs()[patchI]` no longer gives
  those of a patch: the new `patchInternalCoeffs` and `patchBoundaryCoeffs` of
  `compatibilityFunctions.H` do so on every variant. With v2612,
  `fvc::d2dt2` reads `d2dt2Schemes` instead of `ddtSchemes`, which can change
  only the initial guess of the predictor of the finite-strain solid models.
  v2612 writes the mesh flux `meshPhi`, which the restart of a moving mesh
  needs, only on request: `physicsModel::writeFields` asks for it. The
  `createPatch` of v2612 also changes the fields, and fails if they have no
  entry for a patch: scripts pass it `$(solids4Foam::createPatchOptions)`,
  which makes it change the mesh only.
- `Allwmake` prints a note that the June OpenFOAM.com releases v2406 and v2506
  are accepted but not tested.
- OpenFOAM.com v2606 is tested in the CI: `buildAndTest.yml` builds and
  smoke-tests it, with and without PETSc, on pull requests into `master`, on
  manual runs and on pull requests labelled `test-openfoamv2606`. Its base
  image, `.docker/base/Dockerfile.openfoamv2606-ubuntu24.04`, compiles
  OpenFOAM from the release source, as the v2606 Debian packages hold a
  release candidate. `.docker/Dockerfile.openfoamv2606` is added to the
  release images. The manual workflow `buildAndTest-v2606.yml`, which
  installed the release candidate packages on the runner, is removed.
- The `kovasznayFlow` tutorial verifies the high-order `newtonIcoFluid`
  residual with convection on the steady Kovasznay flow at Re = 40, which has
  inflow and outflow boundaries and a convection term that is not a gradient.
  Its `verification/Allverify` first checks that the k = 3 residual
  reproduces a plane stagnation-point flow to round-off, and then runs a mesh
  refinement study. There k = 3 converges at fourth order in the velocity and
  at order 3.5 in the pressure, whose error is third order in the cells next
  to the inflow and outflow boundaries. The tutorial's
  `kovasznayFlowVelocity` condition gives the exact velocity, also at the face
  quadrature points, and its `regressionTest.sh` checks the convergence, the
  stagnation-point flow and the k = 3 errors on two meshes.
- The `taylorCouetteFlow` tutorial verifies the high-order `newtonIcoFluid`
  residual on curved walls, with the steady flow between two concentric
  cylinders, the inner one rotating, on an annulus mesh whose walls are
  polygons. Its `verification/Allverify` checks that the k = 3 residual
  reproduces a rigid rotation to round-off, and then runs two mesh refinement
  studies. With the exact velocity at the wall face points k = 3 converges at
  fourth order in the velocity and the pressure. With the velocity of the
  rotating wall, which differs from the exact velocity by the O(h^2) distance
  between the flat faces and the cylinders, it converges at second order, so
  curved walls need a curved boundary treatment to keep high order. The
  tutorial's `taylorCouetteVelocity` condition gives either velocity, also at
  the face quadrature points, and its `regressionTest.sh` checks the
  convergence, the rigid rotation and the k = 3 errors on two meshes.
- `timeStepIndependentPressureStabilisation yes;` in the coefficients of
  `linearGeometryTotalDisplacement` and
  `nonLinearGeometryTotalLagrangianTotalDisplacement` leaves the inertia out
  of the coefficient of the pressure stabilisation of the mixed
  displacement-pressure formulation (`solvePressure`), so that the
  stabilisation does not weaken as the time step falls. It is off by default.
  The READMEs of the two solid models give its limits in stability and
  accuracy. The `manufacturedSolution` tutorial for finite strains uses it in
  its new `petscSnesPressure` approach.
- `solids4Foam::requirePetscWithHypreOrExitSilently` in
  `solids4FoamScripts.sh` skips a case, as `requirePetscOrExitSilently` does
  without PETSc, when PETSc is built without hypre. The `kovasznayFlow`,
  `decayingTaylorGreenVortex` and `membraneRoof` tutorials, whose default
  settings use the hypre BoomerAMG preconditioner, call it.
- `kirchhoffPlate` solid model: free plate edges. The finite area conditions
  `freeEdgeDisplacement` (for `w`, rewritten, see Changed) and the new
  `freeEdgeMoment` (for `M`) impose the vanishing bending moment and
  Kirchhoff shear force on straight and curved edges, including the corners
  with clamped, supported and other free edges. They run in serial only and
  stop with an error in parallel. A smooth free edge has to be one patch: the
  conditions stop with an error where two free edge patches join without a
  corner of the plate. The model also stops with an error if a patch has only
  one of the two conditions, or fewer than two edges between two corners, and
  if a free edge ends on an edge whose condition for `w` is neither
  fixed-value, free nor `zeroGradient`.
- `kirchhoffPlate` solid model: `coupled yes;` solves the `M` and `w`
  equations with their edge conditions as one block-coupled linear system
  with PETSc (a direct solve by default) instead of the segregated corrector
  loop, which takes seconds where the segregated loop takes thousands of
  correctors. It needs OpenFOAM.com and solids4foam compiled with PETSc, runs
  in serial, and supports the `Euler` and `steadyState` schemes for `ddt(w)`.
  Its matrix always uses the least-squares gradient of `w` and the
  non-orthogonal correction of the Laplacians, and the model warns when
  `faSchemes` selects other schemes for them. The coupled solver imposes the
  vanishing bending moment on a free edge through the edge value of `M`
  (`strongFreeEdgeMoment`, on by default with `coupled yes;`), which raises
  the accuracy of free edges from first to second order on uniform meshes
  and lets skewed and triangular meshes converge. It requires `w` to vanish
  where a free edge meets a fixed-value edge. `strongFreeEdgeMoment no;`
  selects the extrapolated edge displacement of the segregated solver
  instead, and `strongFreeEdgeMoment yes;` stops with an error without
  `coupled yes;`. The model warns when the extrapolated edge displacement is
  used on a free edge whose cell centres are offset along the edge, where it
  does not converge.
- `manufacturedSolution` tutorial: a mixed displacement-pressure approach
  (`petscSnesPressure`) with pressure-error norms, a regression arm and a
  verification variant with measured convergence orders. The regression arm
  also checks the SNES seeding of a second time step, serial against
  2-processor results, and the sign and processor coefficients of the
  assembled Jacobian blocks.
- Kirchhoff plate tutorials in `tutorials/solids/beamsPlatesShells`:
  `cantileverPlate`, `doublyClampedPlate`, `annularPlate` (curved free
  edges, closed-form solutions) and `manufacturedSolutionPlate` (method of
  manufactured solutions on uniform, skewed and triangular meshes). Each has
  a regression test and an opt-in `verification/` mesh-convergence study.
- Cell-averaged inertia and damping terms in the high-order residual of the
  solid models (`linearGeometryTotalDisplacement`,
  `nonLinearGeometryTotalLagrangianTotalDisplacement`,
  `nonLinearGeometryUpdatedLagrangian` and
  `nonLinearGeometryTotalLagrangianVelocity`): the cell averages of the
  reconstructed acceleration and velocity, from the new
  `leastSquaresScheme::cellAverageValues()`, replace their values at the cell
  centres. With the point-value schemes, `pointLeastSquares` and
  `movingLeastSquares`, the centre values limited the transient terms to
  second order in space. In the dynamic hyperelastic `manufacturedSolution`
  case (total Lagrangian, p = 3, BDF4 with 160 time steps), the displacement
  order between the 10^3 and 15^3 meshes rises from 2.4 to 3.9
  (`pointLeastSquares`) and from 2.7 to 4.6 (`movingLeastSquares`), as in the
  steady case, and the errors on 15^3 fall about five times. The time scheme
  and the cell average are both weighted sums with constant weights, so any
  `d2dt2Schemes` and `ddtSchemes` scheme can be used. The results are
  unchanged for `kExactLeastSquares`, whose unknowns are cell averages, and
  in steady cases. With `highOrderJacobian true`, the approximate Jacobian
  (the preconditioner) of the `linearGeometryTotalDisplacement` and
  `nonLinearGeometryTotalLagrangianTotalDisplacement` models holds the same
  averaging weights (new `hofvm::cellAverageIntoPETScMatrix`), and the Krylov
  iterations in serial runs are about the same as with the centre values.
  With `highOrderJacobian false` it keeps the diagonal mass matrix, because
  the weights extend over the reconstruction stencil and do not fit the
  compact matrix; the `nonLinearGeometryUpdatedLagrangian` model also keeps
  it. The Krylov iterations then rise by 30-80 % at small time steps (20-30 %
  longer runs in that case). `Test-highOrderGrad` also checks that
  `cellAverageValues()` reproduces the exact cell averages of polynomials up
  to the reconstruction order.
- The `dynamic` mode of the hyperelastic `manufacturedSolution` tutorial
  starts from the exact solution history, so that the time scheme runs at its
  full order from the first time step. The new
  `initialiseNeoHookeanManufacturedSolution` utility in the tutorial's `src/`
  folder, built by `src/Allwmake` and run by `Allrun` before the solver,
  writes the exact displacement at the old time levels `D_0`, `D_0_0`, ...
  (one level for `Euler`, three for `backward`, 2k - 1 for `BDF k`), or the
  exact initial velocity and acceleration, `NewmarkV(D)` and `NewmarkA(D)`,
  for `NewmarkBeta`. With `-cellAverage`, used for `kExactLeastSquares`, the
  cell values are exact cell averages. `neoHookeanManufacturedSolution`
  gains `acceleration()`. The steady mode is unchanged. In the temporal
  verification (`verification/Allverify`, re-run on OpenFOAM.com v2606),
  `NewmarkBeta` with the `cosine` time function now converges at second
  order instead of first; a variant can set its own `time_steps` in the
  reference JSON, and the `Euler-*-cosine` variants run up to 2560 time steps,
  as their error reaches the first-order range only beyond 640. The dynamic
  high-order regression tolerances are tightened to 2.5e-4 m and 1.1e3 Pa.
  `Allrun` also accepts the `BDF2`, `BDF3` and `BDF4` time schemes, and the
  README has the spatial convergence of the dynamic mode (BDF4, 160 time
  steps) with the settings that reproduce it.
- The high-order `newtonIcoFluid` residual includes the convection term, so
  it no longer needs `convection no`. The convective flux is central, selected
  with `div(phi,U) Gauss linear` in `fvSchemes`, and any other `div(phi,U)`
  scheme stops the run at start-up. At each face quadrature point it uses the
  average of the two cells' reconstructions, the same face velocity as the
  volume flux. The steady and unsteady Navier-Stokes studies of the
  `decayingTaylorGreenVortex` verification check k = 3, which converges at
  fourth order in the velocity and the pressure. The flux has no upwind
  dissipation, and the steady k = 3 study keeps its order down to ν = 0.001,
  a cell Reynolds number of 25. The tutorial's `regressionTest.sh` checks the
  steady Navier-Stokes k = 3 errors on 20 and 40 cells per side. The
  verification's linear solves now set the differencing parameter of the
  matrix-free product (`mat_mffd_err 1e-6`), use `ksp_rtol 1e-6` and
  BoomerAMG on the pressure block. With PETSc's default parameter,
  rounding left a floor in the true linear residual above the tighter
  tolerance, and the k = 3 solves on 80 cells per side stalled at 10,000
  GMRES iterations.
- `Test-stabilisationFourierCheck`, which verifies the stabilisation operators
  against their analytical Fourier symbols, by Aaron Mullen-Hales (#702), with
  its regression case in `applications/test/stabilisationFourierCheck`: the
  eigenvalue checks, a parameter-validation check and an example of its
  field output. It covers `laplacian`, `JamesonSchmidtTurkel`,
  `diffStencilLaplacian`, `RhieChow` and `generalisedEvenOrderLaplacian` with
  `laplacianPower` 0, 1 and 2; the last model is therefore kept.
- Quasi-monolithic (`NewtonQuasiMonolithic`) variants of the
  `collapsibleChannel`, `TurekHron2006` (FSI3), `womersleyTube` and `3dTube`
  tutorials, selected with `./Allrun monolithic` and restored by `Allclean`.
  They use a fixed time step, a PETSc SNES mesh-motion solid and the
  second-order backward time scheme. `collapsibleChannel` and `TurekHron2006`
  couple non-conformal interfaces by AMI, the former with the conservative
  traction transfer and a coloured finite-difference solid block, and the FSI3
  mesh motion is stiffened by the inverse distance to the plate and the
  cylinder. The `womersleyTube`, `TurekHron2006` and `3dTube` verification
  drivers can run their studies with the coupling, the `collapsibleChannel`,
  `womersleyTube` and `3dTube` regression tests check the monolithic results,
  and the new `quasiMonolithicParallelRestart` test checks that a restarted
  parallel run of the FSI3 variant continues as the uninterrupted run does.
- Quasi-monolithic (`NewtonQuasiMonolithic`) coupling for the
  `mokLidDrivenCavity` tutorial, now its default on OpenFOAM.com; the
  partitioned case is run with `./Allrun iqnils` and remains the default on
  OpenFOAM.org. The membrane is the velocity-based
  total-Lagrangian solid, standard second-order by default and high-order with
  `./Allrun monolithic highOrder`, and the fluid mesh is moved by a hyperelastic
  solid solved for the total displacement. `displacementLaplacian`, which the
  partitioned case uses, works on the tutorial mesh but fails on the 96 x 96
  mesh of the verification study. The coupling needs PETSc with hypre. The
  periodic peak, trough and mean agree with the partitioned high-order run to
  within 1%, at about a sixth of its run time, and the regression test checks
  both couplings to t = 5 s. The opt-in verification study has mesh and
  time-step sweeps of the coupling, which also check the quality of the moving
  fluid mesh over the 70 s.
- Navier-Stokes order studies for the `decayingTaylorGreenVortex`
  verification, run with `verification/Allverify navierStokes`. The steady
  body force also balances the convection (`convection yes` in the
  tutorial's `taylorGreenVortexSource` fvOption), and the unsteady study
  checks the pressure, which the Taylor-Green convection sets. They verify the
  second-order `newtonIcoFluid` residual with convection, as the reference for
  a high-order convection term.
- A high-order residual for `newtonIcoFluid`, for the Stokes equations.
  With `highOrderCoeffs` (the solid models' format, with `velocity` in place
  of `displacement`), the viscous stress, the pressure and the volume flux are
  integrated over the face quadrature points of `kExactLeastSquares`
  reconstructions of U and p, the `alpha` pressure stabilisation uses its
  high-order form, and the second-order Jacobian is kept as the
  preconditioner. It needs `convection no`, a new switch that drops the
  convection term on static meshes (the default keeps it), a static mesh, a
  serial run, no momentum stabilisation or `addDivPhiUDamping`, the same
  `polynomialOrder` for U and p, a velocity condition that fixes the value on
  every patch that is not empty, and `snes_mf_operator`.
  The `leastSquaresReconstruction` registry gains a `velocity` role. The
  `decayingTaylorGreenVortex` verification has steady (forced) and unsteady
  Stokes studies, run with `verification/Allverify stokes`, the steady one
  with a tutorial-local fvOption, `taylorGreenVortexSource`, that adds the
  exact cell averages of the body force, and the
  tutorial's regression test runs the steady k = 3 study on two coarse
  meshes. The results of existing cases are unchanged.
- A high-order test bench for the `decayingTaylorGreenVortex` tutorial, to
  verify the boundary data and initial fields that a k-exact fluid scheme
  needs. `initialiseTaylorGreenVortex -cellAverage` writes the exact cell
  averages of U and p (the default output is unchanged), the
  `decayingTaylorGreenVortexVelocity` condition gives the exact velocity at
  the face quadrature points (`quadratureValuePatchField`), and the new
  `checkTaylorGreenVortexReconstruction` utility in `verification/`
  measures the errors of the `kExactLeastSquares` reconstruction of U and p
  from the exact averages.
  The opt-in `verification/Allverify` study checks the observed orders on the
  uniform and graded meshes, and that the condition's values at the wall
  quadrature points are exact to round-off. The condition, the check
  utility and the error function object take the viscosity from
  `constant/transportProperties` instead of a fixed Re = 10.
  `initialiseTaylorGreenVortex` moves into the tutorial's `src/` folder,
  whose `Allwmake` builds it with the libraries.
  The solver results are unchanged.
- The `perforatedPlate` elastoplastic tutorial can be solved with PETSc SNES,
  `./Allrun petscSnes`, which uses the matrix-free Jacobian action
  (`-snes_mf_operator`) with the compact approximate Jacobian as the
  preconditioner. Its regression test gains a `petscSnes` arm, the first
  regression coverage of a plastic law on the PETSc SNES path. The arm
  requires the segregated answer and caps the Newton and Krylov iterations.
- `TurekHron2006` verification: `./Allverify` runs the FSI3 study of the
  solids4foam verification paper on its unstructured,
  quadrilateral-dominant Gmsh fluid mesh family (levels 1-3, 96 712 to
  387 219 cells) with IQN-ILS, Robin-Neumann or quasi-monolithic
  (`--coupling monolithic`) coupling. The Gmsh generator,
  the case, the analysis (five-period benchmark quantities, window
  sensitivity, observed orders) and the recorded results of the paper are
  included. It needs Gmsh 4.11.1, `numpy` and the PETSc SNES solution of
  `meshMotionTotalDisplacement` from #798 (which builds on #794); options
  `--prepare-only` and `--reuse` prepare the cases and run or continue them,
  e.g. on a cluster.
- The `radialTorsionalRing` fluid-solid interaction tutorial: a neo-Hookean
  ring in a viscous annulus, driven in torsion at its inner surface and by a
  pressure ramp at the outer fluid boundary, with a semi-analytical
  finite-amplitude reference solution, a regression test and an opt-in
  `verification/` mesh and drive study. The README gives the verification
  status of each quantity and drive, with its limitations, and
  `verification/Allverify reference` checks the time integration, round-off,
  spatial resolution and rigid-ring limit of the reference solution.
- The quasi-monolithic Newton fluid-solid coupling
  (`fluidSolidInterface NewtonQuasiMonolithic`, OpenFOAM.com with PETSc),
  which solves the fluid velocity and pressure (`newtonIcoFluid`, with
  `momentumBalanceWallPressure yes`) and the solid velocity
  (`linearGeometryVelocity` or `nonLinearGeometryTotalLagrangianVelocity`)
  together with PETSc SNES in every time step, following Jaiman and Joshi
  (2022), so that there are no partitioned sub-iterations and no added-mass
  instability. The interface traction is the fluid pressure and the wall
  flux of the fluid momentum equation's viscous terms, so that the force on
  the solid is the momentum the fluid loses. It accepts conformal
  (`directMap`) and non-conformal (`AMI`) interfaces, using the same face
  weights (the new `interfaceToInterfaceMapping::zoneToZoneFaceWeights`) in
  the residual and the Jacobian, with an optional transfer of the interface
  forces that balances the total force and power to round-off
  (`conservativeTractionTransfer`). It runs in parallel, also with
  `decomposeParMonolithic`, which now also pairs non-conformal patches and
  runs Scotch with one thread (unless `SCOTCH_PTHREAD_NUMBER` is set), so
  that the decomposition, and hence the parallel results, are repeatable;
  patches that do not match one-to-one stop it unless their interface is
  declared `nonConformal yes`. It
  needs a fixed time step: `adjustTimeStep yes` or a change of `deltaT`
  stops the run, and a time step whose Newton solve fails is not retried
  with a smaller one. The solid block of the Jacobian can be the coloured
  finite-difference Jacobian (`solidJacobian`). The fluid mesh is moved by a
  solid model (`solids4foamSolidModel`, solved with PETSc SNES) or by a
  velocity- or displacement-based OpenFOAM motion solver such as
  `velocityLaplacian` or `displacementLaplacian`. `fvOptions` momentum
  sources are applied in both regions on OpenFOAM.com (#746). The coupling
  checks its configuration when it is constructed, before any
  `couplingStartTime`, and refuses `separatePressureTransfer`, and interface
  conditions that would set their own values: conditions merely derived from
  the ones it sets, such as a `newMovingWallVelocity` fluid velocity or a
  `solidForce` solid traction; a `solidTraction` with a traction or pressure
  series or field, a nonzero `pressure` or an under-relaxation factor; and a
  mesh-motion `fixedDisplacement` with a `displacementSeries` or
  `enforcePointPatchField yes`.
  `./Allrun monolithic` runs it in the `ringAddedMass`, `blobInTreacle` and
  `cavityFlexibleBottom` tutorials, whose files are stored as `*.monolithic`
  variants selected with the new `solids4Foam::selectCaseVariant` (and undone
  with `solids4Foam::restoreCaseVariant`), and the new test case
  `applications/test/quasiMonolithicBodyForce` checks body forces. The
  regression tests of `blobInTreacle` and `cavityFlexibleBottom` have
  monolithic arms, and that of `ringAddedMass` has conformal,
  non-conformal, parallel (`decomposeParMonolithic`) and restart arms;
  `ringAddedMass/verification/Allverify --study monolithic` and
  `--study nonconformal` verify the coupling against the exact added-mass
  solution.
- The Newton solve of the quasi-monolithic coupling converges by a per-block
  test by default: the unscaled fluid momentum, fluid continuity and solid
  residuals must each meet `||r_b|| <= max(atol_b, rtol_b*S_b, floor_b*R_b)`,
  where `S_b` is the block's norm at the start of the step (the larger of the
  first two Newton iterations) and `R_b` the largest `S_b` of the run, which
  is written at full precision to `uniform/blockConvergenceReferences` for
  restarts (a restart without that file warns and restarts `R_b`). The
  defaults are `rtol_b` = `snes_rtol`, `atol_b` = 0 and `floor_b` = 1e-7,
  so that the floor, an absolute tolerance scaled by each block's own
  magnitude, lets steady problems converge instead of chasing round-off.
  The PETSc test on the norm of the scaled coupled residual, with which the
  row scaling could end a step before the solid residual had
  converged (#824), is selected with `s4f_block_convergence "false"` in the
  PETSc options; the per-block tolerances and the other options are
  described in the coupling's README. The monolithic variants of the
  `ringAddedMass`, `cavityFlexibleBottom`, `blobInTreacle`,
  `collapsibleChannel`, `TurekHron2006`, `womersleyTube` and `3dTube`
  tutorials and `applications/test/quasiMonolithicBodyForce` use
  `systemScaling forceBalanced`, the recommended row scaling, instead of
  `fluidSystemScaleFactor 1e+08`; under the per-block test a constant factor
  of a block cancels, so the scaling does not change their results. All
  agree with their recorded references. The per-block test needs about the
  same number of Newton iterations per step in the first three, and 2.3 to
  3 instead of 2 in the last four, whose solid residual it now converges.
- `stencilOverSampleFactor` (default 1.5) and `stencilDistanceTolerance`
  (default 1e-8), optional entries of the high-order reconstruction schemes in
  `highOrderCoeffs`, set how many candidate cells a least-squares stencil is
  chosen from and when two cells count as equally distant.
- Added the `pointLeastSquares` high-order reconstruction scheme: the stored
  cell values are point values at the cell centres, one polynomial per cell
  is fitted to them and evaluated at the face quadrature points. It is
  selected with `type pointLeastSquares;` next to `movingLeastSquares` and
  `kExactLeastSquares`, and is the k-exact formulation with all positive-order
  cell moments set to zero. The per-cell-polynomial machinery shared with
  `kExactLeastSquares` moved to the new abstract base `cellLeastSquares`, and
  `leastSquaresScheme::cellAverageUnknowns()` reports whether a scheme stores
  cell averages; the tutorial analytical-solution function objects and
  `Test-highOrderGrad` use it instead of checking the scheme type. The
  high-order regression suites and the manufactured-solution tutorials run
  the new scheme as `highOrder-pointLeastSquares`.
- More than one material with the high-order face-quadrature discretisation,
  in `linearGeometryTotalDisplacement` and
  `nonLinearGeometryTotalLagrangianTotalDisplacement` (other solid models
  still refuse it). The least-squares stencils (`movingLeastSquares`,
  `kExactLeastSquares` and `pointLeastSquares`) keep to one connected region
  of one material.
  Each material interface face is evaluated from both sides: each side has its
  own reconstruction, its own law and history and, at finite strain, its own F
  and J. The face traction is the weighted mean of the two sides' tractions,
  chosen by `interfaceTractionWeighting` in `highOrderCoeffs`: `average`
  (default), `harmonic`, `stiffnessWeighted`, `stiffer` or `softer`. The
  momentum stabilisation holds the two sides together, with the series
  stiffness of the two materials and its own scale factor,
  `interfaceStabilisationScaleFactor` in `highOrderCoeffs` (default 1); a
  weaker penalty can stall the Krylov solver; the `multiple` momentum
  stabilisation is refused. The result does not depend on the order of the
  materials, and an interface on a processor boundary gives the serial result;
  interfaces on cyclic and processorCyclic patches are still refused. In
  parallel, a stencil's cells are collected by walking through neighbours of
  its own material region across processor faces as well, so a parallel
  stencil is the serial one even beside a thin region of another material.
  `kExactLeastSquares` or `pointLeastSquares` is recommended: at a material
  interface the one-sided `movingLeastSquares` fit can be rank-deficient,
  when its stencil has fewer cell layers than the polynomial order needs. On
  a hex mesh at polynomial order 3 it converges at about order 2.5 with 65
  extra stencil cells, and at order 4 again with 68 or more.
  The `layeredPipe` tutorial's high-order variant uses `kExactLeastSquares`,
  and gets regression arms that check all three schemes against the
  analytical solution, with the materials in both orders and in parallel, a
  plate with a thin inclusion that must give the serial answer in parallel,
  and a restart with plastic history on both sides of the interface. The
  arms run on foam-extend as well, except the two with an empty processor,
  which foam-extend refuses in a 2-D case. Contributed in part by Li Chen.
- `linearElasticMisesPlasticPhaseFieldFracture` mechanical constitutive
  law: J2 plasticity coupled to the ductile phase field fracture model of
  Borden et al., ported from the phase field laws of Andrew Whelan. The
  crack is driven by the history of the tensile elastic energy and by the
  plastic work past a threshold, and the stress is degraded except for its
  volumetric part in compression; with a yield stress out of reach it is the
  brittle model of Miehe et al. The phase field `phaseField` is an
  implicit-gradient field, which may now carry a coefficient: a law names a
  state variable `c` and the solid model solves
  `c phi - div(l^2 grad(phi)) = source`. A solid model that assembles this
  equation itself must pass a fourth argument, the coefficient at the cells,
  to `mechanicalConstitutiveLawManager::implicitGradientSource()`, and use it
  in place of 1 in the first term. Used at finite strain under
  `logStrain`. `Test-phaseFieldFractureMechanicalConstitutiveLaw` checks it at
  a material point, including the analytical homogeneous brittle response,
  and the tutorial `fracture/flatNotchedBarPhaseField` compares it with
  Borden et al. and Eldahshan et al.
- `linearElasticGTNPlastic` mechanical constitutive law:
  Gurson-Tvergaard-Needleman porous plasticity, ported from the GTN laws of
  Andrew Whelan, with strain-controlled void nucleation, optional
  coalescence and the shear term of Nahshon and Hutchinson. The return
  mapping and the void fraction update are solved together, implicitly, at
  each point. With `nonLocal classic` the yield function is written with the
  implicit non-local void fraction `voidFractionNonLocal`. Used at finite
  strain under `logStrain`. `Test-GTNPlasticMechanicalConstitutiveLaw` checks
  it at a material point, and the tutorial `fracture/notchedBarGTN` compares
  the reaction force with the Abaqus result of Whelan et al. (2025).
- Non-local forms of `linearElasticMisesPlasticLemaitreDamage`
  (`nonLocal classic` or `effective`, with a `characteristicLength`): the
  stress is degraded by the implicit non-local damage of Peerlings et al.,
  or by the effective non-local damage of Whelan et al. (2025), which
  removes the mesh dependence of the local form once the damage localises.
  The non-local damage is an *implicit-gradient field*: a law names it, its
  source state variable and its length (`implicitGradientFields()`), the
  manager hands the solid model the source at the cells, and the updated
  Lagrangian, total Lagrangian and linear geometry total displacement solid
  models solve the equation once per outer iteration. The tutorial
  `fracture/notchedBarLemaitre` compares the reaction force with the Abaqus
  result of Whelan et al.
- `linearElasticMisesPlasticLemaitreDamage` mechanical constitutive law:
  J2 plasticity coupled to local Lemaitre ductile damage, ported from the
  damage laws of Andrew Whelan. Classic, Malcher and the triaxiality-dependent
  damage denominator of Whelan et al. (2025), crack closure, a triaxiality
  cut-off, a damage threshold and a critical damage, with the return mapping
  and damage solved together, implicitly, at each point. Used at finite
  strain under `logStrain`. `Test-LemaitreDamageMechanicalConstitutiveLaw`
  checks it at a material point, including against the analytical uniaxial
  solution of Doghri.
- `logStrain` mechanical constitutive law: a finite-strain composite that
  drives a small-strain sub-law with the elastic logarithmic strain, by the
  exponential-map return mapping of Eterovic and Bathe and of Simo, ported
  from the logarithmic strain laws of Andrew Whelan. `linearElastic` (Hencky
  elasticity) and `linearElasticMisesPlastic` (finite-strain J2 plasticity)
  can be used as sub-laws, through a new `evaluateElasticPredictor` interface.
  `Test-logStrainMechanicalConstitutiveLaw` checks it at a material point,
  including simple shear against `neoHookeanElasticMisesPlastic`.
- `newtonIcoFluid` has an opt-in time history of the Rhie–Chow pressure
  stabilisation (`RhieChowTimeHistory yes`, OpenFOAM.com with PETSc), for
  which a converged steady solution does not depend on the time step
  (#749). The history uses the same pressure gradient as the residual and is
  written and read for restarts.
- `newtonIcoFluid` can set the gradient of a `fixedGradient` or
  `fixedGradientCorrected` pressure on a wall with fixed velocity from the
  wall-normal momentum equation, `momentumBalanceWallPressure yes;` (default
  `no`, which keeps the given gradient). With `fixedGradientCorrected`,
  `leastSquaresS4f` for `grad(U)` and `grad(p)` and `fixedValueCorrected`
  velocities, this keeps the wall pressure and traction second order on
  non-orthogonal wall cells (#747, #716). The quasi-monolithic coupling of
  #233 needs it on its interface.
- `newtonIcoFluid` applies `fvOptions` momentum sources on OpenFOAM.com
  (#746), per unit mass, in the momentum residual and, with
  `momentumBalanceWallPressure`, in the wall pressure gradient.
- `newtonIcoFluid` retries a failed time step: it restores the old-time state
  and, with `adjustTimeStep`, repeats the step with a smaller time step
  (standalone runs only; within any fluid-solid coupling, two-way or one-way,
  the run stops). With `adjustTimeStep yes`, `stopOnPetscError false`
  retries instead of accepting the step.
- The velocity-based solid models `nonLinearGeometryTotalLagrangianVelocity`
  and `linearGeometryVelocity`, solved with PETSc SNES. The unknown is the
  velocity; the displacement follows from it with the backward (BDF2)
  scheme, and the stress is evaluated at the new time, which is second order
  in time and damps high-frequency modes. The model forms the time
  derivative of the velocity itself, with the coefficients of the
  displacement update and a backward Euler first step, so that the start-up
  is the same on every fork. They work on axisymmetric (wedge) meshes, and
  are the solid models of the quasi-monolithic fluid-solid coupling of #233.
  `nonLinearGeometryTotalLagrangianVelocity` also works with
  `highOrderResidual`; `linearGeometryVelocity` does not, and stops if it is
  set. They need the `backward` scheme for `ddt(U)`, `leastSquaresS4f` for
  `grad(D)`, `grad(DImplicit)` and (with
  `velocityBasedMomentumStabilisation`) `grad(U)`, and `restart yes` to be
  restarted; the run stops otherwise, as it does with `solvePressure`. With
  `restart yes` they write the implicit stiffness (`impK`,
  `interpolate(impK)`) and read it back on a restart (the latter as its
  magnitude), as `nonLinearGeometryTotalLagrangianTotalDisplacement` does,
  so that a
  restarted run solves the same equations as an uninterrupted one. The
  `cantileverVibration` tutorial runs one with `./Allrun velocity`, and its
  regression test checks it against the displacement formulation, checks
  that the first step is a backward Euler step, measures the order of
  accuracy under a ramped load, and checks a parallel run and a restart.
- `nonLinearGeometryTotalLagrangianTotalDisplacement`: the optional
  `tractionPatchSurfaceGradient yes;` takes the tangential rows of the
  displacement gradient on traction patches from the surface gradient over
  the face (`solidModel::correctTractionPatchGradient`), so that the deformed
  area and normal with which the traction is applied are second-order
  accurate (#755). The default is unchanged. On foam-extend it does not
  support processor or cyclic patches (the run stops).
- `meshMotionTotalDisplacement` can be solved with PETSc SNES
  (`solutionAlgorithm PETScSNES`; the segregated corrector loop stays the
  default), with the same residual on the current mesh and the implicit
  stiffness Laplacian as the preconditioner; cell displacement constraints
  are not supported with it, and the run stops if any are given. On a 2-D
  mesh it solves the x and y components, so it stops unless z is the empty
  direction. The experimental `incremental yes;` evaluates the small-strain
  law from the displacement increment of the time step (see the model README
  for its limitations). The `beamInCrossFlow` tutorial runs the SNES form
  with `./Allrun diffusionElasticSnes`.
- The CI can test the current foam-extend-4.1 source, in the new image
  `philippic/foam-extend-4.1-upstream`, which has only the changes that
  `optionalFixes` asks for. The image of the other foam-extend jobs has the
  `v4.1` release with more changes, which hid the crash at the end of a run on
  later builds. The job is started by hand, before a release or to check a
  change: `buildAndRegressionTest.yml` with `versions` set to
  `foam-extend-4.1-upstream`. It also fails if a program ends with a non-zero
  exit code in a test that passes.
- If `S4F_FAILED_RUNS` is set, `solids4Foam::runApplication` and `runParallel`
  record in the file that it names each run that ends with a non-zero exit code.
- Coloured finite-difference Jacobian for the cell-centred PETSc SNES solid
  models (`linearGeometryTotalDisplacement`,
  `nonLinearGeometryTotalLagrangianTotalDisplacement`,
  `nonLinearGeometryUpdatedLagrangian`): `jacobian colouredFiniteDifference;`
  replaces the compact approximate Jacobian by the Jacobian of the residual,
  computed by coloured finite differences on the two-layer stencil. It
  reduces the Krylov iterations for slender, bending solids. The default
  (`jacobian compact`) is unchanged.
- Cardiac elastodynamics benchmark tutorials of Aróstica et al. (2025),
  `tutorials/solids/hyperelasticity/ArosticaEtAl2025`: `benchmark1`, an
  idealised left ventricle (steps 0A, 0B, 1 and the blinded 2A to 2C) on an
  all-hexahedral O-grid mesh, and `benchmark2`, the idealised biventricle on
  the benchmark's tetrahedral mesh and fibres. Both compare the displacement
  of the benchmark points with the participants' published solutions
  (gnuplot). `Allrun` downloads the meshes from the solids4foam website
  (`ArosticaEtAl2025-v1.zip`, kept in a cache shared by both cases) and
  tabulates the time series with the new `makeArosticaTimeSeries` utility.
- The `viscousHolzapfelOgden` mechanical law: an orthotropic
  Holzapfel-Ogden passive myocardium with a smooth fibre-compression switch
  and a viscous term. It returns its volumetric penalty separately, so it can
  be used with the mixed displacement-pressure formulation.
- `electroMechanicalLaw` can take its active tension from a time table,
  `activeTensionSeries`, as the Aróstica et al. (2025) benchmarks do, wrapping
  `viscousHolzapfelOgden`.
- An `ellipsoid` method for the `setFibreField` utility, selected in the new
  optional `system/setFibreFieldDict`: the fibre, sheet and sheet-normal
  fields of a truncated ellipsoid (Aróstica et al. 2025). Without the
  dictionary the utility behaves as before.
- `solids4Foam::downloadFile` in `solids4FoamScripts.sh`: download a
  tutorial's input data once, e.g. from the solids4foam website, and check its
  SHA-256 sum.
- The `backflowStabilisedOutletVelocity` outlet velocity condition applies
  the backflow-stabilised traction of Esmaily Moghadam et al. (2011),
  `sigma & n = rho*beta*min(U & n, 0)*U` (`beta` default 0.2, as in the
  Hessenthaler et al. 2017 benchmark), for outlets with a fixed pressure
  that see backflow. It is zero gradient on outflow faces and works with
  `pimpleFluid` and `newtonIcoFluid`; it assumes laminar flow with a
  constant viscosity and stops with an error otherwise. On OpenFOAM.com and
  OpenFOAM.org it reads `nu` from `transportProperties` in the plain form
  (`nu 1e-06;`) as well as the dimensioned form.
  `cylinderInChannel` gains `./Allrun shortOutlet`, which exercises it.
- The `backflowStabilisedOutletPressure` outlet pressure condition is its
  pressure counterpart: the normal part of the same traction, applied
  through the pressure. The mean outlet pressure is the given `p0`, and each
  face gets `p0 + c - mean(c)` with `c = -beta*min(u_n, 0)^2` (`beta`
  default 0.5, which makes the total pressure uniform over the backflow
  faces). It does not depend on the viscosity or the cell size, needs no
  smoothing and leaves the velocity condition (e.g.
  `pressureInletOutletVelocity`) unchanged; it only removes energy at the
  outlet. It requires a kinematic pressure. `cylinderInChannel` gains
  `./Allrun shortOutlet backflowPressure`, whose regression check requires
  it to reduce the backflow against a fixed outlet pressure.
- A method of manufactured solutions tutorial for transient ALE fluid-solid
  interaction, `tutorials/fluidSolidInteraction/manufacturedSolutionFSI`
  (OpenFOAM.com, with PETSc): a channel flow coupled to a compliant
  neo-Hookean wall, with a closed-form solution that satisfies both interface
  conditions exactly. A tutorial-local library, `libmmsFsi`, supplies the
  fluid and solid momentum sources (`mmsFsiSource`), the exact fluid boundary
  conditions and an error function object; the C++ header of the exact
  solution is generated by the sympy derivation in `derivation/`, which is
  needed only to regenerate it. `Allrun` runs the coarse case with the Aitken
  or Robin-Neumann coupling of `pimpleFluid` and the total Lagrangian solid;
  the opt-in `verification/Allverify` runs the 16 to 64 cell combined
  space-time refinement study and reports the observed orders. The case is
  set up for second order (two PIMPLE outer correctors, `ddtCorr no`, exact
  old-time solid displacements); full second order also needs
  `tractionPatchSurfaceGradient` (#756) and the outlet
  `fluxConsistentPatches` entry (#776). The coarse case is part of
  `tutorials/Alltest-regression`.
- `nonLinearGeometryUpdatedLagrangian`: the option `accumulateStabilisation`
  keeps the momentum stabilisation of the earlier time steps (#991). Without
  it, the stabilisation acts on the displacement of one time step only, so
  results can depend on the size of the step. The option is experimental and
  off by default, and results without it do not change. It makes the model
  stiffer on coarse meshes and can slow down contact cases. See
  `src/solids4FoamModels/solidModels/nonLinGeomUpdatedLagSolid/README.md`.
- `solids/poroelasticity/terzaghiConsolidation` tutorial: one-dimensional
  consolidation of a soil layer with `poroLinearGeometry`. Its regression test
  compares the pore pressure and the displacement with Terzaghi's exact
  solution on two meshes, and checks that the errors fall by a factor of about
  four. It is the first test of the poroelastic solid model against a known
  solution.
- The high-order Jacobian (`highOrderJacobian true`) with more than one
  material: on an internal material interface face both sides' reconstruction
  coefficients are assembled, each with its own cell's stiffness, weighted
  like the interface traction in the residual, with the stabilisation of the
  interface faces, internal and processor, scaled by
  `interfaceStabilisationScaleFactor` as in the residual. A processor
  interface face is assembled from each processor's own side, with its own
  material and weight. `movingLeastSquares` and `cellLeastSquares` (so
  `kExactLeastSquares` and `pointLeastSquares`) provide the neighbour-side
  stencil and coefficients. On `layeredPipe` the high-order Jacobian takes the
  linear iterations of the solve from about 20 to 1, with the same answer;
  with every interface face on a processor boundary it takes 40
  (`movingLeastSquares`) and 45 (`kExactLeastSquares`, `pointLeastSquares`),
  against 46 and 90 with the compact Jacobian. With more than one material,
  `highOrderJacobian true` needs `highOrderResidual true` and a
  reconstruction scheme with the neighbour-side coefficients, and stops
  otherwise.
- Mixed displacement-pressure arms, each with one representative
  stabilisation configuration, in the tutorials. The stabilisation factors
  were tuned for an implicit stiffness of 2*mu; as `impK` is (4/3)*mu, the
  dictionaries hold the momentum factors times 1.5 and the pressure factors
  times 2/3, which gives the same stabilisation:
  - `linearElasticity/cooksMembrane` (`petscSnesPressure`): the nearly
    incompressible membrane (nu = 0.4999), with a verification approach
    against Bijelonja et al. (2006);
  - `hyperelasticity/cooksMembrane` (`petscSnesPressure`), with a plot
    against the Abaqus and deal.II references;
  - `LandEtAl2015/problem1` (`petscPressureQuasiStatic`), which previously
    ran on foam-extend only: one quasi-static load step on the default mesh,
    within the range of the solutions of Land et al. (2015), with a plot
    against them and a regression test;
  - `LandEtAl2015/problem2` (`petscPressureQuasiStatic`), quasi-static as
    published, with a verification variant;
  - `LandEtAl2015/problem3` (`petscSnesPressure`): the published
    configuration, with the analytic fibre definition of the benchmark, a bulk
    modulus of 160 MPa and quasi-static load steps, extracting the deformed
    apices and mid-wall line, with a plot and a regression arm (the first 10
    of the 100 load steps, to keep the test quick). The analytic fibre field,
    evaluated from the ellipsoid parametrisation of the problem definition, is
    set by the case's own `setAnalyticLand2015FibreField` utility (`src`), by
    Aaron Mullen-Hales. The results of the existing `displacement` and
    `pressure` arms are unchanged; their shared settings are now the
    `*.displacement` files.
- Tuned the mixed PETSc preconditioners in the linear Cook membrane and
  Land et al. problems 1 and 3. Land problem 1 uses a coloured
  finite-difference preconditioning matrix with serial PETSc LU. Like the
  other tutorials, the mixed arms build the preconditioning matrix once per
  time step (`snes_lag_jacobian -2`).
- Cook's membrane verification studies now store the per-mesh tip
  displacements of the published references migrated from solid-benchmarks
  (Simo and Armero, César de Sá et al., Areias and Abaqus for the
  elastoplastic case; Zienkiewicz and Taylor and Abaqus for the linear-elastic
  case), list them in the summary and plot them against the sweep. The
  elastoplastic tutorial gains an unstructured triangular-prism Gmsh mesh
  (`./Allrun triangular`), which its study sweeps with `--mesh triangular`.
- The `compressedSpheres` and `twistingHemisphere` READMEs now point to the
  finer meshes of the original benchmarks in the solids4foam website archive,
  instead of the solid-benchmarks repository.
- The `flexibleRiser` fluid-solid interaction tutorial: vortex-induced
  vibration of a tensioned riser, 50 diameters long, in a uniform current at
  Re = 4000, after Section 7.4.3 of Jaiman and Joshi (2021). The tension is
  applied as a prestress, the fluid and solid meshes conform at the riser,
  and the coupling starts once the flow has developed (`couplingStartTime`).
  `plotRiserResponse.gnuplot` plots the response of the riser axis, written
  by `solidPointDisplacementAlongLine`, after Figs. 7.24 to 7.26 of the book.
- The fluid-solid interface passes the interface motion to the fluid mesh
  motion solver through a runtime-selectable *fluid mesh motion coupler*,
  selected from the motion solver or with an optional `fluidMeshMotion`
  sub-dictionary in `fsiProperties`, in place of the fixed list of supported
  solvers in `moveFluidMesh`. Existing cases are unchanged. New couplers
  support displacement-based solvers, e.g. `displacementLaplacian` and
  `displacementSBRStress`, which set the total interface displacement relative
  to the reference points from the current geometry, and the
  `solids4foamSolidModel` solver. Velocity-based solvers are path dependent
  and the interior mesh can drift under periodic motion, which
  `displacementLaplacian` avoids.
- The `meshMotionTotalDisplacement` solid model (OpenFOAM.com) moves a mesh
  owned by another model: it solves quasi-statically for the total
  displacement from the reference points on the current mesh, as
  `displacementLaplacian` does, optionally with current-configuration
  finite-strain kinematics, so the mesh for a given boundary motion does not
  depend on its path, without a copy of the reference mesh. The
  `solids4foamSolidModel` mesh motion solver uses it on the fluid mesh in the
  partitioned couplings, and calculates the `stiffnessScaleFactor` field from
  an optional mesh motion `diffusivity`, on the current mesh before each
  solution. With the other solid models, which the quasi-monolithic coupling
  accepts, the factor is calculated once, from the mesh at construction, and
  written at every write time, so that a restart reads it; the optional
  `updateStiffnessScaleFactor` entry overrides the default. Solid models that
  move their own mesh (the updated Lagrangian ones) are refused. A solid
  model on a mesh owned by another model (`solidModel::sharedMesh()`) does
  not clear the mesh's moving flag or the owner's solver performance records,
  and its `U`, `p`, `rho`, `g`, `rAUf` and `useBoundaryFaceValues_p` fields
  are private to it.
- Ported the `diffusionElastic` and `diffusionHyperElastic` laws, removed
  with the legacy mechanical laws, to the `mechanicalConstitutiveLaw`
  framework, for mesh motion with `solids4foamSolidModel`: `linearElastic`
  and `neoHookeanElastic` with the stiffness scaled by `stiffnessScaleFactor`.
  The `diffusivity` entries move from the law to the `dynamicMeshDict`.
- `beamInCrossFlow`: `./Allrun displacementLaplacian`, `diffusionElastic`
  and `diffusionHyperElastic` select the fluid mesh motion.
- Added the `channelLeaflet` fluid-solid interaction tutorial: a thin
  elastic leaflet, clamped in a 2D channel and wetted on both faces, in a
  pulsatile flow at Re = 200, after the oomph-lib channel-with-leaflet
  problem of Heil and co-workers, with Aitken-relaxed Dirichlet-Neumann
  coupling, the high-order (default) or linear solid and
  radial-basis-function mesh motion. Its opt-in study compares the leaflet
  tip, code to code, with oomph-lib solutions for the same leaflet density,
  generated by a driver shipped with the study: the periodic state of the
  finite-thickness continuum differs from the oomph-lib beam by 1.1-1.8%
  with the high-order solid (3.5-3.6% with the linear solid), against a
  reference precision of 0.2%; the numerical and modelling contributions to
  this code-to-code discrepancy have not been separated. The README records
  what does not yet work: thinning the leaflet does not converge to the beam
  model, refined fluid meshes stall in the coupling, and IQN-ILS and
  Robin-Neumann coupling do not complete the case.
- Added the `pulmonaryArteries` prestressed fluid-solid interaction
  tutorial: pulsatile, shear-thinning blood flow in a patient-specific main
  pulmonary artery and its proximal branches, with one inlet, eleven
  three-element Windkessel outlets and a finite-strain `isotropicFungElastic`
  wall, coupled by the Robin pressure condition (`elasticWallPressure`). The
  prestress of the imaged wall is computed first, in a solid-only case, by
  repeated `solids4Foam` and `updatePrestress` passes (MULF), and applied
  through `Fpre`. The fluid and wall meshes are generated with
  `cartesianMesh` and `extrudeMesh`. The case needs PETSc and
  `cartesianMesh`, and includes a shortened regression test,
  `regressionTest.sh`, run by hand.
- `tutorials/Alltest` runs a case's own `Alltest` script, when it has one, in
  place of its `Allrun`, after the usual one-time-step modifications. This is
  for cases where one run needs the converged results of an earlier run:
  `pulmonaryArteries/Alltest` runs one prestress pass to its end time, and
  then one time step of the fluid-solid interaction case.
- Added the optional `outerCorrAbsoluteTolerance` keyword in `fsiProperties`:
  a fluid-solid coupling step is also converged if the maximum interface point
  residual (the displacement-increment mismatch by default) is below this
  absolute value in metres. It complements `requireAllResidualMeasures`, whose
  relative-reduction measure can be unattainable near a steady state. It is
  disabled by default. The log also notes when the legacy minimum test is
  passed by one residual measure only (#552).
- `solidSpringDashpot` supports the high-order residual of the PETSc SNES
  algorithm with the total Lagrangian model: the spring and dashpot tractions
  are integrated over the face quadrature points, for any of the least-squares
  reconstructions. The high-order Jacobian, and the high-order residual with
  linear geometry, are still refused. The `springSupportedBar` tutorial gains
  `totalLagrangianHighOrder` and `totalLagrangianHighOrderNonuniform` cases,
  checked against exact solutions in serial and on 2 processors.
- `solidSpringDashpot`, a spring-dashpot (Robin) displacement boundary
  condition for elastic supports such as the pericardium or perivascular
  tissue: the traction is proportional to the displacement and the velocity,
  with separate normal and tangential coefficients that act per unit
  reference area. The spring and dashpot are implicit, through
  `solidDirectionMixed` with the exact matrix diagonal, and the linear-geometry
  and total Lagrangian total-displacement models impose the spring-dashpot
  traction on the boundary faces, including in their PETSc SNES residuals.
  The coefficients can be scaled by a weight field. Its README gives the
  formulation, literature values and verification, and the
  `springSupportedBar` tutorial checks it against exact solutions. The
  `cerebralAneurysm` tutorial now uses it to represent the brain tissue and
  cerebrospinal fluid around the arterial wall.
- Added the `BDF` d2dt2 scheme, `default BDF 3;` in `d2dt2Schemes`, which
  applies the backward differentiation formula of order 1 to 6 twice, as the
  `backward` d2dt2 scheme applies BDF2. It requires a constant time-step, and
  it reduces the order during start-up. Only `d2dt2Schemes` needs the entry
  (#502). BDF3 and BDF4 slowly amplify an undamped oscillation, by about 4.5%
  and 0.6% per period at 20 steps per period, and BDF5 and BDF6 amplify modes
  with fewer than about 9 and 7.5 steps per period, so they are not
  recommended for undamped structures, and a warning is printed when an
  order of 3 or above is selected. The `cantileverVibration` tutorial has a
  non-default `bdf3` option that shows the effect.
- Added the `circulationModels` module (`src/circulationModels`): a mesh-free
  lumped-parameter (0D) network of chambers, valves, resistances and
  compliances for the circulatory system, solved with the OpenFOAM ODE solvers
  (`libcirculation0D`), with the `circulationFoam` solver and a
  `circulationPressure` boundary condition and coupler
  (`libcirculationCoupling`) that couple a network to a CFD domain with
  explicit or implicit schemes of order 1 to 4. The tutorials are in
  `tutorials/fluids/circulationModels`. It is currently only available for
  OpenFOAM.com.
- `circulationPressure` has an optional backflow stabilisation,
  `inflowTotalPressure yes;` (default `no`). The network pressure `P` is
  imposed as the area-weighted mean over the patch, and each face gets
  `P + rho*(c - mean(c))` with `c = -0.5*min(u_n, 0)^2`, so the total
  pressure, not the static pressure, is uniform over the faces where fluid
  enters. It is the normal part of the backflow-stabilised traction of
  Esmaily Moghadam et al. (2011) with `beta = 0.5`, applied through the
  pressure, so the velocity condition is unchanged and uniform inflow is left
  alone. The network and the flux it is given are unchanged; at the patch
  the option only removes energy. It is the correction of
  `backflowStabilisedOutletPressure` with `beta = 0.5`, with the network
  pressure as the mean. The `pipeWindkessel` regression test runs it.
- Added the `BDF` ddt scheme, `default BDF 3;` in `ddtSchemes`, which applies
  the backward differentiation formula of order 1 to 6 to `fvm::ddt` and
  `fvc::ddt`, including the `ddtCorr` flux corrections used by the
  pressure-velocity coupling. It reduces the order during start-up. `BDF 1`
  and `BDF 2` support a variable time-step (`adjustTimeStep yes`), with
  `BDF 2` using the same variable-step coefficients as `backward`; orders 3
  and above require a constant time-step, so `adjustTimeStep` cannot be used
  with them. They are also not A-stable, and a warning is printed when one is
  selected. A restart on a static mesh resumes at full order, also from a
  time written after an earlier restart. It is the first-derivative
  counterpart of the `BDF` d2dt2 scheme, for fluids, and is currently only
  available for OpenFOAM.com (#638). `Test-fvcDdt`, run by the
  `decayingTaylorGreenVortex` regression test, checks the start-up order
  ramp, exactness for time polynomials and the observed order of accuracy
  for orders 1 to 6, restart, also twice, and a density or flux without
  stored old-time levels.
- The `BDF` ddt scheme works on moving meshes: the formula is applied to the
  cell integrals with the volumes of the previous steps, which the scheme
  keeps itself (fvMesh stores only two), and its mesh flux is the combination
  of the stored mesh fluxes that satisfies the geometric conservation law
  exactly, reducing to `backward`'s at order 2. The volume history holds the
  volumes each step ended with, also when the mesh moves again after the last
  ddt call of a step (`additionalMeshCorrection`). The mesh-flux history
  starts with the volume history, and the order of the mesh flux, and of the
  ddt terms once the mesh has moved on the step, is limited by its genuine
  old levels, so the conservation law also holds when `meshPhi` is first
  called late. On a moving mesh a restart ramps the order up from Euler
  again. The Robin-Neumann FSI coupling and the FSI wall conditions select
  their form by the names `Euler` and `backward`, so they now stop with a
  fatal error if the fluid ddt, `ddt(U)` or `ddt(rho,U)`, is `BDF`, rather
  than quietly taking their Euler form. `fieldWeights(vf)` returns the
  weights the scheme applies to `vf` on the current step, for code that must
  use the same ones. `newMovingWallVelocity` takes its wall velocity and
  acceleration from these weights, keeping as many old face-centre levels as
  the order needs, so it can be used with `BDF`, e.g. for a prescribed wall
  motion; it stops if only `ddt(rho,U)` is `BDF`. The
  `newMovingWallVelocity` regression test
  (`applications/test/newMovingWallVelocity/case`) checks its velocity and
  acceleration orders with `Euler`, `backward` and `BDF 1` to `4`, and a
  restart on a static mesh. The `bdfDdtMovingMesh` regression test
  (`applications/test/bdfDdtMovingMesh/case`) runs `Test-bdfDdtMovingMesh`,
  which checks the observed orders 1 to 6, the conservation law, the
  agreement of the implicit and explicit forms and exactness for time
  polynomials on a prescribed mesh motion, against the exact rate of change
  of the cell integrals, the conservation law with the mesh moved after the
  last ddt call of each step, with ddt terms evaluated before the mesh moves
  and with `meshPhi` first called late, and the
  weights returned by `fieldWeights`.
- The `BDF` ddt scheme supports a variable time step at every order (#640):
  `adjustTimeStep yes` and a change of `deltaT` on restart can be used with
  `BDF 3` to `6`, which stopped with a fatal error when the step changed.
  Their weights are those of the Lagrange interpolant through the actual time
  levels; a constant step keeps the coefficient table, so its results are
  unchanged. Time records only the current and the previous step, so the
  scheme keeps the sizes of the last six itself and writes them, in ASCII
  and with full precision whatever the `writeFormat` and `writePrecision`,
  to `<time>/uniform/bdfDdtTimeSteps`, so that a restart continues at full
  order with the exact steps, which `uniform/time` rounds to
  `writePrecision` digits; steps older than this record, e.g.
  after a restart from a time written without it, are taken equal to the
  oldest one known. On a moving mesh the mesh flux weights each old mesh flux
  by its own step, so the geometric conservation law also holds with a
  variable step. A warning is printed, at most once per write interval, when
  a step of a formula of order 3 or above is more than the zero-stability
  limit of the order for a constant step ratio times the step before it:
  1.618, 1.280, 1.127 and 1.044 for orders 3 to 6. With
  `adjustTimeStep yes`, the Courant-number control of OpenFOAM's solvers and
  of the solids4foam fluid models lets the step grow by a hard-coded factor
  of up to 1.2 per step, beyond the limits of `BDF 5` and `BDF 6`, so
  `BDF 3` or `BDF 4` is the better choice. `Test-fvcDdt` also checks
  the start-up, exactness and the observed order with a variable step, and
  a `BDF 6` restart with a variable step and a changed `deltaT` in a new
  `Time` and mesh, with an ASCII and a binary `writeFormat` and at
  `writePrecision 3`;
  `Test-bdfDdtMovingMesh -variableStep` checks the observed order,
  exactness, the implicit form and the conservation law with a variable step
  on a moving mesh.
- A method of manufactured solutions tutorial for finite strains,
  `tutorials/solids/hyperelasticity/manufacturedSolution`, with a
  compressible neo-Hookean solid and the total Lagrangian solid model. A
  tutorial-local library, `libneoHookeanManufacturedSolution`, supplies the
  manufactured body force, displacement boundary condition, and error
  function object. The case runs in a `steady` mode, which measures spatial
  convergence under a quasi-static load ramp, and a `dynamic` mode, which
  measures temporal convergence of the `Euler`, `backward`, and `NewmarkBeta`
  schemes on one mesh, with the segregated, PETSc SNES, and high-order
  (`movingLeastSquares` and `kExactLeastSquares`) solution approaches. The
  `NewmarkBeta` scheme is shown to need a zero, or supplied, initial
  acceleration to reach second order. The case is part of
  `tutorials/Alltest-regression`, and an opt-in `verification/` study runs
  both convergence sweeps.
- `nonLinearGeometryTotalLagrangianTotalDisplacement` adds `fvOptions`
  sources, such as a manufactured body force per unit reference volume, to
  the momentum equation of both the segregated and PETSc SNES paths on
  OpenFOAM.com, with the same protected `fvOptionsSource()` hook as the linear
  geometry model for OpenFOAM.org and foam-extend.
- The solid models page documents the `restart` switch: the fields it writes,
  what happens when a run continues from a later time without it, and the
  known restart limitations (#68).
- A documentation page for each `mechanicalConstitutiveLaw`, next to its
  class, giving its entries and defaults, its state, its tangents, whether it
  supports the mixed displacement-pressure formulation, how it differs from
  the removed legacy law, and the tutorials that use it, with an index in the
  material models page. The legacy laws' pages were removed with them.

- The `mechanicalConstitutiveLaw` history, such as the plastic strain, is
  written at each write time as volFields named after the variable
  (`epsilonPEq`, `epsilonP`, `sigmaY` and so on), so that it can be viewed in
  ParaView as the legacy laws' fields could. They cover every material that
  declares the variable and are zero in the others' cells, carry no
  dimensions, and are written, not read: the restart files remain the
  authoritative copy.

- Regression coverage of the `mechanicalConstitutiveLaw` framework in
  `squarePlate`, `cantilever2d`, `thermalCavity`, `curvedBeams` and `3dTube`,
  each held to the answer of the removed legacy model. `curvedBeams` and
  `3dTube` are the first coverage of the `impK` registry lookup that the
  contact penalty models, the cohesive zone models and `elasticWallPressure`
  all depend on.
- The `isotropicFungElastic` mechanical constitutive law: an isotropic
  Fung-type exponential hyperelastic law for soft tissue,
  `W = 0.5*c*(exp(a*tr(Ebar & Ebar)) - 1)` on the isochoric strain plus a
  volumetric penalty, with no fibre direction. It is identical to
  `GuccioneElastic` with `k = c` and `cf = ct = cfs = a`. The
  `LandEtAl2015/problem2` README shows how to run the case with it, which
  reproduces the default Guccione case, and the case's regression test checks
  that the two agree. It is in the `mechanicalConstitutiveLawChecks` law
  checks. It is not the removed legacy
  law of the same name, which was the Demiray law, whose exponent is linear
  in strain: a legacy dictionary, with `c1` and `c2`, stops with an error
  rather than being read as this law (#457).
- `cantilever2d` regression cases for `vertexCentredLinearGeometry`, which no
  regression case ran before, on the PETSc SNES path and a short run of the
  explicit path, which no tutorial exercises.
- Added `tests/precice`, which runs solids4foam's preCICE coupling cases from
  the [preCICE tutorials](https://github.com/precice/tutorials) against the
  current source and checks them against stored reference values. The preCICE
  team's own system tests pin a released solids4foam image, so they cannot
  catch a regression introduced on a branch; this closes that gap. Run by the
  `preCICE coupling test` workflow for pull requests targeting `master`, for
  any pull request labelled `test-precice`, and on request.
- Added `applications/scripts/solids4FoamCheckCaseFileHeaders.sh` and the
  `checkCaseFileHeaders.yml` workflow, which check that every case file with
  the solids4foam banner gives the version set in
  `solids4FoamUpdateCaseFileHeader.sh`. With `-f`, the script rewrites the
  Version lines, and nothing else, which sets a new version at a release. The
  `twistingHemisphere` and `flatEndedRigidIndenter` case files, which still
  gave v2.0, now give v2.4.
- Added six hyperelastic tutorials ported from the `solid-benchmarks`
  repository, each with a README comparing it with its published reference and
  a `regressionTest.sh`: `cantileverVibration`, `cooksMembrane`,
  `compressedSpheres`, `twistingHemisphere`, `rubberSealing` and
  `shallowIroning` (all under `tutorials/solids/hyperelasticity`).
- Added the `membraneRoof` fluid-solid interaction tutorial, ported from the
  `solid-benchmarks` repository: wind flow over a building with a 10 x 10 m,
  0.01 m thick membrane roof, after von Scheven and Ramm (2011). It uses
  IQN-ILS coupling and the built-in expression inlet in place of the compiled
  inlet library, and its README compares the roof-centre deflection
  qualitatively with von Scheven's thesis. It runs with OpenFOAM.com and
  PETSc only, and has a `regressionTest.sh`.
- Added opt-in mesh-convergence verification studies, migrated from
  `solid-benchmarks`, to the linear-elastic and elastoplastic Cook's membrane,
  `sphericalCavity`, `ellipticPlate`, `narrowTmember`, `plateHole`,
  `cantilever2d`, `curvedCantilever`, `curvedBeams`, `idealisedVentricle` and
  `cavityFlexibleBottom` tutorials. Each lives in the tutorial's
  `verification/` directory, is run with `./Allverify`, works on copies under
  the ignored `verification/work/` directory, and is not run by
  `tutorials/Alltest` or `tutorials/Alltest-regression`.
- Added the `immersedBoundary` library (OpenFOAM.com only) with the
  `immersedBoundaryForce` finite volume option for bodies with a prescribed
  motion, given as closed surfaces, in incompressible flow. It works with the
  `pimpleFluid` fluid model and the `pimpleFoam` solver. `method penalty` is
  an implicit volume penalisation weighted by the solid volume fraction,
  which is found from the signed distance to the surface, with a
  penalisation rate in the partially covered cells that does not depend on
  the time step. For static bodies, `method ghostCell` penalises the cells
  whose centre is inside a body, with the velocity of the cells next to the
  fluid extrapolated linearly from an image point in the fluid, so that the
  velocity equals the body velocity on the surface. `method cutLink` (the
  default), for static and moving bodies, penalises the cells whose centre
  is inside a body and, along each cell link cut by the surface, the fluid
  cell next to them (Shortley-Weller), with rates that do not depend on the
  time step
  and vary continuously as the body moves; with the solids4foam
  `pimpleFluid` fluid model, the pressure equation uses the fluid fraction
  of the area of the cut faces (from `cutFaceIso`) and the body flux through
  their solid part, and does not impose continuity in the cells entirely
  inside a body. Its force is the momentum exchange or the traction on
  the surface (new `immersedSurfaceTraction` class). Added the
  `uniformTranslation` and `solidBodyRotation` body motions, deforming bodies
  (the `quadraticBend` and `customProfileBend` motions, and the heart valve
  motions `valveSliceAxis` and `valveMorph`, with the
  `immersedBodyRefinementCells` utility to refine the mesh around the region
  swept by thin bodies, which need about three cells across their
  thickness), and the `cut`
  (exact volume fraction) occupancy. The explicit direct
  forcing of openHFDIB-DEM is available as `method incremental`, for
  comparison. The option is based on the immersed boundary code contributed to
  cardiacFoam by Sairam Pamulaparthi Venkata, itself based on openHFDIB-DEM and
  openHFDIB; see `src/immersedBoundary/README.md` for the provenance. Added the
  `fluids/immersedBoundary/staticCylinderInChannel`,
  `fluids/immersedBoundary/oscillatingCylinderInChannel`,
  `fluids/immersedBoundary/translatingCylinderInChannel`,
  `fluids/immersedBoundary/oscillatingWallStokesLayer`,
  `fluids/immersedBoundary/immersedTaylorCouette`,
  `fluids/immersedBoundary/bendingBeamInChannel` and
  `fluids/immersedBoundary/heartValveInDuct` tutorials, with
  regression tests.
- Added immersed fluid-solid interfaces: in `constant/fsiProperties`, a solid
  interface patch paired with `fluidPatch none;` drives an immersed body of
  the `immersedBoundaryForce` option of the fluid (motion `fsiDriven`), named
  in an `immersedInterfaces` entry with optional `closurePatches` of the
  solid that close its surface. The surface is built from the solid patches
  (extended and capped in the empty direction of a two-dimensional fluid
  mesh), moved in every coupling iteration, and the surface traction of the
  immersed boundary is returned to the solid patch; the momentum exchange
  with the body is logged for comparison. The interface works with the
  Dirichlet-Neumann coupling schemes (`fixedRelaxation`, `Aitken`, `IQNILS`)
  and needs no interface mapping. The bodies of `immersedBoundaryForce` are
  now re-positioned within a time step when their configuration changes, and
  the `surface` entry of a body is optional. The coupling schemes use the new
  `fluidSolidInterface` accessors `nInterfaces()`, `fluidZone(i)`,
  `solidZone(i)`, `fluidInterfaceName(i)` and `fluidZoneTraction(i)`. Added
  the `fluids/immersedBoundary/immersedHronTurekFsi2` tutorial (the
  Turek-Hron FSI2 benchmark with the cylinder and flag immersed in a fixed
  background mesh), with a regression test.
- Added the `fluidSolidInteraction/hessenthalerFsi` tutorial, a validation
  against Phase I (steady inflow) of the Hessenthaler et al. (2017) 3D FSI
  experiment: a buoyant silicone flap in the merging flow of two inlets,
  measured by MRI. The fluid mesh is built with `cartesianMesh` from the
  published surface (split into patches and committed, so the tutorial needs
  no Python), the interface is non-conforming (AMI), and buoyancy is a
  net solid body force. An opt-in `validation/Allvalidate` calibrates the
  shear modulus to the zero-flow deflection and compares the Phase I flap
  centreline and the voxel-averaged MRI velocity with the measurements; the
  CC0 measured data are included. The case has a `regressionTest.sh`.
- Added the `fluids/poiseuilleChannel` tutorial: laminar channel flow driven
  by the `meanVelocityForce` finite volume option, compared with the plane
  Poiseuille solution, with a `regressionTest.sh`.
- Added the `NewmarkBeta` d2dt2 scheme for the cell-centred solid models:
  `NewmarkBeta [beta gamma [alphaM]]`, with the default beta = 1/4 and
  gamma = 1/2, which is the non-dissipative average acceleration method.
  The optional alphaM, with the Bossak relations for beta and gamma, gives
  the Bossak-alpha method, which damps high frequencies and stays
  second-order. The velocity and acceleration are stored as `NewmarkV(D)` and
  `NewmarkA(D)`, which are written, read on restart, and can set the initial
  conditions; otherwise the body starts at rest or in equilibrium. The
  time-step may vary. Only `d2dt2Schemes` needs the entry (#502). An
  optional `"d2dt2\(.*\)" NewmarkBeta;` in `ddtSchemes`, with the same
  coefficients, makes the linear predictor use the Newmark acceleration;
  differing coefficients are a fatal error. The updated Lagrangian solid
  models are not supported.
- The `cantileverVibration` tutorial takes the time scheme as a second
  `Allrun` argument: `bdf2` (default), `newmark`, `bossak`, or `all` to
  compare the three with Abaqus. Its regression test runs all three, checks
  the physical and Bossak-weighted accelerations with `Test-fvcD2dt2`, and
  checks both `ddtSchemes` forms for `NewmarkBeta` and the fatal error for
  mismatched coefficients.
- Added the `collapsibleChannel` fluid-solid interaction tutorial: flow in a
  2D channel with a very light, thin elastic wall that bends and stretches,
  after the oomph-lib collapsible-channel problem of Heil and co-workers,
  with IQN-ILS (default) and Robin-Neumann (`./Allrun robin`) coupling. The
  published wall is massless; a regularising wall density equal to the
  fluid's, which moves the reference by 0.3%, makes the partitioned coupling
  work at every time step and mesh. Its opt-in verification study compares
  the wall displacement with oomph-lib solutions for the same wall,
  generated by a driver shipped with the study: the high-order solid's
  static and coupled errors are below 0.5% on the tutorial mesh (the
  second-order solid's 17%), and with Robin coupling the results converge
  to within 0.5% of oomph-lib under fluid-mesh refinement and at second
  order in time.
- Added the `mokLidDrivenCavity` tutorial (under
  `tutorials/fluidSolidInteraction`): the lid-driven cavity with a flexible
  bottom of Wall and Mok, a strongly coupled partitioned FSI benchmark with a
  1:500 membrane, solved with IQN-ILS coupling and the high-order solid. It has
  a README, a `regressionTest.sh`, and an opt-in `verification/` study
  (`./Allverify`) with mesh, time-step and standard-versus-high-order solid
  sweeps against the published curves of Valdés and Kratos Multiphysics.
- Added the `ringAddedMass` fluid-solid interaction tutorial: the free n = 2
  vibration of an elastic ring in a fluid-filled rigid annulus, whose
  added-mass frequency reduction is known exactly, with IQN-ILS and
  Robin-Neumann coupling variants and a `regressionTest.sh`. Its opt-in
  `verification/` study compares the dry and wet frequencies and their ratio
  with the exact continuum solution for added-to-structural mass ratios of
  0.1, 1 and 10, under mesh and time-step refinement.
- Added an opt-in verification study to the `3dTube` tutorial, which runs the
  pressure-pulse benchmark through a mesh and time-step sweep with the
  partitioned Robin-Neumann or IQN-ILS coupling, compares the point-A wall
  displacement with Tuković et al. (2018) and, using the published first-order
  time discretisation, with Lozovskiy et al. (2019) and Eken (2016), checks
  the pulse-wave speed against a thick-wall estimate, and compares the
  Robin-Neumann and IQN-ILS solutions.
- Added an opt-in verification study to the `HronTurek` tutorial (formerly
  `HronTurekFsi3`), which
  runs the Turek-Hron FSI3 benchmark through a mesh and time-step sweep with
  the partitioned IQN-ILS or Robin-Neumann coupling and compares the periodic
  point-A displacement, drag and lift (mean, amplitude and frequency) with the
  published values and time history of Turek and Hron (2006). A `coupling`
  study compares the Robin-Neumann and IQN-ILS results and checks the Robin
  convergence criteria. The tutorial's `Allrun` gained a `robin` option that
  runs the Robin-Neumann variant of the case. A `--benchmark fsi1` option runs
  the steady FSI1 benchmark instead, with a mesh study against the Featflow
  values and an informative steady Robin-Neumann versus IQN-ILS comparison.
  A `--benchmark fsi2` option runs the periodic, large-deformation FSI2
  benchmark through the same mesh study against the Featflow FSI2 values and
  history.
- Added the `blobInTreacle` fluid-solid interaction tutorial, the
  temporal-accuracy case of Liu, Jaiman and Gurugubelli (2014): a linear
  elastic half cylinder in a ramped, highly viscous channel flow, with equal
  fluid and solid densities, solved with partitioned IQN-ILS coupling. It has a
  `regressionTest.sh` and an opt-in `verification/` study: a mesh study against
  the steady solution and interface shape of the authors' preprint, and a
  time-step study that checks second-order temporal accuracy.
- Added the `womersleyTube` fluid-solid interaction tutorial: pulsatile
  (Womersley) flow in an elastic tube, driven at both ends by the exact
  travelling-wave solution so that nothing reflects, with a
  `regressionTest.sh` and an opt-in verification study. The study compares the
  velocity profile, the flow rate, the wall displacement and the complex wave
  number with the exact linear solution for a thick elastic wall, under mesh
  and time-step refinement, and compares the IQN-ILS and Robin-Neumann
  couplings. The tube ends use `fluxConsistentPatches` (below), and the
  old-time solid displacements carry exact boundary values; the time-step
  study runs 50/100/200/400 steps per period.
- The `womersleyTube` tutorial has an optional interface-traction
  diagnostic, `verification/traction/AllverifyTraction`. It records the
  pressure, the transferred viscous traction, the momentum equation's wall
  flux and the traction applied to the solid, and compares their
  wave-projected first harmonics with the exact solution under mesh,
  time-step, amplitude and coupling-tolerance refinement. It needs python3
  with numpy and does not change the tutorial defaults.
- `pimpleFluid` (OpenFOAM.com) has an opt-in PIMPLE entry,
  `fluxConsistentPatches (<patches>);`, for patches that fix the pressure and
  whose velocity condition fixes the boundary value, such as a mixed
  condition imposing an exact normal gradient. On such a patch the pressure
  equation otherwise gives an end flux that differs from the boundary
  velocity flux by a term proportional to the time-step, which limits a
  fixed-mesh time-step study to first order; with the entry the flux is
  consistent to O(Δt h). It is empty by default, so no other case changes.
- Added the `layeredPipeShear` tutorial (under `solids/multiMaterial`): the
  bi-material thick-walled cylinder of `layeredPipe` with a fixed bore and a
  tangential traction on its outer surface, after Tuković, Ivanković and
  Karač (2013). `./Allrun <E2/E1>` selects the ratio of the Young's moduli,
  `./Allrun petscSnes` the PETSc SNES solution algorithm in place of the
  segregated one and `./Allrun parallel` a run on two processors; the shear
  stress and the circumferential displacement are plotted against the
  analytical solution. The traction is written for each face of the outer
  surface by a case-local `writeTangentialTraction` utility. It has a
  `regressionTest.sh`.
- Added the `multiMaterialPlate` tutorial (under `solids/multiMaterial`): the
  free-edge stress singularity in a plate of two materials bonded through a
  thin mid-layer of a third, after Tuković, Ivanković and Karač (2013).
  `./Allrun <h/W>` selects the mid-layer thickness, including the bi-material
  plate with no mid-layer, `./Allrun petscSnes` the PETSc SNES solution
  algorithm in place of the segregated one, `./Allrun parallel` a run on two
  processors, and the normal stress along the interfaces is plotted against
  the analytical order of the singularity. It has a `regressionTest.sh` and an
  opt-in `verification/` study: the four thicknesses against the digitised
  boundary element results of Ioka et al. (2007), and a mesh study of the
  stress along the interfaces.

### Changed

- The mixed displacement-pressure formulation of Aróstica benchmark 2 can
  run in parallel. The tutorial uses matrix-free FGMRES, Eisenstat–Walker
  forcing and a Schur split with BoomerAMG for displacement.
  It has a `regressionTest.sh`, which runs the first five time steps in serial
  and on two processors. The CI images with Gmsh now also hold `unzip`, without which
  both Aróstica benchmarks were skipped in the CI.
- The tutorials that lag the preconditioner (`snes_lag_preconditioner -2`) now
  also lag its matrix (`snes_lag_jacobian -2`). The matrix is then assembled
  once per nonlinear solve, like the preconditioner, and not at every Newton
  iteration, where it was not used. The monolithic FSI tutorials lagged
  neither; they now lag both, in the `UpU` solver of
  `system/fvSolution.monolithic` (`3dTube` already did). The Newton operator
  remains matrix-free (`snes_mf_operator`). The tested solid cases gave
  identical results. The `newtonIcoFluid` and monolithic FSI regression checks
  passed. Cases with an expensive matrix assembly gain the most:
  `cylinderInChannel` with `newtonIcoFluid` and the monolithic
  `collapsibleChannel` and `mokLidDrivenCavity` run about 15 % faster.
- `src/solids4FoamModels/materialModels` is removed. The thermal model moves,
  unchanged, to `src/solids4FoamModels/thermalModel`; downstream code that
  includes its headers through `lnInclude` is not affected. The material
  models page (the `constant/mechanicalProperties` user guide) moves to
  `mechanicalConstitutiveLaw/mechanicalConstitutiveLaws/README.md`, next to
  the law pages, and the `constant/thermalProperties` documentation moves to
  `src/solids4FoamModels/README.md`.
- `RBFMeshMotionSolver` blends the interpolation error at the moving and fixed
  patch points into the nearby points, by default, which changes the results
  of existing cases that use it. The coarsened interpolation misses the
  prescribed motion between its control points, and thin cells next to the
  patches could fold. The error is added in full within `innerDistance` of the
  patches and falls smoothly to zero at `outerDistance`; by default these are
  2 and 20 times the mean moving patch face size. `errorBlending no;` restores
  the previous behaviour, and an `errorBlending` dictionary sets the
  distances. `perpendicularFlap`, `TurekHron2006` and `channelLeaflet` change
  little (the `channelLeaflet` tip displacement by up to 2.7e-4; its
  regression references are updated, and its test checks that the blending is
  applied) (#823).
- `decayingTaylorGreenVortex` tutorial: the Newton solver sets the
  differencing parameter of the matrix-free product with `mat_mffd_err 1e-6`
  and preconditions the pressure block with hypre BoomerAMG instead of
  ASM/ILU(3), the settings its high-order verification already used. The
  case now needs PETSc built with hypre, and skips without it.
- `TurekHron2006` uses a coarse level-0 member of the Gmsh fluid mesh family
  of the verification study (27 610 cells, stored gzipped in
  `constant/fluid/polyMesh.orig` and copied by `Allrun`, so Gmsh is not
  needed to run the tutorial) in place of its block-structured fluid meshes,
  which are removed, and the two-block solid plate of the study. On
  OpenFOAM.com with PETSc the fluid mesh follows the plate with the
  pseudo-solid `meshMotionTotalDisplacement` motion; elsewhere it keeps
  `velocityLaplacian`, which supports only the short regression run, not
  full FSI2 or FSI3 runs. The tutorial no longer runs on foam-extend, whose
  results differ from those of OpenFOAM.com and OpenFOAM.org by more than
  the regression tolerances (#871); its foam-extend-only regression
  references are removed. The regression test now couples from `t = 0`
  with the inflow ramped up over its 100 steps, and its OpenFOAM.com
  references change (tip `u_y` `-1.43503e-4 m`, force on the plate and
  cylinder `Fx 7.55377 N` and `Fy -0.0479641 N`). The verification driver
  drops the block-structured FSI1, FSI2, FSI3 and coupling studies and the
  `--mesh-family` option; their recorded results are kept in the
  verification README for reference.
- The finite area condition `freeEdgeDisplacement` of the `kirchhoffPlate`
  solid model is rewritten. It was unfinished and no tutorial used it: it
  incremented the edge slope from the edge value of `M`. It now sets the
  slope from the rotation of the adjacent cell and the normal curvature
  `nu/(1 - nu) M/D` of that cell, with a non-orthogonal correction and a
  corner treatment, and it must be paired with `freeEdgeMoment` for `M`.
  It stops with an error in parallel runs, where it used to run. Cases that
  use it give different results.
- `clampedMoment` and `freeEdgeDisplacement` take the solid model from the
  mesh that the finite area mesh is built on, instead of looking for a mesh
  named `solid` or `region0`, so they also work for other region names.
- Mixed displacement-pressure solids (`solvePressure` with
  `linearGeometryTotalDisplacement` and
  `nonLinearGeometryTotalLagrangianTotalDisplacement`): the mixed PETSc
  system is now always scaled. The pressure unknown is stored as p/s and the
  pressure rows are multiplied by s, the volume average of the implicit
  stiffness `impK` (the laws' deviatoric scalar tangent), based on the
  scaling of Philip Cardiff and Chanikya Valeti (#627). The converged
  solution is unchanged, but the SNES residual norm changes for existing
  mixed cases, so `snes_atol`, and `snes_rtol` where the initial pressure
  residual dominates, may need retuning. Without the scaling the linear
  solves of the `manufacturedSolution` mixed case fail on refined meshes.
  One scale serves the whole mesh, and a warning is printed when `impK`
  varies by more than a factor of two, e.g. between materials.
- The moment sum `MVf` written by the `kirchhoffPlate` solid model for
  visualisation has the dimensions of a moment per unit length,
  `[1 1 -2 0 0 0 0]`; it was written with `[1 -3 -2 0 0 0 0]`.
- The inertia term of the `kirchhoffPlate` solid model takes the old velocity
  over the previous time step, also in the first time step after a restart.
  It used the current time step, which gave a wrong acceleration after the
  time step changed. Runs with a constant time step, and with the
  `steadyState` scheme, are unchanged. The segregated solver stops with an
  error if the `ddt(w)` and `ddt(w_0)` schemes differ.
- `kirchhoffPlate` checks the convergence of `M` and `w` with the same `rTol`,
  `aTol` and `sTol` criteria as the total displacement solid models, each
  field on its own, in the segregated loop and in the coupled solver (#606).
  `solutionTolerance` and `alternativeTolerance` are no longer read by this
  model, and a case that still sets them stops with an error naming the new
  entries. Its tutorials use `rTol`.
- `newtonIcoFluid` no longer re-evaluates its cached viscous fields (`grad(U)`,
  the transpose stress and its divergence, the viscous Laplacian and
  `ddt(U)`) every time a residual unpacks the solution. The cache decides
  itself: it compares the velocity, the mesh points, the time index and the
  time step, and for a new iterate also the flux and the boundary `snGrad` of
  the velocity, which a condition such as `newMovingWallVelocity` evaluates
  with the registered `grad(U)`. In the quasi-monolithic coupling the fluid
  residual then reuses the evaluation made for the interface pressure
  gradient at the same state, which halves the viscous-field evaluations per
  residual when no velocity condition reads `grad(U)`. Results are unchanged
  (#854).
- `generalisedEvenOrderLaplacian` stabilisation: a negative `laplacianPower`
  is now a fatal error (#702).
- The `solidPointDisplacementAlongLine` function object now runs in
  parallel, sorts the points by their distance from `startPoint`, and writes
  one row each time it writes: the time, then `Dx Dy Dz` at each point in
  turn, with the point coordinates in the file header. With OpenFOAM it
  writes in `write()`, so `writeControl` and `writeInterval` set how often.
  Before, it stopped in parallel, wrote every time-step whatever
  `writeControl` was, and wrote one line per point
  (`PointID PointCoord Dx Dy Dz magD`) with no time, so files written by
  earlier versions have another format.
- The `3dTube` tutorial meshes give the wall vertices and arc points to 15
  significant digits instead of four, so the fluid wall and the inner wall of
  the solid coincide to round-off on every refinement level. With four digits
  they were up to 1e-6 m apart, more than the `directMap` matching tolerance
  on verification level 3, where the quasi-monolithic variant stopped at
  start-up; it now starts there. The wall moves by at most 1e-6 m (0.02% of the
  radius). The regression references were recorded again with OpenFOAM v2512.
  The meshes change the regression results by at most 2e-4 (relative); the
  partitioned references had also drifted from the current solver's answers,
  by up to 1.7%, within their tolerances. The final displacement reference is
  the middle of the fork spread, which is now 0.7%.
- `thermalSolid` checks the convergence of its heat equation with the same
  `rTol`, `aTol` and `sTol` criteria as the total displacement solid models
  (#606). `solutionTolerance`, `alternativeTolerance` and
  `absoluteTemperatureTolerance` are no longer read by this model, and a case
  that still sets them stops with an error naming the new entries. The
  `thermalCavity` and `flowOverHeatedPlate` tutorials use `rTol`.
- The high-order Jacobian (`highOrderJacobian true`) is assembled faster. The
  gradient coefficients of the quadrature points of an internal face are
  summed, multiplied by the quadrature weights, before the matrix blocks are
  calculated, so that each block is calculated and inserted once per face
  instead of once per quadrature point. The Jacobian changes only at the
  round-off level. On a steady neo-Hookean manufactured solution on 30x30x30
  hexahedra with `polynomialOrder 3` and `pointLeastSquares`, the insertion of
  the internal-face contributions takes 29 s instead of 134 s, and the
  nonlinear solution 151 s instead of 256 s.
- The gradients at the face quadrature points of the high-order
  least-squares reconstructions (`kExactLeastSquares`, `pointLeastSquares`
  and `movingLeastSquares`) gather the stencil values once per internal face,
  instead of looking each one up again for every quadrature point of the
  face. The sums are taken in the same order, so the results are identical.
  On a steady neo-Hookean manufactured solution on 30x30x30 hexahedra with
  `polynomialOrder 3`, the nonlinear solution takes 84 s instead of 127 s
  with `pointLeastSquares` and 74 s instead of 110 s with
  `movingLeastSquares`.
- `kExactLeastSquares` and `pointLeastSquares` evaluate the gradients at the
  internal-face and processor-face quadrature points from the derivatives of
  the owner and neighbour cell reconstructions at their cell centres, which
  are computed once per cell. Before, they were evaluated from coefficients
  stored over the merged owner and neighbour stencils of every internal face.
  The gradients are the same up to round-off, so results change only at the
  round-off level. The internal-face coefficients are now built only for the
  implicit high-order operators (`highOrderJacobian`): on a steady neo-Hookean
  manufactured solution on 30x30x30 hexahedra with `polynomialOrder 3` and
  `pointLeastSquares`, the nonlinear solution takes 52 s instead of 83 s, and
  the peak memory is 1.4 GB instead of 3.0 GB.
- The matrix-free PETSc SNES options of the `wobblyNewton` and
  `LandEtAl2015/problem2` tutorials (`petscOptions.mf.hypre`,
  `petscOptions.hypre`) use GMRES with a restart of 100 and an inexact Newton
  step (`-ksp_rtol 1e-3`) instead of `lgmres` at its defaults. The answers are
  unchanged; Krylov iterations fall by 19-39% and run times by 6-20%.
- `thermalLinGeomSolid` checks the convergence of its temperature and
  displacement with the same `rTol`, `aTol` and `sTol` criteria as the total
  displacement solid models, each field on its own (#606).
  `solutionTolerance`, `alternativeTolerance` and
  `absoluteTemperatureTolerance` are no longer read by this model, and a case
  that still sets them stops with an error naming the new entries. Its
  tutorials (`hotCylinder`, `hotTJunction`, `heatedPlatePlaneStress`,
  `hotSphere`, `slabCooling`) use `rTol`. The stress is now also updated after
  the temperature solve, so the displacement equation sees the thermal load in
  the same iteration; without this, the new check stopped
  `heatedPlatePlaneStress` after one iteration with `D = 0`. The `hotSphere`
  and `hotTJunction` regression references were re-recorded: the old check
  stopped early, and the old code converged tightly gives the new answers.
- `nonLinGeomUpdatedLagSolid` checks the convergence of its segregated loop
  with the same `rTol`, `aTol` and `sTol` criteria as the total displacement
  solid models (#606). `solutionTolerance` and `alternativeTolerance` are no
  longer read by this model, and a case that still sets them stops with an
  error naming the new entries, or the PETSc options with `PETScSNES`. A case
  that sets neither now runs with the defaults `rTol 1e-06`, `aTol 1e-50`
  and `sTol 1e-10`, rather than
  `solutionTolerance 1e-06` and `alternativeTolerance 1e-07`. Its tutorials
  set `aTol` and `sTol` to their former `solutionTolerance` and
  `alternativeTolerance`; the eight that run on OpenFOAM.com need 0.80 to
  1.00 times the correctors they needed before.
  `rTol` does not suit them: the residual of these elastoplastic cases stops
  falling well above `rTol` times the first one, and they needed up to eight
  times more correctors with it. The hyperelastic `cylinderCrush` sets
  `rTol 1e-12`, `aTol 1e-8` and `sTol 1e-7`: with the default `rTol`, its
  steps stopped before the displacement increment converged, and its force
  was 1.6% too small. Its regression test now converges the comparison run
  tightly and has a re-recorded reference. The old reference, from the
  removed legacy `mechanicalModel` (largest and mean displacement component
  magnitude 0.0066666666744038 and 0.00116545530838457 m), was 1.3e-5 of
  the largest displacement short of the converged solution, more than the
  test's tolerance of 1e-6. The updated Lagrangian variants of
  `rigidRotation` set `rTol` and `sTol` to 1e-12. A time step that reaches
  `nCorrectors` now stops the run unless `stopOnError no` is set; before,
  the run went on with a warning. `cylinderCrush` (both), `neckingBar`,
  `pipeCrush`, `shallowIroning` and `upsetBillet` set `stopOnError no`,
  because some of their steps reach `nCorrectors`. With
  this model, `residualFile` no longer writes anything to `residual.dat`.
- `coupledPressureDisplacementSolid` reads its convergence tolerance from
  `sTol` instead of `solutionTolerance` (#606). How it is used is unchanged:
  the corrector loop stops when the largest change in `DD`, relative to the
  largest `DD`, falls below `sTol` times the largest value it has had in the
  time step, or below `sTol` when that value is less than one. The default is
  still 1e-06. This model does not use `rTol`, `aTol`, `divTol` or
  `stopOnError` (#521). `solutionTolerance` and `alternativeTolerance` (which
  the model never used) are no longer read, and a case that still sets them
  stops with an error naming `sTol`. Its tutorials set `sTol` to their former
  `solutionTolerance`, so their results are unchanged.
- `linGeomTotalDispSolid` and `nonLinGeomTotalLagTotalDispSolid` stop with an
  error when a case sets `solutionTolerance` or `alternativeTolerance`, with
  every `solutionAlgorithm` (#606). The error asks for them to be removed and
  says what controls convergence instead: `rTol`, `aTol` and `sTol` with
  `implicitSegregated`, and the PETSc options with `PETScSNES`; `explicit`
  has no tolerances. Their segregated loop checks convergence with `rTol`,
  `aTol` and `sTol` and did not read the older entries, so a case that set
  only those ran with the defaults. The tutorials that still set them no
  longer do, which changes no results. The segregated total Lagrangian
  `rigidRotation` cases, which matched the old and new names with a regular
  expression, set `sTol` and `rTol` directly, with the same values.
- `tutorials/Alltest-regression -j` now runs one case per core, as intended:
  it counted the cores with `nproc`, which honours `OMP_NUM_THREADS=1`, so
  the CI ran the cases one at a time. The known slow cases now start first,
  and a case that runs MPI processes takes one job slot per process. The new
  `-list` option prints the cases, and the new `tutorials/Alltest
  -skip-regression-cases` option skips those whose regression test runs their
  `Allrun`, for a job that runs both. The CI regression jobs use these, and
  the CI builds OpenFOAM-v2512, v2412 and v2312 only for pull requests
  labelled `test-openfoamv2512`, `test-openfoamv2412` or `test-openfoamv2312`,
  for pull requests into master, and when run manually. Every pull request is
  built and tested on OpenFOAM-v2612.
- The workflow `buildAndRegressionTest.yml` has the option `all supported
  versions` for manual runs, which also runs the regression tests on
  OpenFOAM-v2606, v2512, v2412 and v2312. `docker-base-images.yml` builds images
  with Gmsh and `unzip` for v2412 and v2312, and can build only the Gmsh layer
  of the other versions.
- The new top-level `Alltest` is the single test driver. By default, it runs
  the regression tests and the one-time-step smoke test of the other
  tutorials, skipping, as `-skip-regression-cases` does, the cases whose
  regression test runs their `Allrun`, so each `Allrun` runs once;
  `--smoke-tests` and `--regression-only` run one kind, and `-j`, `-list` and
  `-help` work as before. The smoke tests now run concurrently too, through
  the same scheduler as the regression tests, on all cores by default; cases
  that share files in a common parent directory, such as the
  `ArosticaEtAl2025` benchmarks, run one after another.
  `tutorials/Alltest` and `tutorials/Alltest-regression` call it with
  `--smoke-tests` and `--regression-only`, and hold no list of their own. The
  CI regression jobs run `./Alltest` in one step.
- `Alltest` reports a test that cannot run in the current environment as
  `SKIP`, with its reason, and not as passed. The summary counts the passed,
  skipped and failed tests, and lists the skipped and partly skipped ones. A
  smoke test also fails if it calls a missing command without declaring it, or
  runs no application. Only failures change the exit status.
- `pimpleFluid` (OpenFOAM.com) `fluxConsistentPatches` also accepts
  fixed-pressure patches with a `fixedGradient` velocity condition, or one
  derived from it, such as `uniformFixedGradient`. There the boundary flux
  was that of the boundary-cell velocity, an O(h) flux error that the
  pressure equation turned into an O(h²/Δt) pressure error in the boundary
  cells (first order with Δt ∝ h, and growing as Δt falls). The added
  increment is taken from the current gradient, so it also holds without a
  momentum predictor. Other velocity conditions that do not fix the value,
  e.g. `inletOutlet`, are rejected. In the manufactured-solution FSI case,
  the outlet layer goes and the fluid velocity and pressure converge at
  second order (#750). A new tutorial, `fluids/stagnationPointFlow`, checks
  it against an exact unsteady solution. Patches not listed are unchanged.
- `poroLinGeomSolid` checks the convergence of its pore pressure and
  displacement with the same `rTol`, `aTol` and `sTol` criteria as the total
  displacement solid models, each field on its own (#606). Each residual is
  measured against the largest one of the earlier iterations in the time step,
  because a field can have no residual in the first iteration, before the
  other field's update reaches it; a residual that grows by `divTol` over that
  stops the run. `solutionTolerance` and `alternativeTolerance` are no longer
  read by this model, and a case that still sets them stops with an error
  naming the new entries. Its tutorials (`stripFooting`, `rodAndSeabed`,
  `suctionCaission`) use `rTol`.
- `suctionCaission`: every time step now converges, and the case stops if one
  does not, for the same reasons as `stripFooting`. The full run takes about 22
  minutes. The displacement gradient uses `leastSquaresS4f`, as in the other
  tutorials. The maximum and mean magnitudes of the displacement and the pore
  pressure at 1 s now agree to 4e-5 between OpenFOAM and foam-extend, where the
  largest pore pressure differed by 28%. Cell by cell, the pore pressure
  differs by up to 29 Pa, 4.7e-4 of the largest value. The regression test runs
  the first two time steps and is now part of `Alltest` (#844, #938).
- `stripFooting`: every time step now converges, to the full load, and the case
  stops if one does not (`stopOnError yes`). It allowed 1000 correctors per
  time step, stopped at that limit in every step on OpenFOAM, and went on with
  a warning. The convergence comes from the corrected
  `linearElasticMohrCoulombPlastic` (#936) and from removing the
  under-relaxation of the equations. For `D`, `fvMatrix::relax` slows down the
  displacement components that a symmetry or `fixedDisplacementZeroShear`
  patch leaves free. The run takes about 80 s. The largest
  displacement at the end is 0.113 m instead of 0.046 m, and the three forks now
  agree to 1e-7, where they differed by 2.8% (#844, #925).
- The cell condition-number field written by the high-order schemes with
  `calcConditionNumber true` is now named after the scheme,
  `kExactLeastSquaresCellConditionNumber` or
  `pointLeastSquaresCellConditionNumber`, in place of
  `kExactCellConditionNumber`.
- `mokLidDrivenCavity`: the non-final PIMPLE outer correctors are now
  under-relaxed (p 0.3, U 0.7) and repeated, up to 30 times, until the
  residualControl tolerances are met (p 1e-4, U 1e-6); the final corrector is
  not relaxed. Before, four unrelaxed outer correctors were used,
  with which IQN-ILS stagnated above its tolerance in some time steps on
  several meshes of the verification study when `requireAllResidualMeasures`
  was set. The midpoint peak, trough and mean of the tutorial change by at
  most 0.21%; the regression references and the recorded verification results
  are updated.
- `newtonIcoFluid`, also in standalone runs:
  - the momentum residual includes the transpose part of the viscous
    stress, `div(nuEff*dev2(T(grad(U))))`, as in `pimpleFluid`; on walls with
    fixed velocity its value is taken from a least-squares surface gradient
    of the wall velocity;
  - the continuity residual uses the convecting face flux
    `interpolate(U) & Sf` instead of `fvc::div(U)`, so the `div(U)` scheme is
    no longer used; with a different `interpolate(U)` scheme the convecting
    flux was not divergence-free, which damped vortex shedding;
  - the pressure-reference residual is `pRefValue - p[pRefCell]`;
  - the Rhie–Chow coefficient `rAUf` of the residual is taken from a
    momentum operator whose `div(phi,U)` uses the `jacobian-div(phi,U)`
    scheme, as in the Jacobian, instead of the `div(phi,U)` scheme;
  - a momentum stabilisation set in `stabilisation/momentum` is applied in
    the residual; it was ignored in standalone runs (the default
    `scaleFactor` is 0, so cases that do not set it are unchanged);
  - the Jacobian contains the segregated upwind `fvm::div(phi,U)`, inserted
    by the model; the Newton tensor terms of `div(phi,U)` are added with the
    new `addNewtonDivPhiU`. The Rhie–Chow
    part of the pressure block has no contribution from non-coupled
    boundary faces, where the residual's face flux is zero. With
    `-snes_mf_operator` the Jacobian changes alter iteration counts, not the
    converged solution;
  - with `leastSquaresS4f`, the boundary values of `grad(p)` and `grad(U)`
    are corrected to the boundary conditions, so the Rhie–Chow flux on
    non-coupled patches, the momentum stabilisation and the viscous patch
    force change;
  - the viscous patch force is `nuEff*snGrad(U)` plus the wall value of the
    transpose stress, taken from a least-squares fit of the velocity on
    every `fixedValue` velocity patch (inlets included), instead of
    `n & -devReff`, so FSI tractions and force outputs change;
  - a `div((nuEff*dev2(T(grad(U)))))` entry is needed in `divSchemes`;
  - the wall face flux is set to zero only on a moving mesh, the Jacobian
    relaxation is applied after `div(phi,U)` is added, `p[pRefCell]` is no
    longer overwritten in the residual, and the
    `formResidual(f, x, solidModel)` overload is removed;
  - `fixedGradientCorrected` on a momentum-balance wall needs
    `leastSquaresS4f` for `grad(p)`, and the run stops otherwise;
  - without `adjustTimeStep`, `stopOnPetscError false` accepts a
    non-converged step.
  The `cylinderInChannel` Newton regression bands change accordingly.
- `foamPetscMeshAssembly` (used by every PETSc SNES model):
  - the assembly operators take a `scale` factor instead of `flipSign`
    (defaults unchanged; passing a `bool` is a compile error, in the helper
    and in the assembly, as it would be converted silently);
    `InsertFvmDivPhiUIntoPETScMatrix` no longer inserts the segregated
    `fvm::div(phi,U)` itself, the caller does;
  - `initialiseJacobian` can preallocate the neighbours of the neighbours of
    each cell (`wideStencil`), for the pressure stabilisation of
    `newtonIcoFluid`, which uses it (about 3.5 times the Jacobian memory on a
    hexahedral mesh); the solid models keep the compact stencil;
  - the Jacobian of the least-squares pressure gradient uses the owner-cell
    coefficient across processor boundaries and the boundary condition's
    value coefficients on boundary faces, and the divergence Jacobian is
    assembled across processor boundaries;
  - new `InsertFvcDivGradInterpolateIntoPETScMatrix`, which inserts nothing
    on non-coupled boundary faces (there the boundary normal gradient is the
    boundary snGrad, so the Rhie–Chow face flux is zero); on processor faces
    it omits the neighbour-side part and `InsertFvmDivPhiUIntoPETScMatrix`
    omits the Newton tensor terms (Jacobian approximations; with
    `-snes_mf_operator` they change iteration counts only).
- `foamPetscSnesSolver`: the PETSc options are read on the first solve
  rather than at construction; `solve(true)` returns the negative SNES
  converged reason for `SNES_DIVERGED_FUNCTION_DOMAIN` too (it returned 0);
  the solver can reset its retry state (`resetSnesSolverState`);
  `-pc_physics_type operator` preconditions with the assembled matrix
  instead of the model; and the residual callback restores the solution and
  residual arrays before it returns after a residual error, as SNES may
  reuse the vectors.
- `fixedValueCorrected` keeps its `nonOrthogonalCorrections` setting when it
  is copied or mapped.
- The mixed displacement-pressure formulation of the Aróstica benchmark 1
  tutorial can run in parallel (`./Allrun step1 pressure parallel`). Its README
  shows how the results depend on the mesh, with a reference solution.
- `meshMotionTotalDisplacement` accepts only the `implicitSegregated` and
  `PETScSNES` solution algorithms. The keyword was ignored before, so a case
  that sets `solutionAlgorithm PETScSNES` for it now uses PETSc SNES.
- In parallel, the processor copies of a constrained point displacement
  (`pointD`) are synchronised (`solidModel`, OpenFOAM.com and OpenFOAM.org):
  where a processor boundary meets the edge of a fixed-value or symmetry
  patch, a processor that holds none of the patch's faces at a point kept the
  value interpolated from the cells, so the copies differed and a mesh moved
  with the field no longer matched across the processor boundary. Every copy
  now takes the value of a serial run: the fixed value where any copy has
  one, otherwise the value of a copy on a symmetry plane, with the
  components of every symmetry plane through the point set to zero. Results
  of parallel solid and FSI runs can change at such points; the new test case
  `applications/test/parallelPointDisplacement` checks it.
- The fluid model's `U` and `p` take back their names in the registry from a
  mesh-motion solid model that read the same files first on a restart
  (`fluidModel`), so that function objects and boundary conditions find the
  fluid's fields and the fluid's `U` is written. This is a safeguard: a solid
  model on the fluid mesh creates these fields unregistered.
- Files based on code from OpenFOAM, foam-extend or petsc4Foam say so again in
  their headers, with the original file and its copyright notice, which earlier
  header updates had removed. `solids4FoamChangeCopyright.sh` no longer removes
  a copyright notice: it stops and leaves the file unchanged (see "Code from
  other projects" in `CONTRIBUTING.md`).
- `solids4FoamScripts.sh` is now under GPL-3.0-or-later instead of LGPL-3.0, as
  it contains functions from OpenFOAM. `solids4Foam::removeEmptyDirs` is
  rewritten, and keeps files and directories whose names are not times, such as
  `0.orig`.
- The header `pointInNonConvexCell.H` is removed. Its `pointInNonConvexCell`
  was unused, and its test for a point in the tetrahedra of a cell, used by the
  dual mesh on foam-extend, is rewritten in `dualMeshToMeshMap.C`.
- The `meshObjectBase.H` optional fix is only for the `v4.1` release of
  foam-extend-4.1 (October 2019). Without it, cases with topological mesh
  changes, such as `crackingBeams`, can stop there with a segmentation fault at
  the first change of the mesh. `Allcheck` and `Allreplace` leave later
  foam-extend-4.1 builds alone, as these do not need the file for correct
  results: the fault at the end of a run, for which v2.4 asked for it, no longer
  occurs in the `solids4Foam` solver (see Fixed). Utilities of foam-extend
  itself, such as `sample`, can still end with this fault there, after they have
  written their results. If a later build has the file, restore the foam-extend
  one, as described in `optionalFixes/README.md` (#982).
- `foamPetscSnesSolver` takes an optional directory of the fvSolution in which
  its PETSc options are looked up (`fvSolutionLocation`), for a system that
  spans several regions: the quasi-monolithic coupling reads them from
  `system/fvSolution`.
- The Aróstica benchmark tutorials write the displacements of p0, p1 and p2 at
  the points themselves (`extrapolate yes`), not at the nearest mesh node, which
  is up to 2.1 mm away. The reference values of their regression tests change
  accordingly.
- `foamPetscSnesHelper` is split into `petscSnesSystem` (the residual,
  Jacobian and solver hooks of a nonlinear system), `foamPetscSnesSolver`
  (the SNES object, vectors and options) and `foamPetscMeshAssembly` (the
  numbering and matrix assembly for one mesh). The helper keeps its public
  interface and its behaviour, so the models in solids4foam that use it are
  unchanged. Classes outside solids4foam that derive from it may need
  changes:
  - the private virtual `initialiseSnes()` is gone; the SNES object is now
    built by `foamPetscSnesSolver`. A class that overrode it to set up the
    SNES, KSP or PC should override `customiseSolver(SNES)` instead, which
    is called before every `SNESSolve()`, after the PETSc options are
    applied (not once, when the SNES is created), so it should be
    idempotent; set-up of the Jacobian or the solution vector belongs in
    `initialiseJacobian(Mat&)` and `initialiseSolution(Vec&)`, which are
    called when the SNES object is built;
  - `initialiseJacobian(jac, mesh, ...)`, `initialiseSolution(x, mesh, ...)`
    and the assembly operators stop with an error if given a mesh other than
    the helper's own;
  - `resetCustomSolverState()` is a new hook, called by `resetSnes()` between
    destroying the old SNES objects and building the new ones.
- `nonLinearGeometryTotalLagrangianTotalDisplacement` with `restart yes`
  writes the implicit stiffness and its interpolation (`impK`,
  `interpolate(impK)`) and reads them on a restart, if they were written,
  instead of recomputing them from the mesh read, which for a solid that
  moves a fluid mesh is the deformed mesh. They are read as written, so a
  change of the material between the runs is not taken into account, except
  that the magnitude of `interpolate(impK)` is taken: `decomposePar` of
  OpenFOAM.org and foam-extend negates every `surfaceScalarField` on the
  processor faces it flips. The implicit stiffness is still evaluated on a
  restart, before the read values replace it, since that creates the old
  times of the deformation gradient and the constitutive state of the law at
  the start time: a restarted segregated run takes its first increment from
  the deformation of the start time, and finds the state written there.
- `solidModel` creates its momentum and pressure stabilisation through
  `resetMomentumStabilisation` and `resetPressureStabilisation`, so models
  that solve for another field (e.g. velocity) can set the stabilisation
  dimensions; `interpolatePointDisplacement` is public, and `shearModulus()`
  returns the initial shear modulus from the constitutive law framework.
- `womersleyTube` verification (`verification/Allverify --reuse`): a stored
  run is now reused only if, in addition to the case and tutorial files, the
  time schedule, the case inputs as the driver writes them and the content of
  the `solids4Foam` executable and `libsolids4Foam*` libraries match.
  Before, the build was compared by file size and time stamp, so a rebuild
  or copy of the same binaries forced a rerun while a changed driver
  substitution did not. Runs stored by an earlier version are rerun once.
- The OpenFOAM-v2512 Docker images, the solids4foam release image and the CI
  images, are now based on Ubuntu 24.04 (was 22.04, whose standard support
  ends in April 2027). The Dockerfiles of these base images, with OpenFOAM,
  PETSc and Gmsh, are now kept in `.docker/base`, with a workflow that builds
  them (#767).
- **Breaking:** the `solids/hyperelasticity/heartTissueBeam` and
  `idealisedVentricle` tutorials are renamed to
  `solids/hyperelasticity/LandEtAl2015/problem1` and `problem2`, after
  problems 1 and 2 of the cardiac mechanics benchmark of Land et al. (2015),
  and `problem3`, the inflation and active contraction of an idealised
  ventricle, is added beside them (#422, #541). Scripts that run the
  tutorials by path need the new names.
- **Breaking:** `newMovingWallVelocity` and `elasticWallVelocity` take the
  wall-normal gradient of the normal velocity from continuity by default, as
  minus the surface divergence of the wall-cell velocity gradient, instead of
  setting it to zero (#670, #671). The zero gradient is exact only when the wall
  velocity has no surface divergence; on a stretching wall it removed most of
  the normal viscous stress passed to the solid, which converged to 0.30 of the
  exact value on the finest `womersleyTube` mesh and is now 0.89 (the
  `AllverifyTraction` study of #632; see #671). This changes the results of FSI
  cases with these conditions, slightly where the walls stretch little. Set
  `continuityNormalGradient no` on the patch to recover the previous zero
  gradient.
- `movingWallPressure` and `elasticWallPressure` include the viscous term
  of the wall-normal momentum equation by default (`viscousTerm yes`), which
  changes the results of existing cases with either condition; set
  `viscousTerm no` to reproduce earlier results (see Fixed, #721).
- The `beamInCrossFlow` tutorial now follows the stationary 3-D benchmark of
  Richter (2012), section 7.2: the plate moves to x = 0.4-0.5 m, the solid is
  St Venant-Kirchhoff with E = 1.4 MPa (was 10 kPa) and nu = 0.4, and the
  bi-parabolic inlet has a 0.2 m/s peak (was 0.3 m/s), the inflow behind
  Richter's reference values, as confirmed by the author. The Aitken and
  IQN-ILS couplings use `requireAllResidualMeasures yes` with
  `outerCorrTolerance 1e-5`, `nOuterCorr 30` and `allowUnconvergedCoupling
  yes`, and the fluid uses three PIMPLE outer correctors with p and U solver
  tolerances of 1e-10, the production settings of the verification
  campaign; with one corrector the strict coupling test could stall and stop
  the run at `nOuterCorr`. Results are not comparable with earlier versions
  of the tutorial. The regression test has one set of references for all
  supported OpenFOAM versions, with relative tolerances, and foam-extend is
  no longer supported for this case. An
  opt-in verification campaign (`verification/`, not run by CI) reproduces
  Richter's published values (`u_x(A)` = 5.95e-5 m, `F_x` = 1.33 N) to within
  0.2 % on the finest of four meshes.
- The high-order least-squares schemes (`kExactLeastSquares`,
  `pointLeastSquares` and `movingLeastSquares`) take the boundary values at the
  face quadrature points from any patch field that derives from the new
  `quadratureValuePatchField` interface, not only from `fixedDisplacement`
  and `fixedRotation`. A scalar or vector `fixedValue` patch field is also
  accepted when its value is uniform, and stops with an error otherwise;
  other patch fields that fix the value, e.g. `mixed` and `directionMixed`,
  still stop with an error. A plain `fixedDisplacement` patch with a
  non-uniform value now gives a warning, as copying its face-centre values to
  the quadrature points limits the boundary data to second-order accuracy.
  The `hofvc` functions take the least-squares scheme as an argument (the
  solid-model versions are kept), so that models other than solids can use
  them. Solid results are unchanged. The new `Test-patchQuadratureValues`
  utility checks the behaviour of every registered patch field type.

- The stabilisation models no longer look up the solid model. The
  second-order `alpha` stabilisation can now be used in any model, e.g. as
  the `newtonIcoFluid` pressure stabilisation, where it used to stop with
  "Could not find solidModel_region0", and it has a scalar Jacobian, which
  the `newtonIcoFluid` pressure needs. The high-order form is a separate
  call, `updateScalarHighOrder` or `updateVectorHighOrder`, which takes the
  least-squares scheme from the caller; the solid models make this call when
  `highOrderResidual` is on. Solid results are unchanged.

- The tutorials that used the `pointCellsLeastSquares` gradient scheme now use
  `leastSquaresS4f`, which is implemented in solids4foam and so is the same
  scheme in all OpenFOAM variants. The case conversion script no longer
  replaces `pointCellsLeastSquares` with `leastSquares` on foam-extend, which
  made foam-extend solve a different discretisation from OpenFOAM.com and
  OpenFOAM.org in those tutorials (#549). The regression references of these
  tutorials were re-recorded, and `blockPunch` now compares the cell
  displacement field rather than the point-A displacement, which depends on
  the fork's volume-to-point interpolation. The thermal and poroelastic
  tutorials use `leastSquaresS4f` for `grad(D)` only, with `leastSquares` for
  the scalar fields, for which the solid models register no boundary-face
  list; `hotSphere` keeps `leastSquares` for `D` too, as
  `leastSquaresS4f` moves its peak stress outside the regression band
  until the least-squares treatment of the symmetry and zero-shear patches is
  settled.
  The tutorials that run only on foam-extend keep `leastSquares`, which they
  used before. On foam-extend, the case conversion now replaces
  `pointCellsLeastSquares` with `leastSquaresS4f` in a user case, one way, so
  that an old case runs with the same scheme as on OpenFOAM.
- `IQNILS` with `couplingReuse` greater than zero is now robust: the reused
  secant modes are no longer applied to the residual of the solid-only
  predictor (`predictSolid`), which comes from a solid solve with the previous
  step's fluid force, not from the fluid-solid coupling the modes describe.
  The first iteration of a step now uses the predictor update, and the modes
  are applied from the second iteration, after a complete fluid-solid
  iteration, as in preCICE and CoCoNuT. `skipModesOnSolidPredictor no`
  restores the old behaviour. On the `TurekHron2006` FSI3 case, `couplingReuse`
  5 and 15 previously diverged at the first iteration of a step, 0.01 to
  2.9 s after the coupling start, with or without a relative filter; they now
  complete with 3.4 and 2.9 coupling iterations per step, against 6.9 with
  `couplingReuse 0`. `membraneRoof` and `beamInCrossFlow` with
  `couplingReuse 5` previously diverged and now complete. In addition, with
  `couplingReuse` greater than zero, `relMinSignificant` defaults to `1e-3` (a
  preCICE-QR2-style relative filter), and the secants of a step accepted
  unconverged (`allowUnconvergedCoupling`) are discarded (#587).
- The `IQNILS` set-ups of the `TurekHron2006`, `membraneRoof`,
  `mokLidDrivenCavity`, `ringAddedMass`, `womersleyTube` and `blobInTreacle`
  tutorials now use `couplingReuse 5`. Over the full tutorial runs
  (OpenFOAM-v2512, serial), the mean coupling iterations per time step fall
  from 5.0 to 2.6, 5.9 to 2.7, 4.3 to 2.6, 4.0 to 2.4, 14.6 to 8.4 and 6.2 to
  4.2, and the regression tests pass unchanged. The results in the
  `verification/` READMEs of these tutorials were computed without reuse
  (#587).
- The tutorial `Allclean` scripts keep the `regressionTests/` cases and the
  `verification/work/` and `verification/postProcessing/` outputs of the
  opt-in studies, which can take hours to produce; `./Allclean all` removes
  them too, in a tutorial directory or in `tutorials/`. Each `verification/`
  directory has an `Allclean` for its generated cases and results (#542).
- Renamed the `fluidSolidInteraction/HronTurekFsi3` tutorial to
  `fluidSolidInteraction/TurekHron2006` (first `HronTurek`, #541), which now
  covers all three Turek-Hron benchmarks: `./Allrun fsi1`, `./Allrun fsi2` or
  `./Allrun fsi3` (the default) selects the inflow, plate material and run
  control of each, and combines with the existing `robin` and `parallel`
  options. The stored case and its regression test remain FSI3, now with the
  benchmark's `StVenantKirchhoffElastic` plate in place of `neoHookeanElastic`.
- `Allwmake` and `Allwclean` now stop with an error when an unsupported
  OpenFOAM version is sourced, listing the supported versions, where before
  they printed a warning and carried on.
- `thermalLinearGeometry` and `poroLinearGeometry` assemble the explicit
  part of the momentum equation as a face traction flux, including the
  stabilisation, and impose the boundary traction on it in the same way as
  `linearGeometryTotalDisplacement`: the prescribed traction on
  `solidTraction` and `solidSpringDashpot` patches, and zero shear traction
  on `fixedDisplacementZeroShear`, `normalDisplacementZeroShear`, symmetry,
  `symmetryPlane`, `solidSymmetry` and `slip` patches. The stabilisation is
  now the divergence of a face flux, which differs from the previous
  cell-based form where the stiffness varies in space. Results of cases with
  these models change slightly; the `hotSphere`, `stripFooting` and
  `suctionCaission` regression references were updated (#578).
- With the implicit coupled or PETSc SNES solution algorithms, a
  `solidTraction` patch with `secondOrder yes` or
  `nonOrthogonalCorrections no` is now a fatal error. These algorithms
  extrapolate the patch value from the adjacent cell, and either setting
  previously stopped that extrapolation without a message (#578).

- `OgdenElastic` assembles its Cauchy stress along the principal directions
  of the left Cauchy-Green tensor, the spatial ones. It used the right
  tensor's, the material ones, so under a stretch with a finite rotation the
  stress was rotated back by the rotation and the law was not objective. No
  tutorial selects it; results of a case with large rotations change. Its
  scalar tangent now uses the small-strain shear modulus,
  `0.5*(mu1*alpha1 + mu2*alpha2 + mu3*alpha3)`, where it used
  `mu1 + mu2 + mu3`; that changes the iterations, not the answer.
- `linearElasticMohrCoulombPlastic` refuses a friction angle below 1e-3
  degrees in magnitude again, as the legacy law did: the apex of the
  Mohr-Coulomb surface moves to infinity in that limit and the law's derived
  parameters divide by zero. Its deviatoric scalar tangent is `(4/3)*mu`, as
  for `linearElastic`, and so is `OgdenElastic`'s.
- `linearElasticMisesPlastic` normalises its Newton residual for nonlinear
  hardening by the largest strain over every rank, as
  `neoHookeanElasticMisesPlastic` already did, so the plastic update no
  longer depends on the decomposition. No tutorial uses the nonlinear
  hardening branch.
- A prescribed field or coupling input, such as a residual stress or a
  temperature, reaches an integration point shared by several cells in a way
  that no longer depends on the cell ordering or the decomposition. A point on
  a mesh face - including every point of the compact face topology the
  high-order path uses - takes the interpolated face value, as a face-centred
  point already did, and a processor face forms it from the neighbour values
  the rank holds. A point-centred point takes the average of the law's cells
  around it. Both took the value of whichever cell was visited last.
- A prescribed material state, such as a fibre direction, reaches a point on
  a face between two materials from the law's own cell, not as the
  interpolated face value, which blends the two materials. This applies to
  every face topology, with the second-order discretisation too, so it
  changes the results of a multi-material case that prescribes a state on a
  face-based topology. Coupling inputs that are continuous across materials,
  such as a temperature, still take the interpolated face value.
- In parallel, the high-order least-squares stencils (`movingLeastSquares`,
  `kExactLeastSquares` and `pointLeastSquares`) are those of the serial run,
  with one material too. A stencil's cells are collected by the serial walk
  through cell neighbours, continued across processor faces, instead of
  being taken by distance beyond the processor boundary. The distance rule
  chose other cells than serial on tetrahedral meshes, on 3-D hexahedral
  meshes and beside a narrow slot, where it reached across the slot, so the
  parallel results differed from serial: by about 1e-2 in D, and more in
  sigma, beside a one-cell slot (#683). A small partition, which could stop
  with too few stencil candidates (#696), now gets the serial stencils too.
  The `layeredPipe` regression test checks a slotted plate of one material
  in parallel against serial.
- `layeredPipe`: in parallel, `Allrun` preconditions the high-order variant
  with hypre BoomerAMG (`system/fvSolution.highOrderParallel`) in place of
  block Jacobi with LU, which weakens as processors are added; serial runs
  keep LU. On 96 000 cells and four processors a run takes 7.6 s with 67
  Krylov iterations, against 80.8 s with 1543. Without hypre, or with
  `./Allrun parallel blockJacobi`, block Jacobi is kept. The README gives the
  timings and when to use which, and the regression test checks the
  BoomerAMG run against serial.
- A law dictionary that still sets an entry only the removed legacy laws read,
  such as `pressureDisplacement`, `impKcoeff`, `tangentEps`, `regionName` or
  `pressureFieldRegion`, gives a warning naming it; the entries were ignored
  silently.

- The coupling inputs a `mechanicalConstitutiveLaw` reads, such as the
  active tension of `electroMechanicalLaw` or the temperature of
  `thermoMechanicalLaw`, are gathered on every evaluation path, where before
  only the small-strain cell paths gathered them and the others stopped. So
  `electroMechanicalLaw` with `activeTensionFromField yes` now runs under the
  finite-strain solid models, which are the only ones it supports. With the
  switch off, the law uses its ramped constant and the run warns once if a
  field of that name is registered: unlike the removed legacy law, a
  registered `Ta` is not picked up unasked.
- The restart files of the `mechanicalConstitutiveLaw` history are named
  `<material>_<topology>_<variable>`, where the development branch had
  colons, which Windows file systems, archive tools and CI artifact uploads
  refuse. A history-dependent case written by a development build from before
  this change, such as `perforatedPlate`, cannot be restarted from those
  times: the run stops because the renamed field is missing. Rename the files
  in the restart time directory, replacing each `:` with `_`, or rerun from
  the start. No release wrote the old names.

- `vertexCentredLinearGeometry` takes its whole constitutive response from the
  `mechanicalConstitutiveLaw` framework: the residual stress at the dual mesh
  faces, on the PETSc SNES and explicit paths alike, as well as the Jacobian
  tangent, the cell stress and the stiffness behind the default
  `fixedDofScale` and the explicit time step. More than one material is now
  supported; the removed legacy path stopped with "SubMesh not found when
  looking for a field in the base mesh".
- `kirchhoffPlate` and `thermalSolid` take their material from the
  `mechanicalConstitutiveLaw` framework. `kirchhoffPlate` reads its material
  constants from a single isotropic linear elastic law rather than asking it
  for a stress - a plate has one bending stiffness - so it keeps that
  restriction.
- On foam-extend, a run with more than one material now runs, in `linearGeometryTotalDisplacement`,
  `nonLinearGeometryTotalLagrangianTotalDisplacement`,
  `nonLinearGeometryUpdatedLagrangian`, `poroLinearGeometry` and
  `thermalLinearGeometry`. The displacement is interpolated to the points the
  way the framework does it on OpenFOAM.com and OpenFOAM.org: each cell around
  a point extrapolates its value with its own gradient, which the
  material-aware `leastSquaresS4f` scheme keeps to one material, and the
  extrapolated values are averaged with inverse-distance weights. foam-extend's
  least squares interpolation, which a stencil straddling a material interface
  smears, is not used for these runs, and nor are the legacy per-material
  sub-meshes. On `layeredPipe` the point displacement is within 1.5e-3 of the
  legacy model's, where the least squares interpolation is 4.9e-3 away.
  Single-material runs on foam-extend keep the least squares interpolation, as
  before.
- **Breaking:** the pore pressure field of `poroLinearGeometry` and the default
  pore pressure field name of `poroMechanicalLaw` are now `porePressure` rather
  than `p`. An existing case carrying `0/p` fails at construction with a
  `MUST_READ` error and must rename the field; the bundled tutorials are
  already migrated. The rename is needed because a solid model solving the
  mixed displacement-pressure formulation has its own `p`, which is a different
  quantity, and the two collided in the same registry. The old name is not
  accepted as a fallback: the two fields are not interchangeable, so silently
  reading one where the other was meant would be worse than a clear failure.
  This applies whether or not the `mechanicalConstitutiveLaw` framework is in
  use.
- `linearGeometryTotalDisplacement` with `solvePressure yes` now uses an
  implicit stiffness of `(4/3)*mu` rather than `2*mu`. The mixed
  displacement-pressure formulation solves `div(dev(sigma))`, whose scalar
  Laplacian surrogate is `mu*lap(D) + (1/3)*mu*grad(div(D))`, so `(4/3)*mu` is
  the consistent coefficient and `2*mu` had no derivation behind it. The
  implicit operator is the iteration path rather than the equation being
  solved, so converged results are unchanged within tolerance, but the
  iteration count and the path taken to get there move for every case that
  selects this option.
- Partitioned fluid-solid interaction (`fixedRelaxation`, `Aitken`, `IQNILS`,
  `weakCoupling`, and `thermal` with `mechanicalCoupling yes`) now stops with
  a fatal error when the fluid velocity on a coupled interface patch is
  `fixedValue` or `noSlip`. These conditions ignore the interface motion and
  silently remove the added-mass effect; the message names the patch and
  suggests `newMovingWallVelocity`, or `elasticWallVelocity` for a Robin
  interface. `oneWayCoupling`, where the fluid wall is rigid, and runs that
  are never coupled are not checked.
- `solids4Foam::convertCaseFormat` renames an OpenFOAM.com `residualControl`
  (with `tolerance` and `relTol` sub-dictionaries) in the `PIMPLE` dictionary
  to `outerCorrectorResidualControl` for OpenFOAM.org, where `residualControl`
  is the criterion for ending the run, and `solids4Foam::restoreCaseFormat`
  reverses it. This replaces the same rename in the `3dTube`,
  `flowOverHeatedPlate` and `thermalCavity` Allrun and Allclean scripts.

- **Breaking:** the FSI `predictor` switch now defaults to `yes`, and `Aitken`
  and `fixedRelaxation` honour it as `IQNILS` did. The first coupling iteration
  of each time step then moves the fluid interface with the full solid predictor
  displacement (`predictSolid`) instead of `relaxationFactor` times it; later
  iterations are unchanged. A relaxed first iteration made the interface stop,
  or reverse, as seen by the fluid, which caused #489. Cases that set
  `relaxationFactor 1`, and `IQNILS` cases with `couplingReuse`, whose first
  update reuses previous time steps' modes (such as `3dTube`), are unaffected.
  On the other tutorials that change, the results match the previous ones at
  tight tolerances, with fewer iterations: `perpendicularFlap` needs 1.0 instead
  of 3.3 coupling iterations per time step and runs 2.8 times faster, and at its
  tolerance of `1e-3` it is also closer to a tightly converged solution (0.8%
  instead of 14% in the peak tip displacement). `cavityFlexibleBottom` drops
  from 3.5 to 1.3 iterations per time step, and `beamInCrossFlow` with Aitken
  from 13.3 to 11.0. `flexibleDamBreak` stalled just above its tolerance with
  the predictor, because its single PIMPLE outer corrector made the fluid
  response depend on the FSI iteration history; it now uses two, and runs to its
  end time in 475 s instead of 761 s, with new regression references for each
  fork. Set `predictor no` to recover the previous behaviour.

- `elasticWallPressure` documents and reports why Robin-Neumann coupling is
  slow on walls wetted on both sides, such as the `HronTurekFsi3` flap. There,
  each face has two interface impedances: one for loads that push both faces
  the same way (translation and bending), which the automatic coefficient
  matches, and one about `coth^2(h/l)` times larger for loads that squeeze
  the wall through its thickness. A single coefficient cannot match both, so
  the squeeze modes contract at best at about `1 - 2*tanh^2(h/l)` per FSI
  iteration: 0.96, about 160 iterations per time step, on `HronTurekFsi3`.
  The estimate is printed at the start of the run, with a warning when it
  exceeds 0.95.
- The `circulationModels` tutorials moved from `tutorials/circulationModels`
  to `tutorials/fluids/circulationModels`, beside the other fluid cases.
  The two CFD cases, `pipeWindkessel` and `pipeClosedLoop`, are now solved
  by `solids4Foam` with the `pimpleFluid` fluid model, with `./Allrun
  pimpleFoam` for stock `pimpleFoam` (`pipeWindkesselSolids4Foam` is folded
  into `pipeWindkessel`), and `pipeClosedLoop0D` is now `./Allrun 0D` in
  `pipeClosedLoop` (its circuit is in `pipeClosedLoop/reference0D`). The
  tutorials plot their results with gnuplot instead of Python and
  `matplotlib`.
- Tutorials whose `Allrun` selects the hypre (BoomerAMG) preconditioner now
  skip, rather than fail, when PETSc is built without hypre, with
  `solids4Foam::requirePetscWithHypreOrExitSilently`: by default
  `cerebralAneurysm`, `pulmonaryArteries/prestress`, `ArosticaEtAl2025`
  `benchmark1` and `benchmark2`, `LandEtAl2015` `problem2` and `problem3`,
  `ratCarotid` and `wobblyNewton`; and with the `monolithic` option of
  `3dTube`, `blobInTreacle`, `cavityFlexibleBottom`, `collapsibleChannel`,
  `ringAddedMass`, `TurekHron2006` and `womersleyTube`, the
  `diffusionElasticSnes` mesh motion of `beamInCrossFlow` and the
  `petscSnes` approach of `layeredPipeShear` and `multiMaterialPlate`. The
  new `solids4Foam::petscHasHypre` lets their regression tests skip the arms
  that need hypre.

### Removed

- OpenFOAM.com versions older than v2312 (v2306, v2212, v2206, v2112, v2106
  and v2012) are no longer supported and are removed from the versions
  `Allwmake` and `Allwclean` accept. The source no longer compiles against
  them, and the build workflows cover v2312 and newer only. The code paths
  that were kept for them are removed.

- **Breaking:** the `gradDiv` and `volStrainRate` stabilisation models,
  which no tutorial or test used, are removed; use `alpha`, `laplacian`,
  `diffStencilLaplacian`, `RhieChow` or `JamesonSchmidtTurkel`. The
  `physicalDamping` mode of `volStrainRate` has no direct replacement; the
  removed models can be restored from the git history if needed. The
  foam-extend-only `cellRemovalFvMesh` dynamic mesh and its `epsilonPEq` cell
  removal law, and the foam-extend-only `newDynamicBodyFvMesh`, are removed
  too.
- Unused sources are removed from `solids4FoamModels`: `SymmTensor4thOrder`,
  `mechanicalEnergies`, `pointFieldFunctions`,
  `minEdgeLength`, `realEigenValues` and the log/exp field functions in
  `numerics` (whose last users went with the legacy laws), and the
  `extrapolatedVelocity`, `fsiInterfaceSolid` and
  `pointLinearSpatialDisplacementCantilever` boundary conditions and
  `nonLinearGeometry.C`, none of which were compiled for any variant. The
  `fluidSolidInterface` error for the old `rbfInterpolation` entry now names
  the entry that replaced it, `interfaceTransferMethod`.

- **Breaking:** the legacy `mechanicalModel` is removed - `mechanicalModel`,
  `dualMechanicalModel`, `solidSubMeshes`, `mechanicalLaw` and every legacy
  law - together with the `useMechanicalConstitutiveLawManager` switch that
  chose it. The `mechanicalConstitutiveLaw` framework is the only mechanical
  model, reading the same `constant/mechanicalProperties`, and results are
  those the switch's `yes` gave. A case that still sets
  `useMechanicalConstitutiveLawManager no;` stops with an error saying so,
  rather than silently changing its results; `yes` is accepted with a note
  that the entry can be removed. Entries only the legacy model read, such as
  a law's `pressureDisplacement` and `writeSubMeshes`, are ignored. The
  sources of the withdrawn `unsLinearGeometry`,
  `unsNonLinearGeometryTotalLagrangian`,
  `unsNonLinearGeometryUpdatedLagrangian`, `weakThermalLinearGeometry` and
  `vertexCentredNonLinTotalLagGeometry` solid models, which depended on the
  legacy model, are deleted.
- **Breaking:** the foam-extend-only `coupledUnsLinearGeometryLinearElastic`
  solid model (`coupledUnsLinGeomLinearElasticSolid`) and the
  `blockCoupledSolids4FoamTools` library are removed, together with the
  library's `block*` boundary conditions (`blockSolidTraction`,
  `blockFixedDisplacement`, `blockFixedDisplacementZeroShear`, ...), its
  `EigenSparseLU` and `myCholesky` block solvers and its
  `pointGaussLeastSquares*` block schemes. The JFNK solid models, e.g.
  `linearGeometryTotalDisplacement` with `solutionAlgorithm PETScSNES;`, give
  the same coupled solution on every OpenFOAM variant and in parallel. The
  `unsCoupled` variants of the `cantilever2d`, `ellipticPlate` and
  `narrowTmember` tutorials are removed. The `enhancedVolPointInterpolation`
  and `newLeastSquaresVolPointInterpolation` classes, which every solid model
  uses, move to `solids4FoamModels`, so `libblockCoupledSolids4FoamTools` no
  longer exists to link against: remove `-lblockCoupledSolids4FoamTools` and
  its `lnInclude` path from the `Make/options` of any application or library
  built against solids4foam, and any `libs` entry that names it from a case's
  `system/controlDict`. A copy left in `$FOAM_USER_LIBBIN` from an earlier
  build would define the moved classes a second time, so delete it.
- The material residual is removed from every solid model, with the `matRes`
  column of the residual output and of `residual.dat`, which now hold one
  column fewer. The legacy laws under-relaxed their plastic strain increment,
  so the constitutive update lagged the displacement between outer iterations
  and was tested against `materialTolerance`; a `mechanicalConstitutiveLaw` is
  a pure function of the kinematics and the old-time state, so there was
  nothing left to measure and the column was always zero. `materialTolerance`
  is ignored with a note that it can be removed, and the tutorials no longer
  set it.
- **Breaking:** `nonLinearGeometryUpdatedLagrangian` no longer supports
  `solvePressure`. The mixed formulation replaces a law's volumetric response
  with the solved pressure; this model takes `dev()` of the total stress to
  recover the rest, which is right only where everything the pressure must not
  replace is trace free - true of an isotropic hyperelastic law, false of an
  active tension along a fibre. It stops at construction rather than solving a
  different material. Use `nonLinearGeometryTotalLagrangianTotalDisplacement`,
  which asks the law for the two parts separately.
- **Breaking:** seven mechanical laws are removed: `linearElasticCt`,
  `linearElasticFromFile`, `orthotropicLinearElastic`, `GentElastic`,
  `StVenantKirchhoffOrthotropicElastic`, `YeohElastic` and
  `viscoNeoHookeanElastic`. A case selecting any of these now fails to construct
  its mechanical model. Three more, `diffusionElastic`, `diffusionHyperElastic`
  and `isotropicFungElastic`, were removed with them and have since been ported
  (see Added). None of the seven was ported to the `mechanicalConstitutiveLaw`
  framework, and none is selected by any tutorial, so none has ever had
  regression coverage on either path; three carry open correctness issues that
  nothing would have caught. Keeping unported, untested laws alive is what the
  framework exists to get away from, and `linearElasticCt` was in neither build
  list already, so it could not be selected at run time in any case. Each may
  return, but only together with a tutorial and a regression case that pins its
  numbers; see #457, and #458 for the two orthotropic laws in particular.
- **Breaking:** the `abaqusUMATs` library, its `plateHoleTotalDispUMAT`
  tutorial and the `S4F_USE_GFORTRAN` build hook are removed. It was a proof of
  concept that never covered the full Abaqus UMAT interface. The
  `abaqusMeshToFoam` and `foamMeshToAbaqus` mesh utilities are unaffected.
- **Breaking:** the `weakThermalLinearGeometry` solid model is removed, on
  every fork. No tutorial selected it, so nothing exercised it.
  `thermalLinearGeometry` may cover the problems it was written for (#459).
- `solids4Foam::runSolidModel` in `solids4FoamScripts.sh`: no script used it,
  and the template dictionaries it needs are not in the repository.
- **Breaking:** the public virtual `solidModel::newDeltaT()`, which forwarded to
  `mechanicalModel::newDeltaT()`, is removed. Its purpose was to let a
  constitutive law ask for a smaller time step, but nothing in solids4foam
  called it: the `solids4Foam` solver never consulted it, so no law could
  actually influence the time step through it. The `mechanicalConstitutiveLaw`
  framework provides no equivalent, and adding one is left until there is a
  caller to justify its shape. An external driver calling
  `solidModel::newDeltaT()` no longer compiles, and adaptive time stepping
  driven by material state will need a new interface rather than this one.
- The `prevAcceleration_` field of the `movingWallPressure` boundary
  condition, with its `prevAcceleration()` accessors, and the public virtual
  `fluidSolidInterface::updateMovingWallPressureAcceleration()` that the
  coupling interfaces called to set it, are removed (#377). The condition
  takes the wall acceleration from `newMovingWallVelocity` and never read the
  field, so results are unchanged; each outer iteration no longer interpolates
  the solid interface acceleration only to discard it, and the log no longer
  prints "Setting acceleration at fluid side of the interface". The
  `elasticWallPressure` acceleration update is unaffected.
- **Breaking:** the `displacementOrTraction` boundary condition, which no
  tutorial or test used, is removed. It ignored `tractionSeries`, could not be
  restarted, and was not enforced with PETSc SNES. See the upgrade notes for
  the conditions to use instead (#511).
- **Breaking:** the `vertexCentredNonLinTotalLagGeometry` solid model is
  removed, on every fork. No tutorial selected it, and it did not run: an
  attempt to give it a tutorial failed inside the PETSc solve.
- Removed `tutorials/fluidSolidInteraction-preCICE`, which held standalone
  `3dTube` and `flexibleOversetCylinder` preCICE cases that were not covered by
  any test. solids4foam's preCICE cases are now maintained upstream in the
  preCICE tutorials and tested by `tests/precice`. The removed cases remain
  available as an archive from the solids4foam website.
- The `FixedList.C` optional fix (OpenFOAM.org and foam-extend) is removed. It
  is needed to build OpenFOAM itself with Clang 17 or newer, so it is not a
  solids4foam fix. `Allcheck` no longer reports it, and `Allreplace` no longer
  copies it.
- The `EulerDdtScheme.C` and `backwardDdtScheme.C` optional fixes are removed
  for OpenFOAM.org, OpenFOAM.com and foam-extend, so no optional fixes remain
  for OpenFOAM.com. The foam-extend ones are replaced by the `ddtCorr` flux
  correction in `pimpleFluid` (see Fixed). The OpenFOAM.org and OpenFOAM.com
  backward scheme fixes only changed the start-up of the scheme: on
  OpenFOAM.org, Euler is used for the first `ddt(U)` of the first time step
  but backward, with the old-old time level a copy of the old one, for later
  calls in that step, e.g. with several outer correctors; on OpenFOAM.com, a
  restart from a time without `U_0_0` uses backward with such a copy for one
  time step. The foam-extend backward fix also corrected `meshPhi`: the
  upstream foam-extend `meshPhi` does not conserve the cell volumes when the
  time-step changes. With foam-extend, the fluid models now stop with an error
  if the mesh is moving, the ddt scheme is backward and the time-step changes.
- `solidModel::converged()` and the `solutionTol()` and `alternativeTol()`
  accessors are removed (#606). No solid model uses them any more, and
  `solidModel` no longer reads `solutionTolerance` and `alternativeTolerance`.
  Solid models outside solids4foam that call `converged()` should use
  `checkConvergence` (`checkConvergence.H`) instead.
- The summary at the end of a solid model run ("The momentum equation
  converged in all time-steps", or "The maximum momentum correctors were
  reached in N time-steps") is removed, together with
  `solidModel::maxIterReached()` (#606). No solid model counted these steps
  any more, so the summary always said that every step converged. The models
  that use `checkConvergence` stop the run when a step does not converge, or,
  with `stopOnError no`, print a warning in that step. The `plateHole` and
  `contactPatchTest` verification scripts now check for that warning.
- The `residualFile` option of the solid models is removed (#606). Only
  `solidModel::converged()` wrote `residual.dat`, so no solid model wrote it
  any more. A case that still sets it runs as before, without the file.
- The extrapolated (explicit old-time) convecting flux of `newtonIcoFluid` is
  removed, with the `forceImplicitFlux` and `fluidFluxExtrapolationAlgorithm1`
  entries that controlled it (#878). The convecting flux of the residual and
  the Jacobian is always the flux of the current velocity, in standalone runs
  and in the quasi-monolithic coupling (`NewtonQuasiMonolithic`). A case that
  still sets either entry runs, with a warning that the entry is no longer
  used. The tutorials and tests all set `forceImplicitFlux yes`, so their
  results do not change; a quasi-monolithic case that did not set
  `forceImplicitFlux` used the extrapolated flux and now uses the implicit
  one, so its results change. The fluid Courant number that the coupling
  prints before each solve is now that of the velocity at the start of the
  time step, instead of the extrapolated velocity.

### Fixed

- `newtonIcoFluid`: the `physics` preconditioner (`pc_type physics`) leaves the
  convection term out with `convection no`, as the residual does. In a Stokes
  run at a Courant number of about 3, this halves the number of Krylov
  iterations. The converged solution does not change (#855).
- `linearElasticMohrCoulombPlastic`: two faults in the return mapping, both
  also in v2.4 (#936).
  - The part of the yield surface to return to (the plane, one of its two
    edges or the apex) was chosen from the principal stresses sorted by
    magnitude, not in descending order. The two orders differ when the
    largest principal stress is not the smallest in magnitude, as with
    tension in one direction. The stress could then be returned to the wrong
    part of the surface, and the choice could change from one corrector to
    the next, so that time steps with plastic flow did not converge.
  - A trial stress with two equal principal stresses lost the corresponding
    part of the stress, with the warning "Strange things detected for stress
    tensor".

  The principal stresses and directions now come from `eig3`, and the small
  perturbation of the tensile stress components, of up to 6e-6 relative, is
  gone. Results with plastic flow change; elastic results change by up to
  about 6e-6. `Test-mechanicalConstitutiveLawChecks` now checks the return to
  each part of the surface against known solutions.
- On foam-extend, the previous-time displacement gradient at the face
  quadrature points (`gradDQuad0`) is advanced at the end of each time step,
  as on the other forks. It kept its first value, so from the second time
  step a high-order run with a law that uses the old gradient got the wrong
  increment.
- The `solidSpringDashpot` finite-volume condition evaluates the normal
  and tangential traction per face. The previous field expression could
  give different tractions when the same patch was decomposed.
- The displacement of a `solidSpringDashpot` patch with a dashpot is correct
  when a load, such as its own `traction` entry, acts on the patch from the
  start. The boundary value used an old-time value that included that load
  before the body had responded to it, so it was wrong in the first time steps,
  although the imposed traction was not. This applies to the implicit
  segregated and PETSc SNES algorithms; the explicit algorithm is unchanged.
- A restart of a high-order run (`highOrderResidual true`) with a
  history-dependent mechanical law, such as `linearElasticMisesPlastic`, no
  longer stops at its first time step with "the constitutive state field
  `<law>_compactFace_<variable>` is not there". The face quadrature state is
  created at the first stress evaluation, after the time has been advanced,
  and was looked for in the new time directory. Restarted constitutive state
  is now read from the time the run started at. The `perforatedPlate`
  regression test restarts the case with the high-order residual and checks
  it against the uninterrupted run.
- The quasi-monolithic coupling corrects the transport and turbulence models
  of the fluid once per time step, as `newtonIcoFluid` does on its own. It
  never did, so a non-Newtonian fluid kept the viscosity of the initial
  velocity, often the zero-shear viscosity, for the whole run, without a
  message. The new test case `applications/test/quasiMonolithicNonNewtonian`
  compares a power-law channel flow with the exact solution.
- `windkesselPressure` and other pressure conditions that depend on the outlet
  flow rate work with `newtonIcoFluid` and with the quasi-monolithic coupling.
  They read the flux of the previous residual evaluation, and the Newton solve
  stalled. The new test case compares the outlet pressure with the exact
  solution of the Windkessel equation.
  `windkesselPressure` also uses the backward scheme for variable time steps,
  with any fluid model; with a constant time step nothing changes.
- `newtonIcoFluid` stops with an error for what its residual does not contain:
  viscoelastic, Reynolds-stress and nonlinear eddy-viscosity models,
  `fvOptions` that constrain or correct the velocity (such as
  `meanVelocityForce`), and velocity or pressure conditions that need a flux
  corrected by a pressure equation (such as `pressureInletVelocity`). They
  were left out without a message. The quasi-monolithic coupling also warns
  about conditions that switch with the direction of the flow, such as
  `inletOutlet`.
- `newtonQuasiMonolithicCouplingInterface` compiles with PETSc 3.20 and
  older again: it used the `SNESJacobianFn` type, which PETSc added in 3.21.
  The new Clang CI job, which uses Ubuntu 24.04's PETSc 3.19, found it.
- The unity build (`S4F_UNITY_BUILD=1`) compiles with Clang for any number of
  buckets. `symmTensor3rdOrder.H` and `labelSymmTensor3rdOrder.H` now declare
  the explicit specialisations of the static members, such as
  `symmTensor3rdOrder::zero`, that the `.C` files define. Without them, a
  bucket in which `fvMeshQuadrature.C`, `cellLeastSquares.C` or
  `movingLeastSquares.C` came before `symmTensor3rdOrder.C` gave "explicit
  specialization of 'zero' after instantiation" with Clang. GCC accepts this
  code, so CI did not see the error. A new CI job, `buildClang.yml`, builds
  with Clang on OpenFOAM-v2512 for pull requests that change code, both
  conventionally and as a unity build, with PETSc (#784, #456).
- `leastSquaresS4f`: the test that decides whether a cell's face stencil is
  rank-deficient, and so takes the wider point-cell stencil, no longer uses
  `eigenValues(symmTensor)` (#863). Its errors depend on the variant. On
  OpenFOAM.com it treats the stencil tensor as diagonal on cells smaller
  than about 1 cm, and so misses almost every rank-deficient stencil not
  aligned with the axes, which then keeps the face stencil. On larger cells
  a repeated eigenvalue gives a complex root, so about half of the full-rank
  wall cells of a rotated hex mesh take the wider stencil without need and
  fill the log with warnings. On OpenFOAM.org, which sets a complex root to
  zero, about half of those full-rank cells are flagged at every cell size,
  and some stencils stop the run with a fatal "Eigenvalue calculation
  failed" error. On foam-extend almost every rotated full-rank wall cell is
  flagged below about 1 cm, and about half above it. The test now uses the
  closed-form trigonometric eigenvalues of a symmetric tensor, which are
  scale-free and exact for repeated eigenvalues, and gives the same answer
  on every variant. The new `Test-leastSquaresS4fRankTest` application, run
  by the `cooksMembrane` regression test, checks it for cell sizes from
  1e-6 to 1e3.
- The high-order Jacobian (`highOrderJacobian true`) with
  `kExactLeastSquares` or `pointLeastSquares` assembles symmetry-plane faces
  with the coefficient layout of these schemes: the physical neighbours, the
  reflected owner cell and the reflected neighbours, all acting on
  differences from the owner value. The faces were assembled with the layout
  of `movingLeastSquares`, which read coefficients out of range. The answer
  was unchanged, as the Jacobian only preconditions the matrix-free solve,
  but on `plateHole` the solve took 62 Krylov iterations instead of 5. The
  serial `kExactLeastSquares` and `pointLeastSquares` arms of the `plateHole`
  regression test use the high-order Jacobian and check the Krylov
  iterations.
  Found by Li Chen in #807.
- The high-order Jacobian (`highOrderJacobian true`) keeps only the normal
  traction on symmetry-plane faces, as the residual does: the coefficients of
  these faces are projected onto the face normal. They were inserted in full,
  so with `kExactLeastSquares` and `pointLeastSquares`, whose reconstructed
  shear traction on a symmetry face is not zero, the rows of the cells on a
  symmetry plane did not match the residual. With `movingLeastSquares` that
  shear traction is zero and nothing changes. The answer was unchanged, as
  the Jacobian only preconditions the matrix-free solve, but the serial solve
  took 5 Krylov iterations instead of 1 on `plateHole` and 4 instead of 1 on
  `layeredPipe`; their regression tests now allow 3 instead of 20 and 10. On
  OpenFOAM.org the high-order Jacobian now also accepts `symmetryPlane`
  patches, as the reconstruction schemes do; it stopped with an "Unsupported
  patch type" error.
- `nonLinearGeometryTotalLagrangianTotalDisplacement` and
  `nonLinearGeometryUpdatedLagrangian` set the shear traction to zero on
  `symmetryPlane` patches too. They did so on `symmetry`, `solidSymmetry` and
  `slip` patches only, while `linearGeometryTotalDisplacement` does on all
  four, and the high-order Jacobian follows that rule. Only the high-order
  residual with `kExactLeastSquares` or `pointLeastSquares` on a
  `symmetryPlane` patch changes: it now gives the same result as on a
  `symmetry` patch. On `plateHole` with `symmetryPlane` patches and the total
  Lagrangian model, the L2 displacement error of `kExactLeastSquares` drops
  from 1.56e-8 to 8.9e-9 m. The results of `movingLeastSquares` and of the
  second-order discretisations do not change.
- `kirchhoffPlate` solid model: the model stops with an error when the
  faces of the finite area mesh lie on more than one patch of the volume
  mesh. The check compared the patch of the first face with itself, so such
  a mesh was accepted.
- FSI interface mappings (`AMI`, `GGI`, `RBF`, `directMap`) print the
  "Interpolating face values using ..." and "Interpolating point values
  using ..." messages, and the `directMap` "Mapping face values" message,
  only when the mapping's debug switch is on. They were printed on every
  transfer, so at least once in every coupling iteration.
- The `Make/options` of the utilities and boundary conditions inside tutorial
  cases use `SOLIDS4FOAM_ROOT` from the environment when it is set. They
  overrode it with the root found from the case (by searching upwards, or a
  relative path), so a copy of a case outside the solids4foam tree could not
  build them.
- `mokLidDrivenCavity`: the fluid mesh no longer drifts from one lid period to
  the next. The tutorial moves the mesh with `displacementLaplacian` instead of
  `velocityLaplacian`, which adds up the motion of each time step. On the
  coarsest mesh of the verification study (16 x 16, time step 0.2 s) the drift
  halved the smallest fluid cell by t = 70 s, the fluid solves stopped
  converging, and runs could stop with an error in the solid solver (#891).
  The mesh equation is discretised without a non-orthogonal correction, which
  the motion solver would lag by one coupling iteration: on a 128 x 128 mesh
  that correction did not settle, and the mesh motion diverged at t = 8.7 s
  with fixed side walls and the coupling stalled with sliding walls. The mesh
  is also fixed on the side walls instead of sliding along
  them: when sliding, the wall point below each opening rose past the fixed
  corner of the opening and inverted the wall face between them on the
  96 x 96 and 128 x 128 meshes. With fixed walls the fluid mesh passes
  `checkMesh` at every written time from 16 x 16 to 128 x 128. The midpoint
  peak of the tutorial rises by 1.3% (to 0.292 m) and the mean by 0.7%, and
  the OpenFOAM.com and OpenFOAM.org references of `regressionTest.sh` are
  re-recorded.
  `regressionTest.sh` also checks the drift.
- `mokLidDrivenCavity` no longer runs on foam-extend, whose results differ from
  those of OpenFOAM.com and OpenFOAM.org by more than the regression tolerances
  (#926); its foam-extend regression references are removed.
- `linearGeometryTotalDisplacement` now refuses `solvePressure` with the
  high-order Jacobian, as the total-Lagrangian solver does: that Jacobian
  reconstructs the shear modulus from the implicit stiffness assuming
  impK = (4/3)μ + K, which is negative for the mixed formulation.
- `collapsibleChannel`: the `Allrun` stops with an error if `setPoiseuilleFlow`
  does not build or does not run. It carried on, and the solver started from
  a fluid at rest instead of the Poiseuille flow.
- `collapsibleChannel`: copies of the case can be started at the same time.
  They relinked one `setPoiseuilleFlow` executable in `FOAM_USER_APPBIN` while
  others ran it, so some failed or started from a fluid at rest. The
  executable is now built in the case, and the `Allrun` also stops if the
  initial `U` and `p` were not set.
- Tutorials that build a library in their `src` directory can be run from a
  copy outside the solids4foam tree on every variant: the installed
  `solids4FoamScripts.sh` sets `SOLIDS4FOAM_ROOT` to the source tree it was
  built from. If the source tree is not found, the build stops and says to set
  `SOLIDS4FOAM_ROOT`, where it failed before with errors such as "undeclared
  identifier 'mathematicalConstant'" (#693). The `Allrun` scripts of
  `decayingTaylorGreenVortex`, `contactPatchTest`, `curvedCantilever`,
  `hotCylinder`, `squarePlate`, `manufacturedSolution` (hyperelasticity) and
  `LandEtAl2015/problem3` now stop when their library or utility does not
  build.
- `cylinderInChannel`: `./Allrun shortOutlet` runs on the short channel with
  foam-extend too. It ran on the full channel there, so no flow came back
  through the outlet (#733). The new `solids4Foam::subsetMesh` in
  `solids4FoamScripts.sh` puts the reduced mesh in place on every variant.
- `narrowTmember`: `./Allrun segregated` has its own `system/fvSolution`. It
  stopped with "Unknown symmetric matrix solver type petsc" (#882).
- `twistingHemisphere`: the README gives the results of the current solver.
- The high-order face quadrature keeps the split of each face into triangles
  when the mesh moves. `fvMeshQuadrature` chose the split again from the moved
  points each time the least-squares data were rebuilt. On OpenFOAM.com and
  foam-extend the split of a quadrilateral starts at its largest angle, which
  flips between nearly equal angles, so the face quadrature points moved to
  other places on the face. `nonLinearGeometryUpdatedLagrangian` with
  `highOrderResidual` rebuilds the data every time step and accumulates the
  deformation gradient at the face quadrature points, so it attached the
  stored gradient to other points: on the hexahedral `blockPunch` mesh about
  two thirds of the faces were split differently after a step. The split,
  including the fallback to a face-centre split, is now chosen once and kept
  until the topology changes. Results without mesh motion are unchanged, and
  triangular faces were not affected. The quadrature stops if the stored split
  no longer matches the faces, and warns when a face has become concave so
  that a triangle of its split has folded over, as the integrals over that
  face are then too large.
- `nonLinearGeometryUpdatedLagrangian` with `highOrderResidual` stops when a
  run is continued from a time other than the first. It accumulates the total
  deformation gradient at the face quadrature points over the run but does not
  write it, so a continued run started it again from the identity and silently
  computed a different solution.
  `nonLinearGeometryTotalLagrangianTotalDisplacement` with `highOrderResidual`
  is not affected: continued from t = 0.5 s, `blockPunch` matches the
  uninterrupted run to round-off.
- Tutorials decomposed with Scotch no longer change their decomposition from
  run to run because of Scotch's threads. Scotch 7 maps the graph with one
  thread per core by default, and the resulting decomposition, and hence the
  parallel results, could vary; e.g. the fluid of `blobInTreacle` was
  decomposed 7 different ways in 8 runs. `solids4FoamScripts.sh` now sets
  `SCOTCH_PTHREAD_NUMBER=1` unless it is already set.
- The viscous term of the wall pressure conditions `movingWallPressure` and
  `elasticWallPressure` (`viscousTerm yes`, the default) and of the
  `newtonIcoFluid` wall pressure gradient (`momentumBalanceWallPressure`,
  used by the quasi-monolithic coupling) is evaluated at the wall faces by
  `wallNormalMomentum`. It was the normal component of the finite volume
  viscous operators in the wall cells, which does not converge to the exact
  value: it has an O(1) truncation error on orthogonal meshes and an O(1/h)
  one on non-orthogonal moving walls, so the wall pressure was at best
  first-order accurate. The face evaluation uses `-nu n & curl(curl(U))`,
  with the normal curl from the circulation of the wall vorticity round each
  face, and needs only wall values and the wall-cell velocity. Wall faces
  whose normals are more than 45 degrees apart are not fitted together, so
  that a point on a sharp edge of the wall (e.g. a corner of the Turek-Hron
  flag) has one value per side. In parallel, the fits at the edges of the
  patch use the faces of the whole patch, so that the term does not depend
  on the decomposition. The geometry of the fits is stored and recalculated
  only when the wall moves or its topology changes. The prescribed gradient
  is first-order accurate and the pressure increment across the wall cell,
  `g/deltaCoeffs`, second order on smooth meshes, also on curved,
  non-orthogonal and axisymmetric walls and at convex sharp edges
  (`applications/test/wallNormalViscousTerm`); on non-orthogonal meshes the
  wall value also depends on `k & grad(p)`, with `k` the tangential offset
  of the wall-cell centre, which the conditions omit. Results with these
  conditions change, and the regression references are updated: the
  `beamInCrossFlow` Robin variant's tip displacement and force by -0.8% and
  -1.0% (from 1.7% and 1.5% above the IQN-ILS values to 0.9% and 0.4% above
  them), and the `blobInTreacle` quasi-monolithic end displacement and force
  by -0.6% (from 0.11% and 0.75% to 0.46% and 1.4% from the partitioned
  values, whose zero-gradient interface pressure is first-order accurate). The
  gradient is not first-order accurate on faces whose neighbours do not
  determine a quadratic fit, e.g. on a bevel two cells wide between sharp
  edges: they take a filtered fit with bounded coefficients, also where the
  value was extrapolated linearly from the points of the face. The debug switch
  `wallNormalMomentumFitGeometry` prints the number of these faces.
- `nonLinearGeometryUpdatedLagrangian` with `highOrderResidual` applies the
  pressure of a `solidTraction` boundary along the deformed face normal. It
  applied it along the normal at the start of the time step, so the load
  direction lagged one time step behind the deformation. The low-order
  residual and the total-Lagrangian models were not affected. With the
  `blockPunch` `highOrder` settings, `polynomialOrder 3`, on the tetrahedral
  mesh and switched to this model, the lag made the solution unstable at the
  punch, and the run stopped with a negative Jacobian at t = 0.9 s. It now
  runs to t = 1 s. Results with a pressure on a boundary that rotates change:
  with `polynomialOrder 2` the `blockPunch` punch displacement at t = 1 s
  moves from 0.3770 to 0.3809, against 0.3793 with
  `nonLinearGeometryTotalLagrangianTotalDisplacement`.
- solids4foam compiles again on macOS disks that ignore capitals in file names,
  the default there (#959). `coupledPressureDisplacementSolid/correctPhi.H`,
  which nothing used, was found in place of OpenFOAM's `CorrectPhi.H`, and is
  removed.
- `nonLinearGeometryUpdatedLagrangian` with the implicit segregated algorithm
  updates the `DD` boundary conditions at the start of each time step, as the
  total displacement models do. The first corrector of a step used the
  boundary values of the previous step, so a time-varying load, such as the
  prescribed displacement of `cylinderExpansion`, gave it a zero residual. The
  current convergence check hid this by always running at least three
  correctors; `checkConvergence`, which this model is to use (#606), stopped
  the first time step after one corrector with `DD = 0`. Iteration counts and
  results are otherwise unchanged.
- FSI with the `RBFMeshMotionSolver` fluid mesh motion solver: the fluid
  interface points now follow the solid interface point motion exactly. The
  solver interpolated the motion from the interface face centres, or from the
  subset of control points the coarsening kept, so the fluid and solid
  interfaces did not match and the coupling iterations could stall:
  `perpendicularFlap` stopped in its first time step after 100 coupling
  iterations, with the residual held at 0.029. It now takes 1.3 iterations per
  time step on average. The RBF coupler passes the point motion, and the solver
  imposes it on the moving patch points, consistently across processors.
  `faceCellCenters no`, which stopped on an assertion with the coupler, also
  works. `perpendicularFlap` and `TurekHron2006` gain an `./Allrun rbf`
  option, and the `perpendicularFlap` regression test an `rbf` arm. Results
  of cases that use the RBF solver change slightly: the `channelLeaflet` tip
  displacement at t = 1 s moves by up to 1.1%, and its regression references
  are updated. Fix by Željko Tuković.
- `linGeomTotalDispSolid` with `solutionAlgorithm PETScSNES` stops on a 2-D
  mesh whose empty direction is not z. Its SNES unknowns are the x and y
  components of `D`, so on, e.g., an x-z mesh it solved the empty y
  component and never the z component.
- `newMovingWallVelocity` runs with solvers that do not register `grad(U)`,
  such as OpenFOAM's `pimpleFoam` on a moving mesh, where OpenFOAM.com never
  caches gradients. It stopped on the first step with "failed lookup of
  grad(U)"; it now calculates the gradient itself when none is registered.
  Results with the solids4foam fluid models, which register `grad(U)`, are
  unchanged.
- `linearElasticMisesPlastic` and `neoHookeanElasticMisesPlastic` return to
  the right yield stress outside the range of a two-point hardening table
  (#920). They used the slope of the table past its ends, so with
  `outOfBounds clamp` or `warn` the stress was too high: by 20% in a check
  with a slope of 10 GPa and a table that ends at a plastic strain of 0.01,
  and by 30% in one large step. `outOfBounds error` did not stop the run in
  the step that passed the end. Cases whose plastic strain stays within the
  table are unchanged, except as in the next entry. The new test application
  `Test-misesPlasticHardeningTable` checks both laws.
- `neoHookeanElasticMisesPlastic` multiplies the slope of a two-point
  hardening table by `J` in its closed-form return, as it does the yield
  stress. Results change slightly for cases with a sloping two-point table
  where `J` differs from 1: with a slope of 10 GPa, the stress in a check
  changes by 0.02% at `J = 1.003` and by 0.12% at `J = 1.02`. Tables of three
  or more points, and of constant yield stress, are not affected. The law
  also warns when its plasticity Newton loop reaches `NewtonMaxIter`; the
  warning was never printed.
- The smoke test of `Alltest` fails a case if a program ends with a non-zero
  exit code or cannot start, also in parallel. It passed `pipeClosedLoop` on
  machines with fewer than 8 slots, where `mpirun` did not start the solver.
  `solids4Foam::runParallel` marks a failed run in its log with `ERROR`, as
  `solids4Foam::runApplication` does, and `pipeClosedLoop` runs on 2 processes
  by default instead of 8.
- `3dTube`: the regression test of a restart with the `backward` scheme uses
  this scheme in the solid too, and the run must reach its end time. With
  `backward` in the fluid only, it diverged in the second time step, and the
  test compared the old-time velocity of the first step, which is zero.
- `heartValveInDuct`: on macOS, `Allrun` refined the mesh twice although
  `REFINE_LEVELS` is 0 by default, as `seq 1 0` counts down there. The run then
  took much longer, and the regression test failed.
- The `tutorials/Alltest` smoke test also limits the solver settings in the
  variants of `fvSolution` and `solidProperties`, such as
  `solidProperties.segregated`. A case whose `Allrun` copied a variant over
  the modified file ran to full convergence: `multiMaterialPlate` took about
  three minutes for its one time step, half of the whole smoke test on
  OpenFOAM-v2512 without PETSc. It now takes 4 s.
- The `addTinyPatch` and `splitPatch` utilities, and the halo-depth estimate of
  the high-order least-squares stencil in parallel runs, no longer read
  destroyed memory. Each bound a `const vectorField&` to the temporary
  `subField` that `polyPatch::faceCentres()` or `polyPatch::faceAreas()`
  returns, so the reference outlived the object it pointed to. They now copy
  the field. GCC 13 reports this as `-Wdangling-reference` (#779).
- `solids4Foam` stops with an error when a run continues from a written time
  that holds the old-time fields of a restart but not its time state
  (`<time>/uniform/time`), as after decomposing a time region by region
  (`decomposePar -region`), which does not copy `<time>/uniform`. The time
  index then restarted from zero and the models continued as a new run
  (first-step time schemes, restart fields not read, quantities recomputed
  on the deformed mesh), a plausible but different solution (#740). On
  OpenFOAM.com, decompose all regions in one call with `-copyUniform`, e.g.
  `decomposePar -regions '(fluid solid)' -copyUniform -time <time>`. With
  versions older than v2512, this also needs the file
  `constant/regionProperties` with the entry
  `regions ( fluid (fluid) solid (solid) );`. The
  `perforatedPlate` regression test checks that a serial or parallel restart
  without the time state is refused.
- `leastSquaresS4f` on OpenFOAM.org and foam-extend: each field now has its
  own least-squares vectors, as on OpenFOAM.com (#634). There was one set per
  mesh, built for the first field whose gradient was taken. A second field
  with other boundary conditions, such as `p` after `D` in the mixed
  displacement-pressure solid models, used the wrong vectors in the cells
  next to the boundary, where even the gradient of a linear field was wrong.
  Results of such cases change on these two versions and agree better with
  OpenFOAM.com, whose results are unchanged. On foam-extend, the vectors are
  also constructed again after a change of the mesh topology: they kept the
  size of the old mesh, which gave wrong gradients or stopped the run.
  `Test-leastSquaresS4fGrad` checks two fields with different settings, also
  after removing cells (`-removeCells`), and the `ellipticPlate` regression
  test runs it on every version.
- `leastSquaresS4f` on a moving mesh with the foam-extend-4.1 release (`v4.1`,
  October 2019): the least-squares vectors were calculated with the
  interpolation weights of the mesh before the move (#950). That release
  updates the mesh objects before `fvMesh` clears its weights, which
  foam-extend corrected in November 2019. The vectors are now calculated at
  their first use after the mesh has moved, and no longer inside
  `movePoints()`, on every version. Results change with that release only, and
  slightly: in `twistingHemisphere`, the residuals differed from the fifth
  digit, and the momentum loop did not converge at t = 4.4. It now converges
  in every time step there too, so the case no longer sets `stopOnError no`.
- Two-dimensional cases in parallel where a processor holds no cells of a
  region, e.g. of the solid in a coupled fluid-solid decomposition: the 2-D
  point correction of the solid models, the fluid-solid interface and the
  `perturbMeshPoints` and `smoothlyDistortMeshPoints` utilities stopped there
  ("Cannot determine normal vector") or, on OpenFOAM.com, deadlocked after
  mesh motion. They now use `twoDPointCorrectorS4f`, which evaluates the mesh
  directions on every processor and applies OpenFOAM's `twoDPointCorrector`
  only on processors holding cells. `perturbMeshPoints` also takes the same
  number of correction iterations on every processor; it still does not
  synchronise points shared between processors, so of its parallel runs only
  those in which one processor holds all the cells are supported. Serial runs
  and decompositions in which every processor holds cells are unchanged.
- The PETSc SNES solution vector of `linearGeometryTotalDisplacement` and
  `nonLinearGeometryTotalLagrangianTotalDisplacement` is seeded from the
  displacement (and pressure) on every time step, not only after a
  predictor, so that initial conditions, restarts and fields set from
  outside (e.g. fluid-solid mesh motion) are no longer overwritten by a stale
  solution vector; on a restart the vector was zero.
- `pimpleFluid` on OpenFOAM.com: on a moving mesh, the flux is relative to the
  mesh motion in every pressure corrector, as in `pimpleFoam` and in
  `pimpleFluid` on the other forks. It was absolute from the second corrector
  on, also in v2.4. This affects cases with a pressure condition that reads the
  flux (`windkesselPressure`, `backflowStabilisedOutletPressure`,
  `totalPressure` and similar) on a patch that moves. With
  `windkesselPressure`, the outlet pressure drifted away from the correct
  value, faster for smaller time steps, without a message: such cases should be
  run again. Other cases do not change. The new test case
  `applications/test/windkesselMovingOutlet` compares the outlet pressure with
  the exact solution.
- `IQNILS`: `qrSolveTolerance` is relative to the norm of each secant column
  instead of the largest one. With the tolerance raised, e.g. to the `1e-3` of
  the `collapsibleChannel` tutorial, the newest secants were dropped once the
  residual had fallen by about that factor, and the iterations stalled there.
  A case that sets `qrSolveTolerance` now drops fewer secants for the same
  value, so its number of coupling iterations and, slightly, its results can
  change (by 0.1% of the peak displacement in `collapsibleChannel`). The default
  stays `1e-10`, for which the ring and Turek-Hron FSI1 cases need about as
  many iterations as before. The least-squares solution is also stable for
  nearly dependent secants, whose update could invert cells. The
  `manufacturedSolutionFSI` tutorial gains an `./Allrun iqnils` option, which
  its regression test runs to check this.
- The coupled mesh motion warns about a mesh motion diffusivity that is so
  large on the interface that the mesh motion solver stops too early, usually
  after one iteration, so that the fluid mesh lags the interface and the
  coupling needs more iterations or does not converge. `inverseDistance` is
  such a diffusivity with OpenFOAM.com v2312 to v2512 and v2612, but not with
  v2606, OpenFOAM.org or foam-extend. Use `inverseFaceDistance` instead, as the
  `manufacturedSolutionFSI` tutorial does.
- `nonLinearGeometryUpdatedLagrangian`: the displacement `D` on traction and
  contact patches no longer gains an error in each time or load step (#992).
  The error came from the difference between the applied traction and the
  traction of the stress on the patch. It was added to the displacement
  increment in each step, so it grew with the number of steps. v2.4 has the
  fault too.
  - On foam-extend, with one material, the error also moved the mesh, so
    results change with this model. With the steps of the tutorials, the
    change is about 1% or less where the steps converge. Runs with many small
    steps could give wrong results or stop.
  - On the other variants, and on foam-extend with several materials, only the
    output on these patches changes: `D`, the velocity and the acceleration,
    and the displacements that `solidDisplacements` and
    `solidForcesDisplacements` report. Fluid-solid interaction with the Robin
    condition `elasticWallPressure` uses the acceleration.
  - The same applies to the tangential displacement on
    `fixedDisplacementZeroShear` and `normalDisplacementZeroShear` patches.
  - The PETSc SNES algorithm was not affected on traction patches.
- `IQNILS` with `combinedCouplingSystem yes` updates the acceleration and the
  pressure of the `elasticWallPressure` condition in every coupling iteration,
  and synchronises the interface displacement between processors. It did
  neither, so Robin-Neumann coupling converged to a wrong solution without a
  warning (#974).
- `womersleyTube`: the initial solid displacement on the `interface` and
  `outer` patches read the face centres through a dangling reference to a
  temporary, which intermittently gave NaN or wrong values and stopped the
  run at start-up with a floating-point exception (seen with Clang on
  macOS) (#765).
- `solids4Foam` no longer reads freed memory at exit. The properties
  dictionaries, such as `solidProperties`, were renamed before they were
  written as `*.withDefaultValues`, but `Time` kept their old names, and so
  referred to them after they were deleted. The run could crash after `End`;
  its results were not affected (#849).
- The `BDF` ddt scheme of order 3 to 6 on OpenFOAM-v2312: a run that was
  itself continued from a written time wrote wrong values for the second and
  older old-time levels, such as `U_0_0`, and a run continued from its results
  used them. The affected runs are those that were restarted at least twice,
  in serial or parallel, on a static mesh. OpenFOAM-v2312 keeps the copy of
  the level that was read first registered, and writes it. Other versions, the
  orders 1 and 2, the `backward` scheme and the displacement of the solid
  models are not affected, and no release has the scheme yet.
- `optionalFixes/README.md` describes how to restore the original
  `backwardDdtScheme.C` of OpenFOAM.com if it was replaced for solids4foam v2.4
  or older, and `Allcheck` (with `S4F_NO_FILE_FIXES=0`) prints a note if it
  finds the replacement. With it, solid models that use the `backward` `d2dt2`
  scheme give different results in the first time steps.
- `womersleyTube`: `Allrun` now exits with the failing step's status when
  meshing, decomposition, the solver or reconstruction fails. It returned 0
  before, because the final optional plotting step set the status.
- `cavityFlexibleBottom`: the fluid continuity flux, `flux(HbyA)`, is now
  skew-corrected. It fell back to `default linear`, and on the strongly
  deformed mesh at the plate ends its slowly converging error put the
  extrapolated interface force 0.054% from independent solutions (SU2 with
  CalculiX, FEniCSx); with skew correction they agree to 0.003%. Other
  partitioned FSI cases on strongly deformed meshes may need the same entry.
- `movingWallPressure` (#721):
  - It now works in enclosed fluid domains, where no boundary fixes the
    pressure; it stopped in `adjustPhi` ("Continuity error cannot be
    removed"). `pimpleFluid` now adds the flux of the prescribed gradient
    to the predicted flux after `adjustPhi`, whose check needs a vanishing
    net boundary flux, and updates the condition just before, so that this
    flux and the pressure equation use the same gradient. With
    `movingWallPressure` instead of `zeroGradient` on the interface,
    the IQN-ILS amplitude loss of `ringAddedMass` (2.1% per period on the
    coarsest mesh at the strong level) disappears, as with Robin-Neumann
    coupling.
  - `ringAddedMass` gains `./Allrun movingWallPressure` (IQN-ILS with
    `movingWallPressure` on the interface of its enclosed fluid domain),
    which its regression test runs: it must finish without an `adjustPhi`
    error, and the ratio of the second to the first displacement peak must
    be one to 1e-3 (with `zeroGradient` IQN-ILS loses 0.57% in this half
    period).
  - It includes the viscous term of the wall-normal momentum equation,
    `n & (laplacian(nuEff, U) + div(nuEff*dev2(T(grad(U)))))` in the wall
    cells, and on OpenFOAM.com the normal fvOptions momentum source, by
    default. **This changes the results of existing cases.**
    `viscousTerm no` restores the earlier condition, which prescribes only
    the acceleration term; with a fixed-pressure boundary it reproduces the
    earlier results exactly.
  - Any velocity condition can be used with it: the acceleration is that of
    `newMovingWallVelocity`, or else the time derivative of the boundary
    velocity. The density comes from the `rho` field or the fluid's
    `transportProperties`, which are no longer read from disk at every
    update.
- `elasticWallPressure` (Robin-Neumann coupling) includes the same viscous
  and source terms by default: the Robin condition uses the solid normal
  acceleration minus these terms, and `pimpleFluid` and `interFluid` add the
  corresponding flux, so that the converged interface flux still equals the
  mesh flux. **This changes the results of existing Robin-Neumann cases.**
  `viscousTerm no` restores the earlier condition exactly. The terms are
  evaluated for both conditions by the new `wallNormalMomentum`.
- Function objects of solids, all also in v2.4:
  - `solidForcesDisplacements`: in parallel, the displacement was the average
    over the faces of the master processor only, or zero if it has none. It is
    now the average over all faces of the patch, as in serial. The forces were
    right.
  - `solidPointStress` and `solidPointTemperature`: in parallel, the output was
    zero unless all processors share the point.
  - `solidPointTemperature` no longer stops the run on OpenFOAM.com.
  - `solidPointDisplacement`, `solidPointDisplacementAlongLine`,
    `solidPointStress` and `solidPointTemperature`: after a restart with
    `nonLinearGeometryUpdatedLagrangian`, which moves the mesh, the point was
    searched in the deformed mesh, so another point could be reported. It is
    now searched in the initial mesh.
- A high-order (face-quadrature) parallel run no longer stops at the end of the
  first time step when a processor holds no cells. The constitutive law manager
  decided from the row count whether a compact integration-point layout was
  cell-based or face-based, and a rank with no cells has no faces either, so
  that rank registered a `compactCell` topology while the others registered
  `compactFace`. The caller of the `CompactListList` stress updates now states
  which kind of layout it passes (#707).
- On OpenFOAM.com and OpenFOAM.org, the non-orthogonal correction of
  `newMovingWallVelocity`, `elasticWallVelocity`, `normalInletVelocity`,
  `paraboloidInletVelocity`, `fixedTemperature`, `normalDisplacement`,
  `solidSymmetry` and, on OpenFOAM.com, the finite-area `clampedMoment` was
  always zero. Each built its correction vector from `fvPatch::delta()` (or
  `faPatch::delta()`), which on these forks is only the normal part of the
  face-cell vector, so removing the normal part left nothing. The correction
  vector is now taken from the face centre minus the cell centre (for
  `clampedMoment`, the edge centre minus the adjacent face centre), which is
  what `delta()` returns on foam-extend, so foam-extend results are
  unchanged. The foam-extend-only conditions that used the same pattern
  (`tractionPressureDisplacement` and `solidCohesive`) were changed in the
  same way for consistency. Cases with non-orthogonal faces on these patches
  change slightly: the `hotSphere` and `perforatedPlate` references were
  re-recorded. `interFluid` now also
  updates the registered velocity gradient after the pressure correction on
  OpenFOAM.com and OpenFOAM.org, as it already did on foam-extend and as
  `pimpleFluid` does, because the corrected velocity conditions read it
  (#748).

- The `neoHookeanElastic`, `neoHookeanElasticMisesPlastic`,
  `MooneyRivlinElastic`, `HolzapfelGasserOgdenElastic` and
  `viscousHolzapfelOgden` laws now give exactly zero stress at the undeformed
  state. Where the compiler fused the multiply-add in `dev()`, `dev(I)` left a
  round-off residual of about `5.6e-17*mu`, which was enough to derail an
  initially unloaded PETSc solve. The identity is now subtracted before
  `dev()`, which leaves the stress algebraically unchanged. The two
  Holzapfel-Ogden laws likewise form their fibre strains from `C - I`, since
  `|N|^2` of a unit fibre direction is not exactly 1 in floating point, and
  `HolzapfelGasserOgdenElastic` now normalises its fibre directions.

- The segregated solid models stop with an error if the residual, the step or
  the solution is NaN or infinite, whatever `stopOnError` is. A NaN residual
  leaves the solution unchanged, so the step norm was zero and passed as
  converged, and the run ended normally with wrong results (#469). The
  fluid-solid and thermal coupling residuals are checked too.
- `solidModel` deletes the mesh it creates; the fault is also in v2.3 and
  v2.4. The mesh stayed in memory, and registered, after the model was
  deleted, so a program that creates more than one solid model in a run, one
  after the other, got the old mesh again. A mesh that the model shares, such
  as the fluid mesh used by the `solids4foamSolidModel` mesh motion solver, is
  left to its owner, as before.
- Solid, fluid and coupled runs no longer end with a segmentation fault on
  foam-extend-4.1 builds later than the `v4.1` release (#979). The results were
  complete, but the exit code was 139, so `solids4Foam::runApplication` and the
  regression tests reported an error. Those builds delete the mesh objects
  while the mesh is being destroyed, which calls a function of a mesh that no
  longer exists. The mesh objects are now deleted directly before the mesh.
  Applications that create their own mesh are safe with the mesh objects of
  solids4foam, but not with those of foam-extend, e.g. of its `leastSquares`
  gradient scheme.
- `fixedDisplacementZeroShear` converges at finite strain with PETSc SNES in
  `nonLinearGeometryUpdatedLagrangian`: the residual updates the boundary
  conditions again after the stress, as the other models do (#386).
- The regression test of the wall-normal viscous term
  (`applications/test/wallNormalViscousTerm`) fails if one of its runs or
  parallel comparisons fails. It printed `FAIL`, but passed.
- `normalDisplacementZeroShear` is treated as `fixedDisplacementZeroShear` in
  every solid model. The finite-strain models and `meshMotionTotalDisplacement`
  left a shear force on the patch, which gave wrong results without a warning,
  and the `leastSquaresS4f` gradient used its boundary value, so PETSc SNES
  diverged. Results of cases that use this condition change, also with small
  strains.
- `IQNILS`: the `preciceStyleCouplingQR` least-squares solve, per interface
  and with `combinedCouplingSystem`, had the wrong sign and moved the interface
  away from the fixed point. With `residualSumPreconditioning`, the residual
  is now scaled like the secant columns. `maxReuseUpdateNormRatio` now limits
  the interface displacement update of every solve that uses secants from
  previous steps, including `couplingReuse` greater than zero, where it
  previously had no effect. With `normalizeCouplingColumns`, the
  `qrFilterTolerance` test now compares like with like, and a zero secant
  column is no longer divided by zero (#587).

- The PETSc SNES residuals of `linearGeometryTotalDisplacement` and
  `nonLinearGeometryTotalLagrangianTotalDisplacement` now update the boundary
  conditions after the stress. `solidSpringDashpot` built its boundary value,
  and so its spring-dashpot traction, from the stress of the previous
  residual evaluation, so the residual depended on hidden state: with a stiff
  spring the matrix-free linear solve diverged or Newton stalled. With
  `leastSquaresS4f` the residual is now a function of the unknowns alone for
  this condition; the `solidSpringDashpot` README lists the conditions for
  which a lag remains. A stiff isotropic spring
  (`kNormal = kTangential = 2e9 Pa/m`) on a pulmonary artery wall now
  converges in at most two Newton iterations per solve, and the
  `cerebralAneurysm` tutorial needs at most two per solve instead of four
  (110 instead of 142 in its 10-step regression test). The
  `solidSpringDashpot` README notes that very stiff normal-only springs may
  still fail to converge.

- With the `implicitSegregated` algorithm,
  `linearGeometryTotalDisplacement` and
  `nonLinearGeometryTotalLagrangianTotalDisplacement` now update the stress
  once at the start of each time step, before the momentum loop (#570). The
  stress was first updated at the end of the first iteration, so a load that
  only the mechanical law supplies, such as a temperature read from
  `TcaseDirectory` or an active tension, was missing from the first residual,
  and the step could be accepted without it. The first such step gave
  `D = 0`, and a step after a tightly converged one could be accepted
  unchanged, one load step behind. The predictor already updated the stress
  and is unchanged, and the hydrostatic stress smoothing (`solvePressureEqn`)
  still skips the update, as it needs the momentum matrix diagonal. Other
  cases change only within the solution tolerance. The
  `hotCylinderPredefinedTFieldMultipleMaterials` regression references came
  from the legacy model, which had the same lag, and are rescaled from the
  second-last temperature to the last.
- `leastSquaresS4f` no longer inverts a singular face-stencil tensor. In a
  cell whose face stencil does not span three directions, for example a
  corner cell bounded by traction patches, the tensor's determinant can round
  to exactly zero, and the division then raised a floating point exception
  on foam-extend, where it stopped the `sphericalCavity` regression test on
  CI (#417). The inverse is not used in such cells, which take the wider
  point-cell stencil. A cell whose stencil is still rank-deficient after
  widening now gets the pseudo-inverse of its tensor, which reproduces a
  linear field in the directions the stencil spans and gives zero along the
  others, and a cell with no admissible stencil at all is a fatal error.
  `sphericalCavity` now runs and is regression tested on foam-extend.
- On OpenFOAM.com, the PETSc SNES residuals of
  `linearGeometryTotalDisplacement` and
  `nonLinearGeometryTotalLagrangianTotalDisplacement` now include the implicit
  part of `fvOptions` sources, e.g. a positive `implicit` coefficient of a
  `vectorSemiImplicitSource` on `D`, which was previously ignored, as it is
  held in the matrix diagonal rather than its source (#283). The matching
  diagonal contribution is also added to the SNES Jacobian. The sign of the
  explicit part was already correct and is unchanged: `fvMatrix` stores an
  explicit source `Su` as `-V*Su`, so a body force through `fvOptions` gives
  the same displacement as the equivalent `g` with both the segregated and
  SNES solution algorithms.
- The explicit inertia term of the solid models now takes its scheme from
  `d2dt2Schemes`, as the implicit term does (#502). OpenFOAM's `fvc::d2dt2`
  looks up `ddtSchemes`, so when the two defaults differed, the PETSc SNES
  residuals, standard and high-order, of `linearGeometryTotalDisplacement`,
  `nonLinearGeometryTotalLagrangianTotalDisplacement` and
  `nonLinearGeometryUpdatedLagrangian`, the old-time inertia term of the
  segregated updated Lagrangian solver, and the solid interface acceleration
  passed to the fluid, used the `ddtSchemes` scheme. Cases in
  which both dictionaries select the same scheme for these terms, e.g. through
  equal defaults, are unaffected; the one tutorial whose defaults differ, the
  hyperelastic `cooksMembrane`, changes by about 1e-9 relative in its
  `petscSnes` variant. The lookup names are unchanged, so a case that sets
  these terms through named entries, or sets `ddtSchemes` but not
  `d2dt2Schemes`, must now give them in `d2dt2Schemes`.
- `pimpleFluid` now applies finite volume options to its momentum and optional
  temperature equations: `fvOptions` in OpenFOAM.com, and `fvModels` and
  `fvConstraints` in OpenFOAM.org, called where the corresponding standard
  solvers call them. Previously they were read and reported but silently
  ignored. In OpenFOAM.org FSI runs, the fluid-solid interface also calls
  `fvModels::preUpdateMesh()` before moving the fluid mesh.
- With OpenFOAM.org, `libsolids4FoamModels` now links `libfvModels` and
  `libfvConstraints`, without which a fluid case with an `fvConstraints` file
  crashed with a segmentation fault.
- `HronTurekFsi3` (now `HronTurek`) no longer diverges once the plate
  deformation is large. With the FSI2 parameters it failed at t = 6.4-6.9 s
  (#489), and with its own FSI3 parameters shortly after its end time (#383).
  With a relaxed first coupling iteration, the fluid saw the plate stop or
  reverse within each time step, and the solid had to converge under a
  first-iteration fluid force of about 250 times the converged one. With the new
  `predictor` default (see Changed), the first-iteration force is close to the
  converged one. The FSI2 variant now runs to t = 15 s and FSI3 to t = 10 s.
  Between t = 2 and 6 s the mean number of coupling iterations per time step
  drops from 8.6 to 4.4 for FSI2 and from 13.0 to 9.0 for FSI3.
- `Aitken` coupling: the adaptive relaxation factor of the third iteration of
  each time step was computed from the factor the previous time step ended
  with, rather than from the fixed `relaxationFactor` applied in the second
  iteration, so the first adaptive factor could be overestimated many times.
  It now starts from the factor applied. This can cost iterations where the
  carried-over factor happened to suit the case: `cavityFlexibleBottom` needs
  1.43 instead of 1.34 coupling iterations per time step. With the predictor,
  `Aitken` and `fixedRelaxation` also log the factor of 1 used in the first
  iteration, rather than `relaxationFactor`.
- `fillingElasticContainer`: `./Allrun aitken` failed, as it selected a
  `constant/fsiProperties.aitken` that did not exist. The Aitken setup is now
  in that file, and `constant/fsiProperties` is a link to the selected
  `constant/fsiProperties.<mode>` (`robin` by default).
- A parallel run in which a region owns no cells on some processors, e.g. an
  FSI case whose solid region is decomposed onto fewer ranks than the fluid,
  no longer aborts (#547). At start-up, the constitutive state set-up took the
  zero-length `cellProcAddressing` and `faceProcAddressing` that
  `decomposePar` writes for such a processor to be missing files; in 2-D
  cases, the solid point displacement correction then failed on those
  processors as they hold no `empty` faces.
- The constitutive state of a solid region, e.g. `solid` in an FSI case, is
  now found when a serial run is continued in parallel, or a parallel one is
  reconstructed and continued in serial. The state files were looked for in
  `<time>/` rather than `<time>/<region>/`, so such a restart stopped, saying
  that the state was not there.
- On OpenFOAM.com meshes with standard processor patches,
  `leastSquaresS4f` now includes point-connected neighbours across processor
  boundaries when it widens the cell gradient stencil. This makes the wide
  stencil reproduce the serial gradient on decomposed tetrahedral meshes.
  On meshes with other coupled patches, such as cyclic patches, a parallel run
  warns once that the gradient of these cells depends on the decomposition.
  When the points move, only the neighbour cell centres are exchanged again:
  the stencil is rebuilt when the topology changes. The `sphericalCavity`
  regression test compares the serial and the two-processor gradients, with one
  material, with two, and on a moved mesh.
- On a restart, the warning that an `elasticWallPressure` (Robin) interface is
  used with relaxed or accelerated coupling was issued for `fixedRelaxation`
  with `relaxationFactor 1` too, as the check ran during the construction of
  the base coupling class.
- The OpenFOAM.com `backwardDdtScheme.C` optional fix was based on the
  upstream file of v2212 and older, so `optionalFixes/Allreplace` replaced
  the v2312 to v2606 file with an older one, which drops the re-evaluation of
  coupled boundaries in `fvc::ddt` and the use of `mesh().thisDb()`. The fix
  is now the upstream file, which is identical in v2312 to v2606, with only
  the start-up change of the scheme. It is kept once, in
  `optionalFixes/OpenFOAM.com`, which replaces the `OpenFOAM-v2012`,
  `OpenFOAM-v2212`, `OpenFOAM-v2312` and `OpenFOAM-v2412` directories, and
  `Allcheck` and `Allreplace` no longer select a directory by version (#519).
  Installations patched with the earlier file are reported by `Allcheck`
  (with `S4F_NO_FILE_FIXES=0`), and `Allreplace` updates them.
- With foam-extend, `pimpleFluid` with `ddtCorr yes` added the whole old-time
  face flux, from `fvc::ddtConsistentPhiCorr`, on installations without the
  `EulerDdtScheme.C` and `backwardDdtScheme.C` optional fixes. That flux suits
  the foam-extend solvers, which keep `ddt(U)` out of the momentum matrix used
  for `H`, but `pimpleFluid` keeps it in, so the old-time flux was counted
  twice. `pimpleFluid` now computes the correction itself: the difference
  between the old face velocity flux and the flux of the interpolated old
  cell velocity, for the Euler and backward ddt schemes, as the optional fixes
  did. Other ddt schemes stop with an error when `ddtCorr` is on.
- The files in `optionalFixes` had their OpenFOAM and foam-extend copyright
  and licence headers replaced by the solids4foam header. They now keep the
  upstream headers, with a note on what solids4foam changed, and the file
  header check skips `optionalFixes`.
- The high-order least-squares reconstruction now rejects axisymmetric
  (wedge) meshes when the solid model is constructed, with an error that
  names the limitation, instead of stopping later with the misleading
  "Empty direction should be vector::Z" (#512). Wedge meshes are still not
  supported; planar 2-D meshes in the x-y plane and 3-D meshes are.
- The fluid models register their velocity and pressure gradients as
  `grad(U)` and `grad(p)`, the names the gradient cache uses, so a case that
  caches them, e.g. `cache { grad(U); }` in `fvSolution`, used the fluid model
  fields as the cached gradients (#479). With OpenFOAM.com v2512, the cache
  updates these in place, but with a limited gradient scheme their
  `calculated` patches kept the unlimited boundary gradient, and the cache
  took their initial zero values as up to date, so the first time step used a
  zero velocity gradient. `pimpleFluid` therefore departed from `pimpleFoam`.
  The fields now have `extrapolatedCalculated` patches (except with
  foam-extend), as the fields the gradient schemes create do, and start out
  of date. Earlier OpenFOAM.com versions, OpenFOAM.org and foam-extend delete
  a stale cached gradient, which could crash `solids4Foam`; there, caching
  `grad(U)` or `grad(p)` now stops with an error that asks for them to be
  removed from the cache. Cases that do not cache these gradients are
  unaffected.
- A dynamic solid with `restart yes` now continues from a restart as the
  uninterrupted run would (#555). Three things differed. OpenFOAM reads the
  old-time levels below the first twice, and the copy kept fails to
  register, so a restarted run did not write `D_0_0`, `D_0_0_0` and `DD_0_0`
  (OpenFOAM.com v2412 and later), or wrote them with the values read at the
  restart (earlier versions, OpenFOAM.org and foam-extend). A second restart
  then lost them, and `backward` `d2dt2` fell back to first order for a
  step. The velocity `U` was created after the first time increment, where
  there is no `U` to read, so the first step was predicted from zero
  velocity. The acceleration `A` used by the `predictor` of the total and
  updated Lagrangian models was not written; it is now written with
  `restart yes`. For `cantileverVibration` with the total Lagrangian model on
  OpenFOAM v2412, the first SNES residual after a restart was up to 30 times
  that of the uninterrupted run, and a second restart was 17% off at the end
  time; the restarted runs are now bit-identical to the uninterrupted one.
- Boundary conditions now write the settings they read, so a run restarted
  from a written time uses the settings of the run it continues (#409).
  `fixedTemperature` lost its `temperatureSeries`, so a restarted run held
  the temperature at its value at the restart time.
  `fixedDisplacement` lost `enforcePointPatchField`, `fixedRotation` (finite
  volume and point) lost `nonOrthogonalCorrections`, and the point
  `solidForce` condition lost the `region` of its `forceField`. In
  foam-extend, `solidRigidContact` wrote its `triSurfaces` entries without
  the `triSurfaces` keyword, so a case using it could not be restarted at
  all; `solidContact` and `solidRigidContact` lost
  `quickReject`; `solidContact` lost `integralNormalGap`, and its point
  distance switches when it has more than one shadow patch;
  `tractionPressureDisplacement` lost `blockCoupled` and `frozenTraction`;
  and `simpleCohesiveZone` lost its separation distances, read
  `oldSeparationDistance` into the current separation distance, and did not
  read back the `initiationTraction` it wrote.
- A case with a `fixedRotation` condition, such as `rigidRotation`, can now
  be restarted with OpenFOAM.com (#409). The condition read its nonuniform
  `value` a second time, which fails once the base class has read it, and
  rejected the old-time fields, such as `D_0`, read on restart.
- The thermal stress of `thermoMechanicalLaw` is now correct in plane stress
  (#137): it was `(1 + 2*nu)/(1 + nu)` times too large, about 23% for
  `nu = 0.3`, because it used the sub-law's bulk modulus, which is modified in
  plane stress for the mechanical stress. A new `thermalKappa()` gives the
  bulk modulus for the thermal stress, `E/(3*(1 - nu))` in plane stress, in
  `linearElastic`, `linearElasticMohrCoulombPlastic` and
  `viscousHookeanElastic`. Plane strain, axisymmetric and 3-D results are
  unchanged. The new `heatedPlatePlaneStress` tutorial checks the
  displacement of a free plate and the stress of a clamped one against the
  analytical solution.
- `leastSquaresS4f`: the warning that cells remain rank-deficient after the
  gradient stencil is widened to point neighbours was repeated every time the
  least-squares vectors were recomputed, which with the updated Lagrangian
  solid models is every time step (#566). It is now issued when the vectors
  are first computed and repeated only if the number of such cells grows on a
  later mesh change, which points to mesh degradation.
- Fixed the parallel scaling of the high-order solid solvers: synchronising
  the processor-face quadrature serialised the face coefficient build across
  ranks, because the lower rank posted buffered sends and the higher rank
  blocked in its receive until the lower rank finished its own build. The
  quadrature data are now exchanged collectively (#662).
- `leastSquaresS4f`: the gradient of a vector or tensor field, such as
  `grad(D)`, was wrong in the cells next to a symmetry plane that does not
  pass through the origin (#712). The vector from a cell centre to its mirror
  image was built by reflecting the cell centre about a plane through the
  origin, so it had the wrong length and, in general, the wrong sign. Results
  change for such cases; symmetry planes through the origin and scalar
  gradients are unaffected. A cell whose centre lies in the plane of its
  symmetry face is now a fatal error instead of a division by zero.
- The high-order least-squares schemes no longer deadlock in parallel when the
  processor patches of the ranks are in a cyclic order, e.g. three ranks that
  border each other with the orders 0: (1 2), 1: (2 0) and 2: (0 1). Their
  exchange of reconstructions across processor patches sent and received one
  patch at a time; every rank now sends on all of its processor patches before
  receiving on any. On foam-extend, the least-squares interpolation from cells
  to points (`newLeastSquaresVolPointInterpolation`), which the solid models
  use there for the point displacement, exchanged its processor-boundary
  addressing in the same way and deadlocked with the same order; it now also
  sends before it receives. The results are unchanged. OpenFOAM.com's
  `decomposePar` writes the patches in ascending order, which never
  deadlocked; foam-extend's need not be ascending. The `plateHole` regression
  test runs `kExactLeastSquares` and `movingLeastSquares` on three ranks with
  the processor patches in a cyclic order, within a time limit.

### Upgrade notes

These notes are for users upgrading from v2.4. The entries above give the
details, most of them marked **Breaking**.

- **Mechanical laws: the `mechanicalConstitutiveLaw` framework is the only
  mechanical model.** The legacy `mechanicalModel` (with
  `dualMechanicalModel`, `solidSubMeshes` and `mechanicalLaw`) is removed. The
  framework reads the same `constant/mechanicalProperties`, so a case whose
  laws were ported needs no conversion of the dictionary:
  - Entries only the legacy laws read, such as `pressureDisplacement`,
    `impKcoeff`, `tangentEps`, `regionName` and `pressureFieldRegion`, are
    ignored with a warning naming them; remove them. The mixed
    displacement-pressure formulation is selected in the solid model, with
    `solvePressure yes`, not with a law's `pressureDisplacement`.
  - `materialTolerance` is ignored, with a note, and the material residual
    is gone.
  - `useMechanicalConstitutiveLawManager` is no longer read: `yes` gives a
    note, and `no` stops the run.
  - Multiple materials are defined per cell by cellZones, as described in
    `src/solids4FoamModels/mechanicalConstitutiveLaw/README.md`.
  - A case with more than one material stops at construction unless
    `fvSchemes` sets `grad(D) leastSquaresS4f;` (`grad(DD)` for
    `nonLinearGeometryUpdatedLagrangian`), the material-aware gradient that
    keeps a cell's stencil within its own material. A v2.4 case using
    another scheme, such as `pointCellsLeastSquares` in `layeredPipe`, must
    change it.
  - Results come from the framework, not the legacy laws. Where a result
    matters, compare it with the one from v2.4.
- **Removed mechanical laws.** `linearElasticCt`, `linearElasticFromFile`,
  `orthotropicLinearElastic`, `GentElastic`,
  `StVenantKirchhoffOrthotropicElastic`, `YeohElastic` and
  `viscoNeoHookeanElastic` are removed, with no replacement, and a case
  selecting one fails to construct its mechanical model. Each may return with a
  tutorial and a regression case (#457; #458 for the two orthotropic laws).
  Three laws removed with them, `diffusionElastic`, `diffusionHyperElastic` and
  `isotropicFungElastic`, have since been ported to the framework and can be
  selected as before; the `diffusivity` entries of the two diffusion laws move
  from the law to the `dynamicMeshDict`. The `abaqusUMATs` library and its
  `plateHoleTotalDispUMAT` tutorial are removed; the `abaqusMeshToFoam` and
  `foamMeshToAbaqus` utilities remain.
- **Removed solid models.** `weakThermalLinearGeometry`,
  `vertexCentredNonLinTotalLagGeometry`, `unsLinearGeometry`,
  `unsNonLinearGeometryTotalLagrangian`,
  `unsNonLinearGeometryUpdatedLagrangian` and
  `coupledUnsLinearGeometryLinearElastic` are deleted.
  `thermalLinearGeometry` may cover the problems the first was written for.
  `nonLinearGeometryUpdatedLagrangian` no longer supports `solvePressure`:
  use `nonLinearGeometryTotalLagrangianTotalDisplacement`.
- **Removed stabilisation and dynamic mesh models.**
  - The `gradDiv` and `volStrainRate` stabilisation models are removed, and a
    case selecting one stops at construction. Use `alpha`, `laplacian`,
    `diffStencilLaplacian`, `RhieChow` or `JamesonSchmidtTurkel`; the
    `physicalDamping` mode of `volStrainRate` has no direct replacement.
  - The foam-extend `cellRemovalFvMesh` dynamic mesh and its `epsilonPEq`
    cell removal law are removed, with no replacement.
  - The foam-extend `newDynamicBodyFvMesh` dynamic mesh is removed. Select
    foam-extend's own `dynamicBodyFvMesh`, which reads the same entries, and
    rename `newDynamicBodyFvMeshCoeffs` to `dynamicBodyFvMeshCoeffs` in
    `constant/dynamicMeshDict`.
- **Removed boundary condition.** `displacementOrTraction` is removed, and a
  case selecting it stops with an unknown patch field type. Use
  `solidTraction` for a traction, `fixedDisplacement` for a displacement, and
  `fixedDisplacementZeroShear` or `normalDisplacementZeroShear` for a normal
  displacement with zero shear traction. A patch that combined them by face
  must be split. There is no replacement for the other mixed cases, such as a
  tethered boundary, with one tangential displacement component fixed and
  the traction given in the others, or a normal traction with a fixed
  tangential displacement (#511).
- **Convergence entries and output (#606).** No solid model reads
  `solutionTolerance` or `alternativeTolerance` any more.
  - `linearGeometryTotalDisplacement`,
    `nonLinearGeometryTotalLagrangianTotalDisplacement`,
    `nonLinearGeometryUpdatedLagrangian`, `thermalSolid`,
    `thermalLinearGeometry`, `poroLinearGeometry`, `kirchhoffPlate` and
    `coupledPressureDisplacementSolid` stop with an error when a case still
    sets either of them, or, for the two thermal models,
    `absoluteTemperatureTolerance`. Remove them and set `rTol`, `aTol` and
    `sTol` instead; `coupledPressureDisplacementSolid` reads only `sTol`,
    which takes the former `solutionTolerance`. For
    `nonLinearGeometryUpdatedLagrangian`, the former `solutionTolerance`
    corresponds to `aTol` and the former `alternativeTolerance` to `sTol`; the
    default values are much stricter.
  - `nonLinearGeometryUpdatedLagrangian`, `thermalSolid`,
    `thermalLinearGeometry`, `poroLinearGeometry` and `kirchhoffPlate` now
    check convergence with `checkConvergence`, which by default stops the run
    when a time step reaches `nCorrectors` or diverges. In v2.4 such a step
    only printed a warning and the run went on. Set `stopOnError no` in the
    solid model's coefficients to keep the old behaviour.
  - The `residualFile` option is removed, and no solid model writes
    `residual.dat` any more; a case that still sets it runs without the
    file. The per-iteration `Corr, res, relRes, matRes, iters` output and the
    end-of-run convergence summary are gone too. Scripts that read the solid
    residual output need rewriting for the `checkConvergence` output.
- **Poroelasticity.** The pore pressure field of `poroLinearGeometry`, and the
  default `pressureFieldName` of the `poroMechanicalLaw` law (still selected by
  that name), is now `porePressure`, not `p`. Rename `0/p` to `0/porePressure`,
  and the field name inside it, and every `p` entry of the case to
  `porePressure`: in `fvSchemes`, for example `ddt(p)` and `laplacian(p)`, which
  a case with `default none` needs; and in `fvSolution`, the `p` solver and
  relaxation factors.
- **Mohr-Coulomb plasticity.** Results of `linearElasticMohrCoulombPlastic`
  with plastic flow differ from v2.4, which could return the stress to the
  wrong part of the yield surface (#936). In `stripFooting` at 3.4 times the
  cohesion, the corrected law alone makes the largest displacement 20% larger.
  Rerun and recheck such cases.
- **Restarts.** Continuing a run from a later time now stops with an error if
  the fields that a consistent restart needs were not written and the solid
  model's coefficients do not set `restart`. v2.4 continued with part of the
  solution missing. Set `restart yes` from the start of a run that will be
  continued; `restart no` continues without these fields, which is acceptable
  only for a material without history. A v2.4 run of a history-dependent
  material cannot be continued, as the laws store their history in new files.
- **Fluid-solid interaction.**
  - `fixedRelaxation`, `Aitken`, `IQNILS` and `thermal` now stop with an error
    when a time step reaches `nOuterCorr` without meeting
    `outerCorrTolerance`. v2.4 went on to the next time step. Increase
    `nOuterCorr`, or `outerCorrTolerance` if the residual has stalled just
    above it. `allowUnconvergedCoupling yes` in the coupling coefficients
    keeps the old behaviour, for debugging.
  - `elasticWallPressure` without `constantHs` adapts its Robin coefficient
    during the run by default (`hsModel secant`), which can change the results
    of Robin-Neumann cases. A patch that sets `constantHs` is unaffected.
    v2.4 used `rho_s*c_p*deltaT`, with `c_p = sqrt(impK/rho_s)`, computed
    once at the start of the run. `hsModel pWaveSpeed` evaluates the same
    expression every time step, so it gives the v2.4 coefficient when
    `ddt(U)` is `Euler`, the time step is fixed and `rho_s` and `impK` do not
    change during the run. With `backward`, `pWaveSpeed` divides the time
    step by `1 + deltaT/(deltaT + deltaT0)` from the second time step on,
    which for a fixed time step gives 2/3 of the v2.4 coefficient; adding
    `hsScale 1.5` restores it from the second time step on. To reproduce the
    v2.4 coefficient on every time step, with any `ddt(U)` scheme or a
    varying time step, set `hsModel constant` and `constantHs` to `c_p` times
    the time step at the start of the run (for a solid with uniform `rho_s`
    and `c_p` on the interface).
  - The `predictor` switch in `fsiProperties` now defaults to `yes`, also for
    `Aitken` and `fixedRelaxation`. Set `predictor no` to recover the
    previous first coupling iteration of each time step.
  - Partitioned coupling stops with an error if the fluid velocity on a
    coupled interface patch is `fixedValue` or `noSlip`. Use
    `newMovingWallVelocity`, or `elasticWallVelocity` for Robin-Neumann
    coupling.
  - `newMovingWallVelocity` and `elasticWallVelocity` take the wall-normal
    gradient of the normal velocity from continuity by default (#670), which
    changes the results of cases with stretching walls. Set
    `continuityNormalGradient no` on the patch to recover the previous zero
    gradient.
  - `movingWallPressure` and `elasticWallPressure` include the viscous term
    by default (#721), which changes the results of existing cases. Set
    `viscousTerm no` to reproduce earlier results.
- **Downstream code.** Code outside solids4foam that used these no longer
  compiles:
  - `solidModel::newDeltaT()` is removed, with no equivalent, as nothing
    called it.
  - `solidModel::mechanical()` is removed: use `mechanicalManager()` in a
    class derived from `solidModel`, where it is protected. Elsewhere, such as
    in a boundary condition, use `solidModel::shearModulus()` or read
    `mechanicalProperties`.
  - `solidModel::displacementMLS()` is now `displacementLeastSquares()`.
  - The protected `solidModel::converged()`, `solutionTol()`,
    `alternativeTol()`, `materialTol()` and `maxIterReached()` are removed:
    use `checkConvergence` (`checkConvergence.H`).
  - `fluidSolidInterface::updateMovingWallPressureAcceleration()` is removed,
    with no replacement: `movingWallPressure` takes the wall acceleration
    from `newMovingWallVelocity`.
  - The private virtual `initialiseSnes()` of `foamPetscSnesHelper` is
    removed: override `customiseSolver(SNES)` instead, which is called
    before every `SNESSolve()`.
  - The `blockCoupledSolids4FoamTools` library is removed, and the
    `enhancedVolPointInterpolation` and `newLeastSquaresVolPointInterpolation`
    classes it held are now in `solids4FoamModels`. Remove
    `-lblockCoupledSolids4FoamTools` and
    `-I$(SOLIDS4FOAM_ROOT)/src/blockCoupledSolids4FoamTools/lnInclude` from
    the `Make/options` of any application or library built against
    solids4foam, and any `libs` entry that names it from a case's
    `system/controlDict`. The v2.4 `solids4Foam` solver and the `src`
    directories of the `cantilever2d`, `plateHole` and `sphericalCavity`
    tutorials used them, so code copied from these needs the change. Delete
    any `libblockCoupledSolids4FoamTools` left in `$FOAM_USER_LIBBIN` by an
    earlier build, as it defines the moved classes a second time.
- **OpenFOAM versions.** OpenFOAM.com versions older than v2312 are no longer
  supported.
- **Renamed and removed tutorials.**
  - `fluidSolidInteraction/HronTurekFsi3` is now
    `fluidSolidInteraction/TurekHron2006`, which runs the FSI1, FSI2 and FSI3
    benchmarks.
  - `solids/hyperelasticity/heartTissueBeam` and `idealisedVentricle` are now
    `solids/hyperelasticity/LandEtAl2015/problem1` and `problem2`, with
    `problem3` added.
  - `tutorials/fluidSolidInteraction-preCICE` is removed: solids4foam's
    preCICE cases are maintained in the preCICE tutorials.
  - The `unsCoupled` variants (the `*.unsCoupled` files) of
    `solids/linearElasticity/cantilever2d`, `ellipticPlate` and
    `narrowTmember` are removed with the
    `coupledUnsLinearGeometryLinearElastic` solid model. Their default
    set-ups use `solutionAlgorithm PETScSNES;`, which gives the same coupled
    solution.
- **Restart files of the law history.** History-dependent laws write their
  restart fields as `<material>_<topology>_<variable>`. Only development
  builds wrote the earlier names with colons: to restart from them, replace
  each `:` with `_` in the file names.

## [v2.4] - 2026-08-24

### Added in v2.4

- Added support for OpenFOAM-v2606, extending compatibility to OpenFOAM-v2312
  through OpenFOAM-v2606, alongside the existing OpenFOAM-9 and
  foam-extend-4.1 support.
- Added a configurable stabilisation framework, including combined
  stabilisation models, volumetric-strain-rate stabilisation, and PETSc SNES
  Jacobian support for JST and even-order schemes.
- Added high-order finite-volume solid mechanics, with high-order
  configurations for `cantilever2d`, Cook's membrane, `pressurisedCylinder`,
  `plateHole`, and `sphericalCavity`
  (<https://doi.org/10.1016/j.jcp.2026.115056>).
- Added a block-coupled incompressible solid formulation
  (<https://doi.org/10.3390/app152312660>).
- Added `decomposeParMonolithic` for consistently decomposing coupled meshes.
- Added adaptive time stepping to `newtonIcoFluid`.
- Added the `solidPressureMinMax` function object and utilities for detecting
  PETSc build state and summarising solver logs.
- Added an optional unity build for `libsolids4FoamModels`, reducing
  compilation time.
- Added validation of the PETSc configuration at build time, continuous
  integration across supported OpenFOAM versions, and a v2512 Docker release
  image.
- Added further tutorial cases and per-tutorial README.md files, including the
  poroelasticity, elastoplasticity, `ellipticPlate`, and one-way cavity cases,
  plus expanded website documentation.

### Changed in v2.4

- Tutorial cases are now stored in the OpenFOAM.com format and converted to
  foam-extend or OpenFOAM.org at run time, rather than the reverse. All three
  variants continue to work; see the upgrade notes below.
- Incremental (updated Lagrangian) solid models now stop with a clear message
  when an initial `D` field is present outside a restart; see the upgrade notes
  below.
- Improved IQN-ILS coupling and simplified FSI region selection.
- Extended `electroMechanicalLaw` with field-based active tension and
  independent fibre tensors.
- Made point-patch enforcement optional in the `fixedDisplacement` boundary
  condition, and made the `fluidModel` fluid-property accessors public.
- Unsupported foam-extend `cyclicGgi` patches now fail with a clear error
  rather than segfaulting during volume-to-point interpolation.
- Expanded regression coverage for solid, contact, FSI, and least-squares
  gradient cases, and added a `Test-leastSquaresS4fGrad` test application.

### Fixed in v2.4

- Fixed a potential segmentation fault when PETSc SNES backs up its solution
  before the first solve.
- Fixed PETSc Jacobian preallocation by creating the Jacobian as a block AIJ
  matrix, resolving segmentation faults with recent PETSc versions.
- Fixed old-time deformation gradient storage in `StVenantKirchhoffElastic`.
- Fixed least-squares gradient evaluation at boundary faces, and ported
  `enhancedVolPointInterpolation` to OpenFOAM-9, correcting rigid-rotation
  cases solved with the updated Lagrangian approach.
- Fixed the sign convention in the even-order Laplacian for the `m == 0` case.
- Fixed boundary condition enforcement in the `diffusionElastic` mechanical law
  and the tabulated acceleration fields in `sonicLiquidFluid`.
- Fixed the `RBFMeshMotionSolver` setup for fluid-solid interaction, and
  documented a verified configuration.
- Fixed `tmp<fvMatrix>` assembly on OpenFOAM.org.
- Fixed the restart behaviour of the `elasticWallVelocity` boundary condition,
  which previously discarded its face-centre history and so restarted with a
  zero interface velocity. The history is now written to, and read from, the
  time directories, and is mapped by `decomposePar` and `reconstructPar`.
- Fixed the restart behaviour of `fluxCorrectedVelocity` boundaries in
  `fluidModel`. As the condition is derived from `zeroGradient`, it does not
  read the `value` entry that it writes, so the normal component of the
  velocity was replaced by a zero-gradient extrapolation on restart. The
  current boundary values of `U` are now re-derived from `phi`, and those of
  its old-time levels, for which `phi` is not written, are read back from the
  time directories.

### Removed in v2.4

- Removed tutorial-specific analytical solution function objects from
  `src/solids4FoamModels`; these now live in case-local libraries within the
  corresponding tutorials.

### Upgrade notes for v2.4

- **Tutorial case format**: tutorial cases are stored in the OpenFOAM.com
  format. Cases copied from the repository run directly on OpenFOAM.com, and
  the `Allrun` scripts convert them for foam-extend and OpenFOAM.org. Local
  copies of older cases are unaffected, but any scripts that assumed the
  foam-extend layout (for example `constant/polyMesh/blockMeshDict`) should be
  updated.
- **Initial `D` field with incremental solid models**: incremental updated
  Lagrangian solid models solve for `DD`, and an initial `D` field alongside it
  can make boundary conditions pick up an inconsistent displacement history.
  Such cases now fail at startup unless the run is an explicit restart. Remove
  `0/D` from affected cases.
- **Tutorial analytical solutions**: if a case or user library referenced an
  analytical solution function object from `libsolids4FoamModels`, link against
  the case-local library in the corresponding tutorial instead.
- **Interface-to-interface mapping and the undeformed mesh**: all
  interface-to-interface mappings (`AMI`, `GGI`, `RBF` and `directMap`) now
  build the interface correspondence from the undeformed mesh points in the
  `constant` instance, rather than from the current interface. This keeps the
  correspondence independent of when it is first constructed, now that the
  cached interface geometry follows the mesh motion and the solid deformation.
  Cases whose mesh changes topology during the run, or whose points are not
  available in the `constant` instance, now fail with an explicit error instead
  of silently building the correspondence from whatever configuration the
  interface happened to be in. Previously only `AMI` read the `constant`
  points, so this affects a wider set of cases than before.

### Related to v2.4

- [`beamFoam`](https://github.com/solids4foam/beamFoam) was released alongside
  the v2.4 update (<https://doi.org/10.51560/ofj.v5.170>). It is developed and
  maintained in a separate repository and is not part of solids4foam itself.

## [v2.3] - 2026-02-04

### Added in v2.3

- Added a Newton-Krylov solid solver, offering improved robustness and
  efficiency compared to traditional segregated solvers.
- Added a PETSc SNES interface for nonlinear solution procedures.
- Added Robin-Neumann coupling support for two-phase flows via the
  `interFluid` fluid model.
- Added the `cavityFlexibleBottom` fluid-solid interaction tutorial and new
  regression coverage for major FSI cases.
- Added the option to install solids4foam via the OpenFOAM package manager
  styro.
- Added README.md files across the tutorials and expanded website
  documentation.

### Changed in v2.3

- Extended compatibility to OpenFOAM-v2312 through OpenFOAM-v2512.
- Improved nonlinear vertex-centred solvers and several FSI tutorials.
- Made optional OpenFOAM source-file fixes opt-in by default.

## [v2.2] - 2025-04-02

### Added in v2.2

- Added support for OpenFOAM-v2406.
- Updated the preCICE tutorial configurations for preCICE v3.
- Added an analytical solution for the square-plate tutorial.
- Added a correction procedure to `perturbMeshPoints` for avoiding poor-quality
  cells.

### Changed in v2.2

- Improved least-squares interpolation at symmetry boundaries and corrected
  the plane-stress bulk modulus.
- Added citation, licensing, contribution, and pull-request metadata, and
  introduced automated Markdown checks.

## [v2.1] - 2024-06-22

### Added in v2.1

- Added conjugate heat-transfer and thermo-fluid-solid interaction support.
- Added segment-to-segment contact to the `solidContact` boundary condition.
- Added unified linear and nonlinear vertex-centred solid models with
  block-coupled, segregated, and explicit solution algorithms.
- Added the general `electroMechanicalLaw` and `poroMechLaw` wrappers and the
  `GuccioneElastic` mechanical law.
- Added further documented tutorials, including Cook's membrane, contact,
  curved-beam, and thermo-fluid-solid interaction cases.

### Changed in v2.1

- Extended support through OpenFOAM-v2312 while retaining OpenFOAM.org and
  foam-extend compatibility.
- Enabled Robin-Neumann fluid-solid coupling across OpenFOAM variants.
- Added the option to write case dictionaries with their default values.

## [v2.0] - 2022-12-20

### Added in v2.0

- Added support for coupling solids4foam to preCICE, including dedicated FSI
  tutorials.
- Added Mooney-Rivlin, Yeoh, isotropic Fung, and Ogden hyperelastic laws.
- Added PETSc-based vertex-centred solid mechanics capabilities.
- Added automated GitHub build testing and published Docker configurations for
  supported OpenFOAM variants.

### Changed in v2.0

- Moved project development from Bitbucket to GitHub and introduced the
  solids4foam website.
- Expanded OpenFOAM.com and OpenFOAM.org support for major features, including
  multi-material solids and solid contact.
- Redesigned the build and tutorial-test scripts for consistent behaviour
  across OpenFOAM variants.

## [v2.0-alpha] - 2022-09-16

### Added in v2.0-alpha

- Published the first preview of the cross-version compatibility work for
  v2.0.
- Added initial GitHub Actions and Docker build coverage for OpenFOAM-v2012,
  OpenFOAM-9, and foam-extend-4.1.

## [v1.1] - 2022-01-26

### Added in v1.1

- Added the `unsIcoFluid` fluid model and the `poroAnisotropicBiotElastic`
  solid model.
- Added Kirchhoff plate capabilities and the `solidTorque` function object.
- Added pressure and traction input from point-cloud data to the solid-traction
  boundary condition.
- Added the `abaqusMeshToFoam` utility for hexahedral Abaqus meshes.

### Changed in v1.1

- Added OpenFOAM-v1912 and Clang 12 compatibility.
- Improved parallel least-squares volume-to-point interpolation and Aitken FSI
  relaxation controls.
- Made Fortran-based Abaqus UMAT support optional.

## [v1.0] - 2021-07-22

- Published the initial solids4foam release for finite-volume solid mechanics
  and fluid-solid interaction simulations.
- Included linear, nonlinear, thermal, poromechanical, contact, and coupled
  solid models with a broad tutorial collection.
- Supported foam-extend-4.0 and foam-extend-4.1, with initial support for
  OpenFOAM-7 and OpenFOAM-v1812.

## [v0.1] - 2016-07-24

- Added the initial solids4foam codebase (then developed on Bitbucket).
- Introduced three working `solidFoam` solid-mechanics solvers.
- Established the foundation for further solids4foam development.

[v2.4]: https://github.com/solids4foam/solids4foam/releases/tag/v2.4
[v2.3]: https://github.com/solids4foam/solids4foam/releases/tag/v2.3
[v2.2]: https://github.com/solids4foam/solids4foam/releases/tag/v2.2
[v2.1]: https://github.com/solids4foam/solids4foam/releases/tag/v2.1
[v2.0]: https://github.com/solids4foam/solids4foam/releases/tag/v2.0
[v2.0-alpha]: https://github.com/solids4foam/solids4foam/releases/tag/v2.0-alpha
[v1.1]: https://github.com/solids4foam/solids4foam/releases/tag/v1.1
[v1.0]: https://github.com/solids4foam/solids4foam/releases/tag/v1.0
[v0.1]: https://github.com/solids4foam/solids4foam/commit/ccc2e752d6620c18f6cd42b38dddfe35c8a168b4
