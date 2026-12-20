---
sort: 10
---

# Inflation and active contraction of an idealised ventricle: `LandEtAl2015/problem3`

## Tutorial Aims

- Demonstrate an anisotropic hyperelastic material with a spatially varying
  fibre direction.
- Demonstrate the `electroMechanicalLaw`, which adds an active fibre tension
  to a passive mechanical law.
- Provide the set-up for problem 3 of the cardiac mechanics benchmark of Land
  et al. [1].

```note
This case requires solids4foam to be built with PETSc, and it only runs with
OpenFOAM.com versions. Otherwise, the `Allrun` script exits without running the
case.
```

## Case Overview

The geometry is the idealised left ventricle of Land et al. [1]: a truncated
ellipsoid, with an endocardial surface of semi-axes `7 mm` and `17 mm`, an
epicardial surface of semi-axes `10 mm` and `20 mm`, and a base plane at
`z = 5 mm`. The same geometry is used, without fibres or active tension, in the
[`LandEtAl2015/problem2`](../problem2/README.md) tutorial.

The base (`fixed` patch) is held fixed. A pressure is applied to the
endocardium (`inside` patch), increasing linearly from zero to `15 kPa` over
the `1 s` of the simulation. The epicardium (`outside` patch) is
traction-free.

The material is defined in `constant/mechanicalProperties`:

- The passive behaviour is the transversely isotropic `GuccioneElastic` law,
  with `k = 2 kPa`, `cf = 8`, `ct = 2` and `cfs = 4`.
- The `electroMechanicalLaw` adds an active tension along the fibre
  direction, ramped linearly to `60 kPa` over `rampTime = 1 s`.
- The fibre direction varies through the wall, from `90` degrees at the
  endocardium to `-90` degrees at the epicardium. The fibre field is created
  by the `setFibreField` utility before the solver is run.

The mesh is created in three steps: `blockMesh` creates a slice of the
ventricle wall, `extrudeMesh` rotationally extrudes it through `360` degrees,
and `createPatch` removes the leftover empty patches. Six mesh densities are
provided in `verification/mesh`, from the coarsest (`1`, the default) to the
finest (`6`).

Two solid formulations are provided, both using the total Lagrangian
finite-strain approach and solved with PETSc SNES:

- `displacement` (default): the displacement-based formulation;
- `pressure`: the mixed displacement-pressure formulation.

A third option, `petscSnesPressure`, is the configuration of the published
mixed-formulation results, described in
[Published mixed configuration](#published-mixed-configuration-petscsnespressure).

## Expected Results

The ventricle deforms under the combined action of the applied pressure and
the active tension along the fibres. The displacement of a point in the wall
is written to the `postProcessing` directory by the `solidPointDisplacement`
function object. On the coarsest mesh with the displacement formulation, the
final displacement magnitude at this point is approximately `0.85 mm`.

The `petscSnesPressure` option compares its deformed apices with the
benchmark results of Land et al. [1]; see
[Published mixed configuration](#published-mixed-configuration-petscsnespressure).

## Published mixed configuration (`petscSnesPressure`)

`./Allrun petscSnesPressure` solves the benchmark as published with the mixed
displacement-pressure formulation. It differs from the two arms above in
four ways (the `displacement` and `pressure` arms first, then
`petscSnesPressure`):

- **Fibre field:** `setFibreField` with the default `rossiLassila` method
  (Laplace-based `t`); then `setFibreField` with `method analyticLand2015`,
  the analytic definition of the benchmark.
- **Bulk modulus:** 16 MPa; then 160 MPa.
- **Load steps:** dynamic (`backward`, rho = 3000 kg/m^3); then quasi-static
  (`d2dt2Schemes steadyState`).
- **Pressure stabilisation:** `RhieChow` (`pressure` arm); then
  `generalisedEvenOrderLaplacian`, m = `laplacianPower` = 2 (counted from
  zero).

The active tension and endocardial pressure ramp together over 100 load
steps. The solid model uses momentum `diffStencilLaplacian` with the published
scale factor 20 and pressure scale factors 0.1 (residual) and 1 (Jacobian),
held in the dictionary rescaled as described below. The
preconditioner and Krylov settings are the published ones (a
lower Schur-complement field split with a BoomerAMG V-cycle per block and a
relative linear tolerance of 1e-3). The published allowance for failed linear
solves, its raised iteration and function-evaluation limits and its looser
step-length tolerance are not used: PETSc's defaults apply, and no failed
linear solve is allowed.

The factors quoted above are those tuned for an implicit stiffness of 2μ. The
solid model's `impK` is (4/3)μ, which multiplies the momentum stabilisation and
divides the pressure stabilisation, so
`constant/solidProperties.petscSnesPressure` holds the momentum factors
multiplied by 1.5 and the pressure factors by 2/3, which gives the same
stabilisation.

The two fibre definitions differ: on the default mesh the analytic fibres
differ from the Laplace-based ones by 12 degrees (median) and up to 25 degrees,
almost entirely because the Laplace transmural coordinate `t` differs from the
analytic one (by up to 0.14). Only the fibre direction enters the material
laws, so the orientation (the sign) of `f0` does not matter.

After the solve, `Allrun` reports the deformed z coordinates of the
endocardial and epicardial apices (the mesh points at z = -17 mm and -20 mm,
through the `endoApex` and `epiApex` function objects: deformed z = z + Dz),
samples the displacement along the undeformed mid-wall line
(`r_s = 8.5 mm`, `r_l = 18.5 mm`, 100 points, written to
`postProcessing/sampleMidLine/1/midLine_D.xy`), and plots the deformed
mid-wall line to `midLine.png` with gnuplot.

| Mesh | Cells | Endocardial apex z (mm) | Epicardial apex z (mm) |
| --- | ---: | ---: | ---: |
| 1 (default) | 1 620 | -11.935 | -15.780 |
| 2 | 12 960 | -12.022 | -15.654 |

| Mesh | Newton iterations | Krylov iterations per solve (mean, max) | Wall |
| --- | ---: | --- | ---: |
| 1 (default) | 435 | 58, 113 | 70 s |
| 2 | 394 | 115, 313 | 22 min |

For comparison, the converged incompressible solution of one participant of
Land et al. [1] (Simula-FEniCS) is -12.35 mm and -15.45 mm; refinement moves
both apices towards it. Every load step converges with no failed linear
solve. PETSc reports two convergence reasons, `CONVERGED_FNORM_RELATIVE`
(`FNORM`, `snes_rtol` 1e-6) and `CONVERGED_SNORM_RELATIVE` (`SNORM`,
`snes_stol`, default 1e-8):

| Mesh | `FNORM` steps | `SNORM` steps | Final/initial norm at `SNORM` steps |
| --- | ---: | ---: | --- |
| 1 | 89 | 11 | 1.1e-6 to 3.7e-4 |
| 2 | 52 | 48 | at most 1.1e-5 |

The `SNORM` steps stop because the Newton update became smaller than 1e-8 of
the solution before the residual reached 1e-6 of its initial value. Why the
residual reduction slows there (for example the accuracy of the matrix-free
differencing, or of the inexact linear solves) has not been established. With
the step-length test disabled (`snes_stol 0`) on mesh 1, all 100 steps stop on
`CONVERGED_FNORM_RELATIVE`, with 448 Newton iterations instead of 435 and no
failed linear solve, and the apices and the mid-wall line are unchanged in
the digits written (six significant figures); full-precision equality was
not tested.

The material law differs from the benchmark in two respects: the bulk
modulus is a large but finite penalty (8e4 times `k`) rather than exact
incompressibility, and `GuccioneElastic` builds `Q` from the isochoric
Green-Lagrange strain, which coincides with the benchmark law only in the
incompressible limit.

Refine with `MESH_NUMBER=2 ./Allrun petscSnesPressure` (about 20
minutes in serial); meshes 3 to 6 are larger still and are not needed for
the tutorial.

## Running the Case

The tutorial case is located at
`solids4foam/tutorials/solids/hyperelasticity/LandEtAl2015/problem3`. Run the
included script from this directory:

```bash
./Allrun
```

The script accepts the following options, which can be combined:

```bash
# Use the mixed displacement-pressure formulation
./Allrun pressure

# Run in parallel (see numberOfSubdomains in system/decomposeParDict)
./Allrun parallel

# Use a finer mesh: 1 is the coarsest and 6 is the finest
MESH_NUMBER=2 ./Allrun

# The published mixed configuration (analytic fibres, 160 MPa, quasi-static)
./Allrun petscSnesPressure
```

The case can be cleaned with `./Allclean`. `./Allrun` stops if the case has
already been run (an application log such as `log.solids4Foam` exists), since
the OpenFOAM `runApplication` function would otherwise skip the applications
and keep the previous results: run `./Allclean` before running again, in
particular before changing the configuration. `./Allrun` links the
`*.<configuration>` files of the selected configuration into place, replacing
what is there, and links the shared `*.default` files only where no regular
file has replaced the link. `./Allclean` removes and restores links only, so a
regular file put in place of a link is kept. With `petscSnesPressure`,
`./Allrun` stops at the first application that fails or does not complete,
naming it, and exits with an error: no dependent application is launched and
nothing is post-processed. It does not check numerical convergence; the
solver log reports it, and `regressionTest.sh` checks it.

## References

[1]
[S. Land, V. Gurev, S. Arens, et al., "Verification of cardiac mechanics
software: benchmark problems and solutions for testing active and passive
material behaviour", Proceedings of the Royal Society A, 471(2184), 20150641,
2015.](https://doi.org/10.1098/rspa.2015.0641)
