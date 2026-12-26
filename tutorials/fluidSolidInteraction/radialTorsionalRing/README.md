---
sort: 12
---

# Radial-torsional FSI of an elastic ring in a viscous annulus: `radialTorsionalRing`

---

Prepared by Sairam Pamulaparthi Venkata and Philip Cardiff

---

## Tutorial Aims

- Provides a finite-amplitude fluid-solid interaction benchmark (neo-Hookean
  solid, convective fluid) with a semi-analytical reference solution.
- Couples radial inflation and torsion through the nonlinear solid response,
  and exercises swirl, wall torque and angular-momentum transport, which the
  other FSI verification cases do not.
- Shows an exact open outer boundary for a swirling, breathing flow (coded
  boundary conditions) and conservation diagnostics written by coded function
  objects.

---

## Case Overview

A neo-Hookean ring, $$A \le R \le B$$ with $$A = 0.5$$ m and $$B = 1$$ m, is
surrounded by a viscous fluid in the annulus $$B \le r \le c$$, $$c = 2$$ m
(Figure 1). The full 2-D annulus is modelled in plane strain, one cell deep,
with a conformal interface at $$r = B$$. The inner surface of the ring is
rotated by $$\alpha_A(t)$$ (`fixedRotation`) and held at its radius; the
outer fluid boundary carries a pressure $$p_c(t)$$ and an exact open condition
for the velocity. Both drives start with a $$C^\infty$$ ramp, so the solution
is smooth in time.

![Figure 1: geometry and loading (schematic, interface deformation
exaggerated)](images/geometry.png)

**Figure 1:** Geometry and loading (schematic; interface deformation
exaggerated).

The fields depend on $$r$$ and $$t$$ only (the rotationally invariant
$$n = 0$$ branch). The reference solution
(`verification/scripts/rt_reference.py`) solves the reduced 1-D problem with
Gauss-Lobatto-Legendre modes in the solid and Chebyshev collocation in the
fluid. It has been checked against a separately coded coupled solver, symbolic
derivations and several limiting cases, all by the same author and AI-assisted
tooling; the coupled solver and the derivations are not in this repository. Its
numerical evaluation error is estimated at about 3e-8 of the peak, set by its
number of solid modes (`verification/referenceChecks/`). It is computed
independently of solids4foam, and this error is far below the errors
measured here. The reduction to the $$n = 0$$ branch is exact for this loading,
but the stability of $$n \neq 0$$ modes has not been examined.

### Table 1: Problem Parameters

<!-- markdownlint-disable MD013 -->

| Parameter | Value | Units |
| :-- | :-: | :-: |
| Solid inner and outer radius $$A$$, $$B$$ | 0.5, 1 | m |
| Fluid outer radius $$c$$ | 2 | m |
| Solid law | neo-Hookean, plane strain | |
| Young's modulus $$E$$, Poisson's ratio $$\nu$$ | 2e4, 0.3 | Pa, - |
| Solid and fluid density | 1000 | kg/m$$^3$$ |
| Fluid dynamic viscosity $$\mu$$ | 300 | Pa s |
| Torsion $$\alpha_A = \theta_0 S(t/T_r)\sin\Omega t$$ | $$\theta_0 = 0.1$$ rad, $$\Omega = 3$$ rad/s | |
| Outer pressure $$p_c = P_0 S(t/T_r)$$ | $$P_0 = -3000$$ | Pa |
| Ramp $$S$$ | $$C^\infty$$, $$T_r = 1$$ s | |
| Time step, end time | 0.0025, 2 | s |

<!-- markdownlint-enable MD013 -->

Three drives are defined: torsion only ($$P_0 = 0$$), radial only
($$\theta_0 = 0$$) and combined (both). The stored case is the combined drive
on mesh M1; `verification/Allverify` generates the others.

### Table 2: Meshes

| Mesh | $$n_\theta \times n_{rs} \times n_{rf}$$ | Solid cells | Fluid cells |
| :--: | :--------------------------------------: | :---------: | :---------: |
|  M1  |                64 x 8 x 16               |     512     |    1024     |
|  M2  |               128 x 16 x 32              |    2048     |    4096     |
|  M3  |               256 x 32 x 64              |    8192     |    16384    |

---

## Numerical Set-up

- **Coupling:** `IQNILS` with `directMap` transfer, initial relaxation 0.05,
  `couplingReuse 5`, `outerCorrTolerance 1e-6`. The $$C^\infty$$ ramp starts
  at round-off level, where the relative residual cannot reach its tolerance,
  so `outerCorrAbsoluteTolerance` is set explicitly (1e-12 m on M1 and M2,
  1e-10 m on M3).
- **Fluid:** `pimpleFluid`, laminar, `newMovingWallVelocity` on the interface
  with its default continuity-based wall-normal velocity gradient,
  `leastSquares` gradients, `displacementLaplacian` mesh motion, `backward`
  in time, 2 outer and 3 pressure correctors with
  `nNonOrthogonalCorrectors 2`.
- **Solid:** `nonLinearGeometryTotalLagrangianTotalDisplacement` solved with
  PETSc SNES, `diffStencilLaplacian` stabilisation.
- **Outer boundary:** `outerPressureSeeded` (`codedFixedValue` for `p`) reads
  $$p_c(t)/\rho$$ from `constant/pcTable`; `openRadialSwirlFsi`
  (`codedMixed` for `U`) imposes the exact open condition
  $$\partial \mathbf{U}/\partial n = (\mathbf{U} - 2(\mathbf{n}\cdot
  \mathbf{U})\mathbf{n})/r$$. The drive tables are tabulated at every time
  step.
- **Diagnostics:** the coded function objects `rtDiagFluid` and `rtDiagSolid`
  in `system/controlDict` write, every time step, the interface traction,
  wall torque and power, the angular momentum and energies of both regions,
  the interface radius and rotation, $$n = 2, 3, 4$$ Fourier amplitudes, and
  the range of $$J$$, to `rtDiagFluid.dat` and `rtDiagSolid.dat`.

---

## Running the Case

```bash
./Allrun            # M1, combined drive, serial (a few minutes)
./Allrun parallel   # the same on the 4 ranks of decomposeParDict
```

The case needs solids4foam built with PETSc on OpenFOAM.com; the coded
conditions are not available on foam-extend or OpenFOAM.org. `Allrun` runs
only the solver. With `python3`, numpy and scipy, the semi-analytical reference
(`reference.json`) and the errors, balances and quantities of interest
(`analysis.json`, `series.csv`) are then written by

```bash
python3 verification/scripts/make_reference.py .
python3 verification/scripts/analyse_case.py .
```

The mesh and drive study runs separately:

```bash
cd verification
./Allverify                    # M1, all three drives
./Allverify torsion M1 M2 M3   # torsion convergence study
```

See `verification/README.md`.

---

## Expected Results

The tables give the errors against the reference, as max-norm over 0-2 s
divided by max|reference|, and the observed orders
$$\log_2(E_{M1}/E_{M2})$$ and $$\log_2(E_{M2}/E_{M3})$$, from

```bash
cd verification
./Allverify torsion radial combined M1 M2 M3
```

with OpenFOAM-v2512 and PETSc (M1 and M2 in serial, M3 on 4 ranks). The
interface displacement and rotation are compared with the reference at the
face-centre radius of the polygonal interface (see `verification/README.md`).
The self-convergence order $$p_{self}$$ compares the meshes with each other,
without the reference. On an Apple-silicon desktop, with the three drives run
at the same time, each M1 run took about 4 minutes, each M2 run 15 minutes and
each M3 run 45-70 minutes.

![Figure 2: errors against the mesh spacing](images/meshConvergence.png)

**Figure 2:** Errors against the mesh spacing for the three drives.

<!-- markdownlint-disable MD013 -->

### Table 3: Torsion drive

| Quantity | M1 | M2 | M3 | Observed orders | $$p_{self}$$ |
| :-- | :-: | :-: | :-: | :-: | :-: |
| interface rotation $$\alpha_B$$ | 1.19e-2 | 3.08e-3 | 8.22e-4 | 1.95, 1.91 | 1.97 |
| wall velocity $$b\,\omega_B$$ | 1.71e-2 | 4.55e-3 | 1.26e-3 | 1.91, 1.85 | 1.93 |
| wall torque $$T_B$$ | 2.76e-2 | 6.92e-3 | 1.77e-3 | 1.99, 1.97 | 2.00 |
| shear traction $$\sigma_{r\theta}$$ | 2.68e-2 | 6.73e-3 | 1.75e-3 | 1.99, 1.94 | 2.00 |
| drive torque $$T_A$$ | 2.82e-2 | 6.82e-3 | 1.71e-3 | 2.05, 2.00 | 2.03 |
| fluid angular momentum $$H_f$$ | 2.20e-2 | 5.90e-3 | 1.81e-3 | 1.89, 1.70 | 1.97 |
| solid angular momentum $$H_s$$ | 1.76e-2 | 4.58e-3 | 1.22e-3 | 1.94, 1.91 | 1.95 |
| interface displacement $$u_B$$ | 7.78e-2 | 3.16e-2 | 1.42e-2 | 1.30, 1.16 | 1.55 |

### Table 4: Combined drive

| Quantity | M1 | M2 | M3 | Observed orders | $$p_{self}$$ |
| :-- | :-: | :-: | :-: | :-: | :-: |
| interface rotation $$\alpha_B$$ | 1.03e-2 | 3.18e-3 | 1.32e-3 | 1.69, 1.26 | 1.97 |
| wall velocity $$b\,\omega_B$$ | 1.58e-2 | 5.18e-3 | 2.00e-3 | 1.61, 1.37 | 1.76 |
| wall torque $$T_B$$ | 2.40e-2 | 6.28e-3 | 1.78e-3 | 1.94, 1.82 | 1.94 |
| shear traction $$\sigma_{r\theta}$$ | 2.38e-2 | 6.51e-3 | 1.99e-3 | 1.87, 1.71 | 1.90 |
| drive torque $$T_A$$ | 1.97e-2 | 4.27e-3 | 8.55e-4 | 2.21, 2.32 | 2.11 |
| fluid angular momentum $$H_f$$ | 1.93e-2 | 5.36e-3 | 2.03e-3 | 1.84, 1.40 | 1.96 |
| solid angular momentum $$H_s$$ | 1.64e-2 | 5.65e-3 | 2.34e-3 | 1.54, 1.27 | 1.72 |
| interface displacement $$u_B$$ | 1.70e-2 | 8.99e-3 | 4.77e-3 | 0.92, 0.92 | 0.93 |
| normal traction $$\sigma_{rr}$$ | 1.37e-2 | 7.49e-3 | 4.08e-3 | 0.87, 0.88 | 0.86 |
| wall pressure $$p_b$$ | 1.75e-2 | 9.30e-3 | 5.03e-3 | 0.91, 0.89 | 0.89 |

### Table 5: Radial drive

| Quantity | M1 | M2 | M3 | Observed orders | $$p_{self}$$ |
| :-- | :-: | :-: | :-: | :-: | :-: |
| interface displacement $$u_B$$ | 1.59e-2 | 8.58e-3 | 4.60e-3 | 0.89, 0.90 | 0.88 |
| interface velocity $$\dot b$$ | 4.45e-2 | 2.42e-2 | 1.30e-2 | 0.88, 0.89 | 0.87 |
| normal traction $$\sigma_{rr}$$ | 1.25e-2 | 7.04e-3 | 3.89e-3 | 0.83, 0.85 | 0.80 |
| wall pressure $$p_b$$ | 1.39e-2 | 7.69e-3 | 4.17e-3 | 0.86, 0.88 | 0.83 |

<!-- markdownlint-enable MD013 -->

- **Torsion:** the rotational quantities converge at close to second order,
  except that the order of the fluid angular momentum falls to 1.70 between M2
  and M3.
- **Radial motion:** in every drive, the interface displacement, the wall
  pressure and the normal traction converge at about first order (orders
  0.8-0.9 in the radial and combined drives, 1.1-1.3 in the torsion drive),
  and so does the interface velocity of the radial drive. In the torsion
  drive these quantities are second-order effects of the rotation, and their
  errors are larger: the wall pressure error is 0.34, 0.14 and 0.07 of
  max|reference| on M1, M2 and M3. The transmitted viscous normal wall
  stress is 0.90, 0.96 and 0.98 of the reference on M1, M2 and M3 (combined
  drive), so its deficit also halves with each refinement.
- **Combined:** the errors of the wall torque, shear traction and drive
  torque decrease monotonically, with nominal orders 1.7-2.3, but their M3
  errors (0.9-2.0e-3) are of the size of the run-to-run variation (see
  Verification Status), so no order is claimed for them. The rotation, wall
  velocity and angular momenta converge at orders 1.5-1.8 between M1 and M2
  but at 1.3-1.4 between M2 and M3, although their self-convergence orders
  stay at 1.7-2.0. On M3, these errors are 1.3-2.3e-3 of max|reference|.
  Halving the time step on M2 changes these quantities by at most 1.5e-4 of
  max|reference| (the rotation by 2e-5), much less than these errors, so the
  time-step error is unlikely to explain the reduced order; this was not
  checked on M3. Other quantities are more sensitive to the time step (see
  Verification Status). A likely cause of the reduced order is the first-order
  error of the radial motion, which the stretch-rotation coupling carries into
  the rotation in this drive, but this has not been shown.

**Limitation:** the coupled method may be only first order in space when the
interface moves radially. The radial motion converges at about first order in
every drive, and in the combined drive the orders of the rotation, the wall
velocity and the angular momenta, measured against the reference, fall to
1.3-1.4 between M2 and M3. Finer meshes would be needed to tell whether they
fall further. The rotational quantities of the torsion drive show no such
drop: most stay at orders of 1.85-2.0, and the fluid angular momentum at 1.7.

The time step is the same on all meshes, so no temporal order is claimed.

### Verification Status

<!-- markdownlint-disable MD013 -->

| Quantity | Torsion | Combined | Radial |
| :-- | :-- | :-- | :-- |
| $$\alpha_B$$, wall velocity, $$H_s$$ | core | supplementary (order falls to 1.26-1.37) | not applicable |
| $$H_f$$ | supplementary (order falls to 1.70) | supplementary (order falls to 1.40) | not applicable |
| $$T_B$$, $$\sigma_{r\theta}$$, $$T_A$$ | core, if the run-to-run variation is small (see below) | supplementary (monotone; M2-M3 order not established) | not applicable |
| $$u_B$$ | supplementary (low order) | supplementary (first order) | supplementary (first order) |
| $$\sigma_{rr}$$, $$p_b$$ | supplementary (low order) | supplementary (first order; time-step change is 24-30% of the M3 error) | supplementary (first order) |
| viscous normal stress $$\sigma_{nv}$$ | not verified (first order; 63% error on M3) | supplementary (first order) | supplementary (first order) |
| temporal order | not established | not established | not established |

<!-- markdownlint-enable MD013 -->

Core: monotone convergence to the reference at orders close to two (here
1.85-2.05) on both mesh pairs. Supplementary: monotone convergence at a lower
or falling order, or an order that the run-to-run variation does not allow to
be established; "first order" means convergence below the nominal second
order, not an unsuitable quantity. Not verified: an error that is not small
against the quantity. All entries rest on one time step and one partition per
mesh.

Some of the evidence below is not in this repository. The run-to-run variation
and the run with half the time step come from separate runs, which
`verification/Allverify` does not repeat. Their results, and the counts of the
pressure solver, are in the files `rotational_*.csv` of the
[data of the study][ring-data].

- **Run-to-run variation.** Most steps were accepted on one relative residual
  measure (the legacy minimum test, tolerance 1e-6), and M3 ran on 4 ranks but
  M1 and M2 serially. The variation was not measured for these runs. The values
  used here are only indicative. They come from an earlier solids4foam version,
  whose commit the data does not give, and whose moving-wall condition set the
  wall-normal velocity gradient to zero. There, the variation was about 2.4e-4
  of the peak for the torque-type quantities in the torsion drive (repeated M3
  runs, same partition) and 1.3e-3 in the combined drive (serial against 4-rank
  M2). Under the torsion value the torsion torque orders remain consistent with
  second order (M2-M3 order uncertain by about -0.24/+0.27, excluding the
  partition change); under the combined value no combined torque order can be
  established. The core label of the torsion torques is therefore conditional:
  it assumes that their variation, including the change of partition between M2
  and M3, is not larger than the torsion value. With the combined value their
  M2-M3 order would not be established either. For the combined rotation
  $$\alpha_B$$ the earlier variation was much smaller, about 6e-6 of the peak,
  which does not affect its order.
- **Time step.** The time step was halved only for the combined drive on M2, in
  one run with OpenFOAM-v2512. This changes $$\sigma_{rr}$$ and $$p_b$$ by
  1.2e-3 of the peak, which is 30% and 24% of their M3 errors, and $$T_B$$,
  $$\sigma_{r\theta}$$ and $$T_A$$ by 4-8e-4, which is 38-50% of theirs. The
  first-order convergence of $$\sigma_{rr}$$ and $$p_b$$ therefore rests on the
  similar orders of both mesh pairs, the self-convergence orders and the radial
  drive, and not on the M3 errors alone. $$\alpha_B$$ changes by 2.37e-5 and
  $$H_f$$ by 1.45e-4. If their M2 and M3 errors are uncertain by these amounts,
  their M2-M3 orders, computed from the unrounded errors, lie in 1.23-1.30 and
  1.27-1.55, still below their M1-M2 orders of 1.69 and 1.84. This supports the
  fall of these two orders, but neither the time step nor the partition was
  varied on M3.
- **Torsion viscous normal stress.** Its reference is at most 4.1 Pa, about
  1% of the wall shear stress. Its maximum error (10.3, 5.1 and 2.6 Pa on
  M1-M3) halves with each refinement but is still 63% of the reference on
  M3; it equals 1.05-1.06 $$\mu w_{max} \Delta\theta / b$$ on all three
  meshes, a dimensional indication of a first-order error of the azimuthal
  velocity gradient, not a demonstrated scaling.
- **Pressure solver.** GAMG with tolerance 1e-12, `relTol 0` and
  `maxIter 1000` reaches its iteration limit in the radial and combined runs
  (never in the torsion runs): at start-up, where the pressure is at
  round-off level, and later in at most 2.1% of the steps (17 steps of the
  radial M3 run at most), ending at residuals of at most 8.1e-12. Every step
  passed the coupling test, and the observed orders show no sign of these
  events, but their effect on the solution was not measured.

[ring-data]: https://github.com/philipcardiff/paper-fsi-verification/tree/1a577f62a5b6eba7f4ef99cc8b39f5b165a83192/paper-data
