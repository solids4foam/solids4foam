---
sort: 12
---

# Block with a flexible tail: `blockWithFlexibleTail`

Prepared by Philip Cardiff

---

## Tutorial Aims

- Demonstrate the Wall-Ramm fluid-solid interaction benchmark, in which
  vortex shedding from a rigid square block excites a flexible cantilever.
- Provide partitioned IQN-ILS and quasi-monolithic Newton coupling variants.
- Record the benchmark definition and separates the two parameter sets that
  are commonly conflated in later publications.

---

## Case Overview

A 1 cm square rigid block is centred in a two-dimensional channel. Its
upstream face is 4.5 cm from the inlet. A 4 cm long and 0.06 cm thick elastic
tail is clamped to the centre of its downstream face. The channel is 19.5 cm
long and 12 cm high, leaving 10 cm between the tail tip and the outlet. The
top and bottom are slip boundaries, the block and tail are no-slip, and the
outlet pressure is zero. These dimensions are taken from Figure 6.6 of [2].
Wall's original thesis [1] defines the benchmark.

![Figure 1: geometry of the blockWithFlexibleTail case (tail thickness to
scale)](images/blockWithFlexibleTail-geometry.png)

**Figure 1: Geometry and boundary conditions.**

The fluid starts from rest and has a uniform 31.5 cm/s inlet speed. A
transverse inlet velocity of 0.01 cm/s is applied for the first 0.1 s to break
the otherwise exact symmetry; the benchmark inlet is used thereafter. The solid
uses a St. Venant-Kirchhoff law and the plane-stress assumption. Table 1 gives
the values, checked against Sections 6.2-6.3 and Figure 6.6 of [2]. The same
values and Reynolds number are reported in [3].

**Table 1: Physical and geometric parameters.**

| Parameter | Value in source units | SI value | Source |
| :-- | --: | --: | :-- |
| Channel length | 19.5 cm | 0.195 m | Figure 6.6 of [2] |
| Channel height | 12 cm | 0.12 m | Figure 6.6 of [2] |
| Inlet to block upstream face | 4.5 cm | 0.045 m | Figure 6.6 of [2] |
| Square block side | 1 cm | 0.01 m | Figure 6.6 of [2] |
| Tail length | 4 cm | 0.04 m | Figure 6.6 of [2] |
| Tail thickness | 0.06 cm | 0.0006 m | [2, 3] |
| Fluid density, $$\rho_F$$ | 1.18e-3 g/cm$$^3$$ | 1.18 kg/m$$^3$$ | [2, 3] |
| Dynamic viscosity, $$\mu_F$$ | 1.82e-4 g/(cm s) | 1.82e-5 Pa s | [2, 3] |
| Inlet speed, $$U$$ | 31.5 cm/s | 0.315 m/s | [2, 3] |
| Solid density, $$\rho_S$$ | 2.0 g/cm$$^3$$ | 2000 kg/m$$^3$$ | [2, 3] |
| Young's modulus, $$E_S$$ | 2.0e6 g/(cm s$$^2$$) | 0.2 MPa | [2, 3] |
| Poisson's ratio, $$\nu_S$$ | 0.35 | 0.35 | [2, 3] |
| Reynolds number, $$\rho_F U H/\mu_F$$ | 204 | 204 | [2, 3] |

There are at least two widely cited Wall-Ramm tail cases. This tutorial uses
the dense, stiffer tail and the 31.5 cm/s inflow above, which excite the
second bending mode. The more frequently tabulated case instead uses
51.3 cm/s, $$\rho_S = 0.1$$ g/cm$$^3$$ and $$E_S = 2.5\times10^6$$
g/(cm s$$^2$$); its tail-tip amplitudes of about 1.0-1.34 cm are not
references for this tutorial. The distinction is explicit in [2] and is also
discussed by Sánchez et al. [5].

The partitioned fluid and tail meshes have 13,020 and 320 cells (80 x 4),
with four cells through the tail thickness. The quasi-monolithic variant has
17,756 fluid cells and an 80 x 8 (640-cell) tail. Its fluid mesh fans open over
the first 2 cm downstream of the tail, where the 0.06 cm tip opens into a 1 cm
high swept region. Both variants have matching subdivisions on their conformal
interfaces. These are demonstration meshes, not mesh-converged
discretisations.

---

## Running the Case

```bash
./Allrun                       # partitioned IQN-ILS, serial
./Allrun parallel              # partitioned IQN-ILS, four ranks
./Allrun highOrder             # partitioned IQN-ILS, cubic solid
./Allrun highOrder parallel    # partitioned IQN-ILS, cubic solid, four ranks
./Allrun monolithic            # quasi-monolithic Newton, serial
./Allrun monolithic parallel   # quasi-monolithic Newton, four ranks
```

The default files are the partitioned setup. The quasi-monolithic files are
stored beside them as `*.monolithic` files, which `Allrun monolithic` links in
with `solids4Foam::selectCaseVariant` and `Allclean` removes again. The
quasi-monolithic variant needs OpenFOAM.com and a solids4foam build with
PETSc; elsewhere, `Allrun monolithic` exits without running.

### Partitioned coupling

The partitioned case uses IQN-ILS coupling, the `pimpleFluid` fluid model, a
`velocityLaplacian` fluid mesh motion stiffened by the quadratic inverse
distance to the tail and the block, and the
`nonLinearGeometryTotalLagrangianTotalDisplacement` solid model, solved with
the implicit segregated algorithm.

`highOrder` selects the cubic high-order finite-volume solid discretisation,
solved with PETSc SNES (`constant/solid/solidProperties.highOrder`). It needs
PETSc, does not run on foam-extend, and applies to the partitioned solid only.
A solid-only gravity-step study, with PETSc SNES, `alpha` stabilisation with
scale factor 0.1 and the high-order residual and Jacobian, gives the following
first two bending frequencies, against the Euler-Bernoulli values of 0.607 Hz
and 3.804 Hz:

| Tail mesh | Order | First mode (Hz) | Error | Second mode (Hz) | Error |
| :-- | --: | --: | --: | --: | --: |
| 80 x 2 | 1 | 0.4740 | -21.9% | 3.5035 | -7.9% |
| 80 x 2 | 2 | 1.0388 | +71.1% | 6.2595 | +64.6% |
| 80 x 2 | 3 | 0.7918 | +30.4% | 4.9145 | +29.2% |
| 80 x 4 | 1 | 0.5907 | -2.7% | 3.7180 | -2.3% |
| 80 x 4 | 2 | 0.7900 | +30.1% | 4.8875 | +28.5% |
| 80 x 4 | 3 | 0.6068 | -0.0% | 3.7795 | -0.6% |

The `highOrder` option uses the 80 x 4 mesh with the cubic discretisation.
The large errors of order 2 are consistent with
[#836](https://github.com/solids4foam/solids4foam/issues/836): with
`polynomialOrder 2`, `kExactLeastSquares` converges at second order only.

### Quasi-monolithic coupling

The quasi-monolithic variant (`fluidSolidInterface NewtonQuasiMonolithic`)
solves the fluid velocity and pressure (`newtonIcoFluid`) and the solid
velocity (`nonLinearGeometryTotalLagrangianVelocity`) together with PETSc SNES
in every time step, so there are no coupling sub-iterations. The settings
are:

- a fixed time step of 0.001 s and the second-order backward (BDF2) time
  scheme in both regions;
- a conformal interface, coupled by `directMap`, with the viscous traction
  passed to the solid (`passViscousStress yes`);
- `systemScaling forceBalanced`, so that the fluid and solid momentum
  residuals both enter the Newton convergence test as forces;
- in `system/fvSolution.monolithic`, a Newton method with matrix-free
  Jacobian-vector products (`snes_mf_operator`) and `snes_rtol 1e-6`, and
  LGMRES (restart 200, `ksp_rtol 1e-4`) preconditioned by a multiplicative
  fluid/solid field split. The fluid block uses a Schur complement split of
  velocity and pressure (`selfp`), with ILU(0) for the velocity and HYPRE
  BoomerAMG for the pressure; the solid block is factorised with LU;
- the default compact solid block of the preconditioning matrix. The coloured
  finite-difference block (`solidJacobian colouredFiniteDifference`) gives
  the same tail displacement with about 10% fewer Krylov iterations (33
  against 36 per Newton iteration over the first 0.05 s), which hardly
  shortens the run;
- `alpha` momentum stabilisation with scale factor 0.01 in the solid. In a
  solid-only modal study, the 80 x 8 tail with this setting gives first two
  frequencies of 0.6245 Hz and 3.8845 Hz, 2.9% and 2.1% above the beam
  values. A 160 x 8 tail gives 2.0% and 1.3%, and the best 80 x 4 setup
  7.5% and 6.6%. The small factor reduces the artificial bending stiffness,
  but also the protection against cell-to-cell (checkerboard) oscillations:
  inspect the solid pressure and displacement fields for such patterns;
- a fluid mesh motion by a `nonLinearGeometryTotalLagrangianTotalDisplacement`
  solid model with the `diffusionHyperElastic` law, solved with PETSc SNES
  and stiffened by the quadratic inverse distance to the tail and the block
  (`constant/fluid/dynamicMeshDict.monolithic`). Its Newton updates are
  damped by 0.5 (`snes_linesearch_damping`), to keep the trial states on the
  positive-Jacobian branch during large-amplitude tail reversals.

In a parallel run, `decomposeParMonolithic` decomposes the fluid and solid
regions together, with the conformal tail patches declared in
`system/decomposeParDict.monolithic`.

### Output

The case runs to 10 s. Restart state is written every 1 s and the four most
recent time directories are kept. The `solidPointDisplacement` function object
writes the displacement of the initial tail-tip point `(0.095 0.06 0.0005)`.
If gnuplot is installed, `Allrun` writes `deflection.pdf`.

`verification/analyseTipDisplacement.py` (with `numpy`) reports the half
peak-to-peak amplitude, the peak magnitude, and the detrended upward
zero-crossing and Hann-windowed FFT frequencies of the tail-tip displacement
over a time window. If a run stops before the window, it uses the equally
long final window instead. For example:

```bash
python3 verification/analyseTipDisplacement.py \
    --case iqnils postProcessing 8 10
```

The regression test (`regressionTest.sh`) runs the first 0.05 s of each
coupling and checks the largest and smallest streamwise tail-tip
displacements of the axial vibration that the impulsive start excites.

---

## Expected Results

Suliman [2] and Suliman et al. [3] report the mesh and time-step study in
Table 2. The amplitude is half the peak-to-peak vertical tail-tip motion. The
values of Hübner et al. and Xia et al. are as reported in [2, 3].

**Table 2: Published second-mode tail-tip response for the parameter set in
Table 1.**

| Fluid mesh | Solid mesh | Time step (s) | Amplitude (cm) | Frequency (Hz) |
| --: | :--: | --: | --: | --: |
| 6,000 | 40 x 1 | 0.001 | 0.78 | 2.98 |
| 6,000 | 80 x 2 | 0.001 | 0.78 | 2.98 |
| 25,000 | 120 x 1 | 0.001 | 0.76 | 2.97 |
| 50,000 | 160 x 1 | 0.001 | 0.76 | 2.97 |
| 6,000 | 40 x 1 | 0.0005 | 0.78 | 2.97 |
| Hübner et al. [4] | - | - | 0.80 | 3.10 |
| Xia et al. | - | - | 0.81 | 3.30 |

Table 3 gives the tail-tip response computed on four ranks with the 80 x 4
partitioned and the 80 x 8 quasi-monolithic tails. These runs were made with
earlier settings, before the case was finalised, and have not been repeated
with the files of this tutorial: the quasi-monolithic run predates
`systemScaling forceBalanced`, `snes_rtol 1e-6` and the damping of the
mesh-motion Newton updates, and the partitioned runs used an `endTime` longer
than the 10 s set here. They are indicative only. None of them reaches a limit
cycle: the amplitude is still growing slowly when they stop. The default
partitioned setup (`./Allrun`) has not been run to 10 s, so it has no row in
Table 3, and it is not known whether `./Allrun monolithic` now reaches 10 s.

**Table 3: Tail-tip response computed with earlier settings (see above).
Amplitudes are half the peak-to-peak vertical displacement.**

| Setup | Time window (s) | Amplitude (cm) | Frequency (Hz) | Stops at (s) |
| :-- | :--: | --: | --: | --: |
| `highOrder`, polynomial order 1 | 8-10 | 0.650 | 3.24 | 11.1 |
| `highOrder`, cubic | 8-10 | 0.651 | 3.25 | 10.3 |
| Quasi-monolithic | 8-8.45 | 0.617 | 3.47 | 8.45 |
| Literature [2-4] | Limit cycle | 0.76-0.81 | 2.97-3.3 | - |

The partitioned runs give the same amplitude with both polynomial orders.
Their frequency is about 9% above the published 2.97-2.98 Hz and their
amplitude about 15% below it, as expected of runs that have not reached a limit
cycle on these coarse meshes. They stop when the fluid mesh near the
tail tip becomes too distorted for the coupling to converge: at 10.3 s in the
cubic run, the maximum non-orthogonality is 91.5 degrees, the maximum skewness
4.95, the smallest cell volume 3.7% of its initial value, and one face is
inverted.

With the earlier settings, the quasi-monolithic run stopped in the fluid mesh
motion at 8.45 s, with a
tail-tip displacement of 0.62 cm, when the Jacobian determinant of the
mesh-motion solid became negative in the fluid cell immediately upstream of
and below the tail tip. The damping of the mesh-motion Newton updates
described above was added to prevent this, but the run has not been repeated
with it.

The `solids4foamSolidModel` mesh motion of the quasi-monolithic variant cannot
be used with the partitioned couplings, which prescribe `pointMotionU`, while
this motion solver owns `pointD`; the partitioned case therefore uses
`velocityLaplacian`.

---

## References

[1] W. A. Wall, [*Fluid-Struktur-Interaktion mit stabilisierten Finiten
Elementen*](https://edocs.tib.eu/files/e01dd01/367181061l.pdf), PhD thesis,
Universität Stuttgart, 1999.

[2] R. Suliman, [*Development of parallel strongly coupled hybrid
fluid-structure interaction technology involving thin geometrically
non-linear structures*](http://hdl.handle.net/2263/24288), PhD thesis,
University of Pretoria, 2011, Sections 6.2-6.3.

[3] R. Suliman, O. F. Oxtoby, A. G. Malan and S. Kok, ["A matrix free, partitioned
solution of fluid-structure interaction problems using finite volume and
finite element methods"](https://doi.org/10.1016/j.euromechflu.2014.10.002),
*European Journal of Mechanics B/Fluids*, 49 (2015), 272-286.

[4] B. Hübner, E. Walhorn and D. Dinkler, ["A monolithic approach to
fluid-structure interaction using space-time finite
elements"](https://doi.org/10.1016/j.cma.2004.01.024), *Computer Methods in
Applied Mechanics and Engineering*, 193 (2004), 2087-2104.

[5] R. Sánchez, J. Thomas, R. Palacios and S. Terrapon,
[*Fluid-Structure Interaction Problems using SU2 and External Finite-Element
Solvers*](https://economon.github.io/docs/AIAA-2016-0205.pdf), AIAA 2016-0205,
2016.
