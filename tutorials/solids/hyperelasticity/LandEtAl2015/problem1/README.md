---
sort: 7
---

# Heart Tissue Beam: `LandEtAl2015/problem1`

---

Prepared by Anja Horvat, Philip Cardiff, Ivan Batistić and Željko Tuković

---

## Tutorial Aims

- Demonstrate the simulation of large-strain incompressible hyperelastic
  deformation of a heart-tissue beam.
- Demonstrate the foam-extend block-coupled pressure-displacement formulation
  with the Guccione material law.
- Check the predicted transient tip-displacement response.

---

## Case Overview

This benchmark test case was proposed by Land et al. [2] as a simplified strip
of passive cardiac tissue. The geometry is a thick cantilever beam with length
$$10$$ mm and a $$1$$ mm $$\times$$ $$1$$ mm square cross-section, as shown in
Figure 1. The left side of the beam is fixed, and a pressure load is applied to the
bottom surface.

The local tutorial uses the incompressible Guccione hyperelastic material law,
which represents the anisotropic passive response of myocardium. The fibre
direction is aligned with the beam axis, using the initial fibre field
`f0 = (1 0 0)`. The material properties are defined in
`constant/mechanicalProperties`: $$k = 2000$$ Pa, $$c_f = 8$$, $$c_t = 2$$,
$$c_{fs} = 4$$, $$\nu = 0.5$$, and $$\rho = 1000$$ kg/m³.

The mesh is a structured hexahedral mesh generated with `blockMesh`. The
default mesh in this tutorial contains $$80 \times 8 \times 8$$ cells. The
pressure loading is specified in `constant/timeVsPressure`: it ramps from
$$0$$ to $$4$$ Pa by $$t = 0.01$$ s and is then held constant for the default
run.

![Geometry](./images/heartTissueBeam-geometry.png)
**Figure 1 - Beam reference configuration, with point A indicated**

```note
The default approach is foam-extend-only because it uses the block-coupled
pressure-displacement solid model from [1]. The `petscPressureQuasiStatic`
approach below runs on OpenFOAM.com and OpenFOAM.org.
```

---

## Expected Results

The beam bends upward under the pressure applied to the bottom surface. The
default tutorial setup uses the Euler temporal discretisation scheme with a
time-step size of $$\Delta t = 10^{-4}$$ s and runs to $$t = 0.2$$ s. The
monitored point displacement is written by the `solidPointDisplacement`
function object in `system/controlDict`.

If `gnuplot` is installed, the `Allrun` script generates
`tipPointDisplacement.png`, showing the z-displacement of the monitored beam
tip point as a function of time. The expected response is an oscillatory beam
motion, as shown in Figure 2.

![Tip displacement](./images/heartTissueBeam-tipDeflection.png)
**Figure 2 - Displacement of the beam tip as a function of time, using the Euler
temporal discretisation scheme [1]**

The broader benchmark study in [1] also reports a steady-state pressure-loading
case, where the finite volume result is compared with FEBio [3], and a mesh
sensitivity study for the beam-tip z-coordinate. Those reference results are
shown in Figures 3 and 4.

![Steady deflection](./images/heartTissueBeam-steadyDeflection.png)

**Figure 3 - Deformed computational mesh coloured by the z-component of the
displacement vector for the Neo-Hookean material law [1]**

![Tip convergence](./images/heartTissueBeam-tipConvergence.png)

**Figure 4 - Beam-tip z-coordinate for different mesh densities. The results
converge to a consensus solution as the number of volumes increases [1]**

The paper [1] reports second-order spatial convergence for the benchmark, and
first- and second-order temporal convergence for the Euler and backward time
schemes, respectively. The composite scheme also attains second-order accuracy
for sufficiently small time-step sizes.

---

## Running the Case

The tutorial case is located at
`solids4foam/tutorials/solids/hyperelasticity/LandEtAl2015/problem1`. The
case can be run using the included `Allrun` script:

```bash
./Allrun
```

The `Allrun` script copies the required initial
fields from `0.orig` to `0`, creates the mesh with `blockMesh`,
and then runs the `solids4Foam` solver.

The case can also be run in parallel using:

```bash
./Allrun parallel
```

In parallel, the script decomposes the case according to
`system/decomposeParDict`, runs `solids4Foam` in parallel, and reconstructs the
decomposed fields. If `gnuplot` is installed, the script also runs
`tipPointDisplacement.gplt` after the solver finishes and generates
`tipPointDisplacement.png`.

### Mixed displacement-pressure approach

```bash
./Allrun petscPressureQuasiStatic
```

This approach runs in serial only; `./Allrun petscPressureQuasiStatic
parallel` is refused. Run `./Allclean` before switching between approaches.

The default approach integrates the dynamic response of the beam, with
inertia, over 2000 time steps. The benchmark result is the static deflection,
so `petscPressureQuasiStatic` neglects inertia and applies the full pressure
in one quasi-static load step, which Newton's method solves in a few
iterations. It uses the mixed displacement-pressure formulation of the
total-Lagrangian solid model and PETSc SNES, on the same 80 x 8 x 8 mesh as
the default approach. The material is the
transversely isotropic Guccione law of the problem, with the fibres along the
beam and a bulk modulus of 16 MPa (`mechanicalProperties.petscPressureQuasiStatic`).
The case uses one representative stabilisation configuration: momentum
`diffStencilLaplacian` (scale factor 0.1) and pressure
`generalisedEvenOrderLaplacian` with m = `laplacianPower` = 2 (counted from
zero; scale factor 0.1, Jacobian scale factor 1). The PETSc
solver applies the Newton operator matrix-free and preconditions it
with a coloured finite-difference Jacobian and PETSc LU. An ASM
preconditioner supplies one sequential block in serial. The
preconditioning matrix is built once, and the relative linear
tolerance is 1e-3. The files of the approach have the
suffix `.petscPressureQuasiStatic`, including
`0.orig.petscPressureQuasiStatic`; those of
the default approach have the suffix `.coupled`, and `Allclean` restores them.

The factors quoted above are those tuned for an implicit stiffness of 2μ. The
solid model's `impK` is (4/3)μ, which multiplies the momentum stabilisation and
divides the pressure stabilisation, so
`constant/solidProperties.petscPressureQuasiStatic` holds the momentum factors
multiplied by 1.5 and the pressure factors by 2/3, which gives the same
stabilisation.

`Allrun` reports the deformed z of the material point (10, 0.5, 1) mm and,
with gnuplot, plots it in `tipZ.png` against the minimum, median and maximum
(4.025, 4.168 and 4.189 mm) of the 23 solutions reported in [2]: it gives
4.038 mm, within that range. `regressionTest.sh` checks this value, and on
foam-extend that the default coupled approach completes one time step.

---

## References

[1]
[A. Horvat, P. Milović, I. Karšaj, and Ž. Tuković, "A Block-Coupled Finite
Volume Method for Incompressible Hyperelastic Solids", *Applied Sciences*,
15(23), 12660, 2025](https://doi.org/10.3390/app152312660)

[2]
[S. Land, V. Gurev, S. Arens, C. M. Augustin, L. Baron, R. Blake, C. Bradley,
S. Castro, A. Crozier, M. Favino, et al., "Verification of cardiac mechanics
software: benchmark problems and solutions for testing active and passive
material behaviour", *Proceedings of the Royal Society A*, 471, 20150641](https://doi.org/10.1098/rspa.2015.0641)

[3]
[Maas, S.A., Ellis, B.J., Ateshian, G.A., Weiss, J.A., FEBio: Finite Elements for
Biomechanics. J. Biomech. Eng. 2012, 134.](https://doi.org/10.1115/1.4005694)
