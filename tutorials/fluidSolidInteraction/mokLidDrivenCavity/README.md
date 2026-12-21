---
sort: 10
---

# Lid-driven cavity with a flexible bottom: `mokLidDrivenCavity`

---

Prepared by Philip Cardiff

---

## Tutorial Aims

- Demonstrates a strongly coupled fluid-solid interaction benchmark with a very
  thin, very flexible membrane: the lid-driven cavity with a flexible bottom of
  Wall [1] and Mok [2].
- Demonstrates the quasi-monolithic Newton coupling, the default on
  OpenFOAM.com.
- Demonstrates partitioned IQN-ILS Dirichlet-Neumann coupling with an interface
  predictor on the same problem (`./Allrun iqnils`).
- Demonstrates the high-order finite volume solid discretisation on a structure
  with a thickness-to-length ratio of 1:500 (partitioned case).

---

## Case Overview

A 1 m x 1 m cavity is filled with an incompressible fluid and driven by an
oscillating lid velocity (Figure 1, below)

$$\bar{v}(t) = 1 - \cos\left(\frac{2 \pi t}{5}\right) \ \mathrm{m/s}.$$

The bottom of the cavity is a flexible membrane, 0.002 m thick, clamped at both
ends; its underside is traction free. The top 0.125 m of each side wall is open:
the fluid enters through the left opening with the linear profile
$$v_x = \bar{v} (8y - 7)$$, rising from zero at the bottom of the opening to
$$\bar{v}$$ at the lid, and leaves through the right opening, where the pressure
is zero. The openings make the cavity volume free to change, so the membrane is
not constrained by the incompressibility of the fluid, and the outlet pressure
sets the absolute pressure that loads the membrane.

The membrane is two orders of magnitude denser than the fluid, but it is so
thin and soft that its mass per unit area is comparable with the fluid added
mass. It also has almost no bending stiffness: it carries the pressure as a
membrane, through its tension. After a transient of about 20 s the membrane
oscillates about a raised mean position with the 5 s period of the lid. The
monitored quantity is the vertical displacement of the membrane midpoint.

| Parameter | Value | Units |
| :--- | ---: | :--- |
| Fluid density, $$\rho_f$$ | 1 | kg/m$$^3$$ |
| Fluid kinematic viscosity, $$\nu_f$$ | 0.01 | m$$^2$$/s |
| Membrane thickness, $$h$$ | 0.002 | m |
| Membrane density, $$\rho_s$$ | 500 | kg/m$$^3$$ |
| Membrane Young's modulus, $$E$$ | 250 | Pa |
| Membrane Poisson's ratio, $$\nu_s$$ | 0 | |
| Time step, $$\Delta t$$ | 0.1 | s |
| End time | 70 | s |

**Table 1: Physical and numerical parameters.**

The published solutions of this problem fall into two groups that differ by
about 25% in the mean membrane position, because the openings have been
defined in two ways. The original definition of Wall [1] and Mok [2] leaves the
velocity unconstrained at the top two nodes of each side wall, which makes the
opening size depend on the mesh. Valdés [3], Tiba et al. [5] and an
independent Kratos Multiphysics solution with fixed openings [6] instead
prescribe the linear inflow profile above over a fixed 0.125 m opening and fix
the outlet pressure. The Kratos Multiphysics example [4] was previously counted
with them, but its openings move with the mesh and are about 15% smaller at the
peak, so it does not solve this problem. This tutorial uses the
second, fully specified definition. The
[verification README](verification/README.md) documents both groups and the
evidence behind this choice.

The membrane is modelled as a 2D plane-strain continuum with the
`StVenantKirchhoffElastic` law. With $$\nu_s = 0$$ plane strain and plane
stress coincide, as in the plane-stress continuum models of [3] and [4]. The
membrane rises by about 0.27 m over a 1 m span, so geometric nonlinearity is
essential. The fluid mesh has 32 x 32 cells, and the second-order backward
scheme is used in time.

By default the fluid and the membrane are solved together with the
quasi-monolithic Newton coupling; see
[Quasi-monolithic coupling](#quasi-monolithic-coupling) below. It needs
OpenFOAM.com, so on OpenFOAM.org and foam-extend the default is the partitioned
case. The rest of this section describes the partitioned case.

The partitioned case uses the
`nonLinearGeometryTotalLagrangianTotalDisplacement` solid model. Its default
solid discretisation is the high-order finite volume method (a cubic
least-squares reconstruction, `solidProperties.highOrder`); the standard
second-order method is available as `solidProperties.standard`. The fluid is
solved with `pimpleFluid`. The fluid and solid are coupled by the IQN-ILS
Dirichlet-Neumann algorithm with an interface predictor; Aitken relaxation is
available as an alternative. Because the membrane rises by about a quarter of
the cavity height, the fluid mesh motion uses a uniform diffusivity, which
spreads the compression over the whole cavity.

The mesh motion is displacement-based (`displacementLaplacian`): it solves for
the total displacement, so the motion does not accumulate: in the runs of the
verification study, from 16 x 16 to 128 x 128, the mesh returns from
$$t \approx 35$$ s to the same position in every lid period to within about
0.4 mm. The equation is discretised on the current mesh without a
non-orthogonal correction (`system/fluid/fvSchemes`), because the motion solver
would take the correction from the previous coupling iteration. On the
128 x 128 mesh of the verification study that lagged correction does not
settle: with the standard `corrected` scheme and the tutorial settings, the
mesh motion diverges at about $$t = 8.7$$ s, and with the mesh sliding along the
side walls the coupling stalls. This is a setting for this case, not a general
recommendation (see the `fluidSolidInterfaces` README). The mesh is
fixed on the side walls (`walls` in `0/fluid/pointDisplacement`): with the mesh
sliding along them, the wall point below each opening rises past the fixed
corner of the opening near every peak, and on the 96 x 96 and 128 x 128 meshes
of the verification study the wall face between them is inverted.

The velocity-based `velocityLaplacian` solver adds up the motion of each time
step, and its mesh drifts from period to period: on a 16 x 16 mesh with
$$\Delta t = 0.2$$ s by about 3 mm per period, which halves the smallest cell
volume by $$t = 70$$ s. The fluid solves then need more and more outer
correctors until they no longer converge, and runs of this mesh stopped between
$$t = 69$$ and 120 s (#891). The drift falls roughly in proportion to the time
step. On foam-extend, where displacement-based mesh motion is not supported in
FSI, `Allrun` selects `velocityLaplacian`, and the mesh slides along the side
walls (`slip` for `walls` in `0/fluid/pointMotionU`); fixed walls have not been
tested there.

In each coupling iteration the non-final PIMPLE outer correctors are
under-relaxed (pressure 0.3, velocity 0.7) and repeated, up to 30 times, until
the pressure and velocity residuals fall below $$10^{-4}$$ and $$10^{-6}$$; the
final corrector is not relaxed (`system/fluid/fvSolution.relaxed`). With four
unrelaxed outer correctors, `velocityLaplacian` and sliding side walls, IQN-ILS
stagnates above its tolerance in some time steps on several meshes of the
verification study when every residual measure must meet it
(`requireAllResidualMeasures` in `fsiProperties`); the relaxed correctors
remove that. The tutorial accepts a coupling iteration when either measure
meets the tolerance (`requireAllResidualMeasures` off). Fluid solves can reach
the limit of 30 without confirmed convergence: 52% and 64% of the fluid solves
do on the 96 x 96 and 128 x 128 meshes of the verification study. Raising the
limit to 100, also with ten times tighter tolerances, changes the midpoint
peak, trough and mean by at most 0.002% on the members checked. With fixed side
walls and every measure required, the coupling stalls near the midpoint peaks
on the 96 x 96 and 128 x 128 meshes; see `verification/README.md`. On
foam-extend, `Allrun` selects the four unrelaxed outer correctors instead
(`system/fluid/fvSolution.unrelaxed`), because there `pimpleFluid` does not
select the `pFinal` and `UFinal` factors and would relax the final corrector
too (#795).

---

## Running the Case

The tutorial case is located at
`solids4foam/tutorials/fluidSolidInteraction/mokLidDrivenCavity` and is run
with the `Allrun` script:

```bash
./Allrun                      # quasi-monolithic (IQN-ILS on other forks)
./Allrun monolithic highOrder # quasi-monolithic, high-order solid
./Allrun iqnils               # partitioned IQN-ILS, high-order solid
./Allrun standard             # partitioned IQN-ILS, standard solid
./Allrun aitken               # partitioned Aitken, high-order solid
./Allrun parallel             # run in parallel
./Allrun iqnils parallel
```

The `highOrder` and `standard` options select the solid discretisation: the
default is `standard` with the quasi-monolithic coupling and `highOrder` with the
partitioned ones. Giving one without a coupling selects IQN-ILS.

The `Allrun` script links the selected `fsiProperties` and `solidProperties`,
and the fluid `fvSolution` and `dynamicMeshDict` for the loaded fork, builds the
`mokCavityVelocity` boundary condition of the lid and inlet from `src/`,
creates the fluid and solid meshes with `blockMesh`, and runs `solids4Foam`.
If `gnuplot` is installed, `deflection.pdf` shows the midpoint displacement
history, which is written to
`postProcessing/0/solidPointDisplacement_midpoint.dat`.

The case requires solids4foam built with PETSc. The quasi-monolithic coupling
also needs PETSc built with hypre: without it, `./Allrun` skips the case, and
`./Allrun iqnils` still runs. The partitioned case runs on all
three forks, but the results differ between them. At t = 5 s, the end of the
regression test, OpenFOAM.com gives a midpoint displacement of 0.1377 m and
OpenFOAM-9 0.1372 m in CI. With the mesh sliding along the side walls and
unrelaxed PIMPLE settings, OpenFOAM-9 gave 0.1360-0.1373 m depending on the
machine. foam-extend 4.1, which runs with the
unrelaxed outer correctors until #795 is fixed, and with `velocityLaplacian`
and sliding side walls, gives 0.1326 m and a vertical force about 0.08 of that
on the other forks. The difference includes the side-wall condition: on
OpenFOAM.com, fixing the side walls moves the midpoint at t = 5 s by 1.4 mm.
foam-extend also gives a lower pressure next to the membrane; the cause has
not been investigated. The verification study was run on OpenFOAM.com.

### Quasi-monolithic coupling

On OpenFOAM.com, `./Allrun` runs the case with the quasi-monolithic Newton
coupling (`fluidSolidInterface NewtonQuasiMonolithic`); `./Allrun monolithic`
selects it explicitly. The fluid velocity and pressure
(`newtonIcoFluid`) and the membrane velocity are solved together with PETSc
SNES in every time step, so there are no FSI sub-iterations. The files of this
variant are stored beside the partitioned ones as `*.monolithic` files, which
`Allrun` links in and `Allclean` removes again.

The membrane is the velocity-based `nonLinearGeometryTotalLagrangianVelocity`
solid, with the same St Venant-Kirchhoff law and mesh as in the partitioned
case. By default it uses the standard second-order discretisation, with the
momentum stabilisation of `solidProperties.standard`
(`solidProperties.monolithicStandard`); `./Allrun monolithic highOrder` selects
the high-order one, with the reconstruction and stabilisation of
`solidProperties.highOrder` (`solidProperties.monolithicHighOrder`). The
interface pressure has the `fixedGradient` condition that the coupling
sets from the wall-normal momentum equation (`0/fluid/p.monolithic`). The
fluid mesh is moved by a hyperelastic solid, `meshMotionTotalDisplacement` with
`finiteStrain yes` (`constant/fluid/solidProperties.monolithic`), solved for the
total displacement, so that the mesh depends only on the current membrane
position. The velocity-based `velocityLaplacian` motion is path dependent here
too: with the quasi-monolithic coupling, which moves the fluid mesh once per
step to the predicted interface displacement, the cells above the membrane are
squeezed a little more in every lid period, and the Newton solve fails at about
50 s.

The `displacementLaplacian` motion of the partitioned case does not drift from
period to period and also works on this mesh: the midpoint history differs by at
most 1 mm. It is not used because it fails on the 96 x 96 mesh of the
verification study. With the mesh free to slide along the side walls, two faces
at the corners of the openings fold near the peak of every lid period; with the
mesh fixed on the side walls, as in the partitioned case, the run stops at
13.2 s. The hyperelastic solid keeps the mesh valid on every mesh of the study.

The hyperelastic model solves the elastic law on the current fluid mesh; with
the same law solved on the undeformed mesh
(`nonLinearGeometryTotalLagrangianTotalDisplacement`) the tutorial also runs,
but on 64 x 64 and finer meshes that solve diverges at about 14.6 s.

Each time step needs three Newton iterations, with about 18 Krylov iterations
each. The case takes about 1.5 minutes in serial, a sixth of the time of the
partitioned IQN-ILS run on the same machine. Over $$t = 20$$-$$70$$ s the
midpoint peak, trough and mean are 0.2893 m, 0.1996 m and 0.2437 m, against
0.2883 m, 0.1984 m and 0.2422 m for the partitioned run with the high-order
solid, and the two histories differ by at most 1% of the peak. Against
`./Allrun standard`, which has the same solid discretisation, they differ by
at most 0.6% of the peak. The difference is larger during the start-up, at most
10.6 mm at 6.5 s, and shrinks with refinement: on the 64 x 64 mesh with
$$\Delta t = 0.025$$ s it is at most 4.4 mm. The mesh and time-step studies of
this coupling are in `verification/README.md`.

With the high-order solid (`./Allrun monolithic highOrder`) the peak, trough and
mean are 0.2894 m, 0.1993 m and 0.2433 m, and the history is within 0.5% of the
peak of that with the standard solid after $$t = 20$$ s, and within 14 mm during
the start-up. It needs four Newton iterations per step and about 47 Krylov
iterations each, and takes about three times as long. It also runs on the
64 x 64 mesh at $$\Delta t = 0.05$$ s (peak 0.2879 m, trough 0.2023 m, mean
0.2444 m), but it is not part of the verification study.

---

## Expected Results

After a start-up transient of about 20 s, in which the membrane is first pushed
down slightly and then lifted by the developing cavity flow, the membrane
oscillates with the 5 s period of the lid (Figure 2). On the tutorial mesh the
midpoint oscillates between 0.200 m and 0.289 m, about a mean of 0.244 m, with
the quasi-monolithic coupling, and between 0.198 m and 0.292 m, about a mean of
0.244 m, with the partitioned coupling. Figure 2 shows the partitioned
coupling. On the finest mesh of the verification study (96 x 96) the midpoint
oscillates between 0.203 m and 0.287 m with the quasi-monolithic coupling, and
between 0.203 m and 0.288 m with the partitioned coupling.

![Figure 1: Geometry and boundary conditions](images/mokLidDrivenCavity-geometry.png)

**Figure 1: Geometry and boundary conditions (the membrane thickness is
exaggerated)**

![Figure 2: Midpoint displacement history against the published solutions](images/mokLidDrivenCavity-displacement.png)

**Figure 2: Vertical displacement of the membrane midpoint A compared with the
published solutions**

| Solution | Peak (m) | Trough (m) | Mean (m) |
| :--- | ---: | ---: | ---: |
| solids4foam, quasi-monolithic, tutorial (32 x 32) | 0.289 | 0.200 | 0.244 |
| solids4foam, partitioned, tutorial (32 x 32) | 0.292 | 0.198 | 0.244 |
| solids4foam, quasi-monolithic, 96 x 96 | 0.287 | 0.203 | 0.244 |
| solids4foam, partitioned, 96 x 96 | 0.288 | 0.203 | 0.245 |
| Kratos, openings fixed, 128 x 128 [6] | 0.283 | 0.206 | 0.244 |
| Valdés [3] | 0.269 | 0.197 | 0.232 |
| Kratos Multiphysics example [4] (moving openings) | 0.262 | 0.203 | 0.232 |
| Mok [2] (other opening definition) | 0.215 | 0.143 | 0.177 |

**Table 2: Periodic response of the midpoint for $$t = 20$$-$$70$$ s.**

The independent Kratos solution with fixed openings [6], computed on meshes up
to 128 x 128 with its own convergence study, agrees with solids4foam to
within about 1.5%: on the same sequence of meshes and time steps the 96 x 96
peak, trough and mean differ by -1.5%, +1.6% and -0.25% (Kratos relative to
solids4foam), and the trough difference shrinks with every refinement. The
side walls likely account for part of the peak difference: Kratos fixes only
the mesh nodes beside the openings and lets the nodes below them slide, and
with the mesh sliding along the side walls the solids4foam peak is about 0.75%
lower, although those runs invert wall faces on the finest meshes. The two
codes also use slightly different outlet conditions, which move the Kratos
peak by about 0.5%.

The published single-mesh solutions of Valdés [3] and Tiba et al. [5] lie
below both codes' finest-mesh solutions: the solids4foam 96 x 96 peak is 6.9%
above that of Valdés and 4.1% above that of Tiba et al., and the trough is
3.0% above that of Valdés. The mean lies within their range. None of the
published solutions demonstrates mesh or time-step insensitivity. The
solids4foam peak changes by 0.45% between the 64 x 64 and 96 x 96 meshes and
by a further 0.27% on a 128 x 128 mesh, and, with `velocityLaplacian` and
sliding side walls, by 0.05% between time steps of 0.05 s and 0.025 s. These
are the measured changes between refinement levels; they do not bound the
remaining discretisation error, which has not been estimated.

The solution of Mok [2] lies about 25% lower, because his openings are defined
by unconstrained mesh nodes rather than a prescribed inflow; see the
verification README.

With IQN-ILS coupling a time step needs about 2.5 coupling iterations; Aitken
relaxation (`./Allrun aitken`) gives the same result with about five. The
partitioned case takes about 6 minutes in serial with the high-order solid and 4
minutes with the standard solid.

---

## Verification Study

The opt-in [`verification/`](verification/) directory holds a mesh study, a
time-step study and a comparison of the standard and the high-order solids.
Each checks that the peak, trough and mean lie within 5% of the range spanned
by the group B solutions [3, 5, 6], and that the history stays within 10% of
the peak of the band between the Valdés and fixed-opening Kratos curves:

```bash
cd verification
./Allverify
```

On meshes from 16 x 16 to 128 x 128 the fluid mesh passes `checkMesh` at every
written time, and the peak changes by 0.45% from 64 x 64 to 96 x 96 and by a
further 0.27% on 128 x 128. With the mesh sliding along the side walls the peak
is about 0.75% lower on the finest meshes, a gap that does not close by
128 x 128, and wall faces invert on the two finest meshes. With
`velocityLaplacian` and sliding side walls, halving the time step from 0.1 s
changes the response by 0.2% of the peak, and the standard and the high-order
solids agree to 0.03%. For this tension-dominated membrane the high-order
solid gives no accuracy benefit: the standard solid reaches the same answer
with two cells through the thickness, whereas the high-order solid needs eight
and costs 1.2-1.5 times as much. The study is separate from `regressionTest.sh`
and is not run by the normal tutorial test suites. See the verification README
for the benchmark definition, the reference quality, the acceptance criteria
and the recorded results.

---

## References

[1] Wall, W.A. (1999). Fluid-Struktur-Interaktion mit stabilisierten Finiten
Elementen. PhD thesis, Institut für Baustatik, Universität Stuttgart.

[2]
[Mok, D.P. (2001). Partitionierte Lösungsansätze in der Strukturdynamik und
der Fluid-Struktur-Interaktion. PhD thesis, Institut für Baustatik,
Universität Stuttgart.](https://elib.uni-stuttgart.de/handle/11682/164)

[3]
[Valdés Vázquez, J.G. (2007). Nonlinear analysis of orthotropic membrane and
shell structures including fluid-structure interaction. PhD thesis,
Universitat Politècnica de Catalunya.](https://www.tdx.cat/handle/10803/6866)

[4]
[Kratos Multiphysics Examples: FSI lid driven
cavity.](https://github.com/KratosMultiphysics/Examples/tree/master/fluid_structure_interaction/validation/fsi_lid_driven_cavity)

[5]
[Tiba, A. et al. (2026). Online adaptive non-intrusive model reduction via
manifold interpolation and subspace updates: application to FSI convergence
acceleration. arXiv:2609.16876.](https://arxiv.org/abs/2609.16876)

[6]
Taran, A. (2026). Kratos Multiphysics 10.3.0 solution of the lid-driven
cavity with fixed openings, `paper-data/kratos_mok_lid_driven_cavity/` in the
paper-fsi-verification repository; the 128 x 128 history is
`verification/reference/KratosFixedOpenings_n128.csv`.
