# mokLidDrivenCavity verification study

This opt-in study checks the `mokLidDrivenCavity` tutorial against the
published midpoint displacement histories of the lid-driven cavity with a
flexible bottom. It is separate from `regressionTest.sh`: the regression test
checks that the tutorial is numerically stable, whereas this study checks mesh
and time-step convergence, compares the high-order and the standard solid
discretisations, and compares the computed histories with the literature.
Nothing here is run by `tutorials/Alltest` or `tutorials/Alltest-regression`.

## Running

Source an OpenFOAM environment with solids4foam built with PETSc, and run:

```bash
cd tutorials/fluidSolidInteraction/mokLidDrivenCavity/verification
./Allverify                  # all five studies
./Allverify --study mesh     # one study
./Allverify --quick          # smoke test: two members per study, to t = 10 s
./Allverify --reuse          # reuse members completed with the same settings
./Allverify --cores 4        # run every member on 4 MPI ranks
```

Each member is a complete copy of the tutorial under the ignored
`verification/work/` directory, so the tutorial and its regression test are
never modified. Results go to the ignored `verification/postProcessing/`
directory: one `<study>_study.csv` table and one `<study>_histories.csv` file
per study, `verification_summary.md`, and, when `gnuplot` is available, a
`<study>_histories.png` plot against the published curves. `Allverify` returns
zero only when every check passes. Each completed member records its settings,
rank count and a fingerprint of the tutorial inputs in
`verification_member.json`; `--reuse` reuses a member only when its settings
and fingerprint match and its solver log ends normally, and reruns it
otherwise. A reused member keeps, and reports, the rank count it ran with.

## Benchmark definition and reference quality

The benchmark was introduced by Wall (1999) and Mok (2001) and has since been
used in many studies of partitioned coupling. All sources agree on the cavity
(1 m x 1 m), the lid velocity $$1 - \cos(2 \pi t / 5)$$ m/s, the fluid
($$\rho_f = 1$$ kg/m$$^3$$, $$\nu_f = 0.01$$ m$$^2$$/s), the membrane
($$h = 0.002$$ m, $$E = 250$$ Pa, $$\nu_s = 0$$, $$\rho_s = 500$$ kg/m$$^3$$)
and the monitored midpoint displacement. They disagree on the openings, and
the published curves fall into two groups (see the figure below).

- **Group A**: Mok (2001, Bild 6.6), Gerbeau and Vidrascu (2003, Fig. 4) and
  Wall (1999, Bild 7.16). Mok's thesis defines the openings only through the
  mesh: its figures show in- and outflow arrows at the top corners, and
  Küttler and Wall (2008) state that "at each side there are two unconstrained
  nodes". Neither Mok nor Wall states the opening size, the inflow profile or
  how the fluid pressure level is fixed; only the external pressure on the
  underside, $$P_{ext} = 0$$, is given. The opening therefore depends on the
  mesh, and the group is not self-consistent: Wall's 64 x 64 solution has a
  peak of 0.177 m, Mok's 32 x 32 solution 0.215 m. Mok's thesis does not give a
  better-defined alternative to group B.
- **Group B**: Valdés (2007, Fig. 5.12), Tiba et al. (2026, Table 3) and an
  independent Kratos Multiphysics solution with the openings fixed (Taran
  2026, below). They prescribe a linear inflow
  $$v_x = \bar{v}(8y - 7)$$ over a fixed 0.125 m opening on the left and
  $$p = 0$$ on the right opening, which fully specifies the problem. Valdés
  notes that his solution differs from Mok's because not all of Mok's boundary
  conditions are available. This study uses the group B definition.
- The Kratos Multiphysics example (Zorrilla) was previously counted in group B.
  It fixes only the horizontal mesh displacement of the side walls, so its
  inlet and outlet nodes slide up the walls with the mesh, and at the peak
  both openings are about 15% smaller than 0.125 m. It therefore does not solve
  the group B problem: on each mesh from 16 x 16 to 96 x 96 its peak lies
  9.0-9.5% below that of the fixed-opening Kratos solution on the same mesh
  and time step. It is kept for context only.
- Kassiotis et al. (2011, Fig. 7a) use OpenFOAM with two unconstrained faces on
  each side wall and $$p = 0$$ at the outlet; their curve lies between the
  groups. They also note that imposing the pressure at both the inlet and the
  outlet gives a negative mean displacement.

Two pilot runs on the 32 x 32 mesh with the standard solid confirm which
definition each group corresponds to:

| Openings | Peak (m) | Trough (m) | Mean (m) | Reproduces |
|---|---|---|---|---|
| Linear inflow, $$p = 0$$ outlet (group B) | 0.289 | 0.199 | 0.243 | group B |
| Both openings traction free | -0.087 | -0.164 | -0.126 | neither group |

With traction-free openings on both sides the membrane moves down, out of the
cavity, as Kassiotis et al. observed, and matches neither group.

![Published midpoint histories and the two pilot runs](reference/references_and_pilots.png)

The curves are stored in `reference/`, each with a header recording its
source, figure and extraction method. The Valdés, Mok, Wall, Gerbeau and
Vidrascu, and Kassiotis curves are extracted exactly from the vector paths of
the PDF figures and calibrated against each figure's axis ticks or labels. The
Kratos example curve is digitised from the example's 2400 x 1800 PNG, to
about 0.5% of the peak. The Valdés and Mok extractions agree with the independent
digitisations shipped with the CoCoNuT example to 1 mm and 2.3 mm (RMS). Over
the periodic window $$t = 20$$-$$70$$ s the references give:

| Reference | Group | Peak (m) | Trough (m) | Mean (m) |
|---|---|---|---|---|
| Valdés (2007) | B | 0.2695 | 0.1967 | 0.2321 |
| Kratos, openings fixed (Taran 2026), 128 x 128 | B | 0.2835 | 0.2057 | 0.2439 |
| Tiba et al. (2026), Table 3 only | B | 0.2769 | - | 0.2466 |
| Kratos example (Zorrilla), moving openings | - | 0.2619 | 0.2033 | 0.2316 |
| Kassiotis et al. (2011) | - | 0.2433 | 0.2066 | 0.2255 |
| Mok (2001) | A | 0.2149 | 0.1426 | 0.1773 |
| Gerbeau and Vidrascu (2003) | A | 0.2133 | 0.1545 | 0.1828 |
| Wall (1999), to 50 s | A | 0.1770 | 0.1474 | 0.1610 |

Within group B the peak spreads by 5.2% (Valdés to Kratos), the trough by
4.6% and the mean by 6.3%. None of the published sources reports a mesh or
time-step study. The periods agree (5 s), and in every curve the membrane
rises into the cavity.

The fixed-opening Kratos solution is the only group B reference with its own
convergence evidence. It was computed with Kratos Multiphysics 10.3.0, which
shares no code with solids4foam: a P1/P1 VMS-stabilised fluid with Bossak time
integration, a Q1 total Lagrangian St Venant-Kirchhoff solid, and
Dirichlet-Neumann coupling with MVQN at a tolerance of $$10^{-6}$$ m, met in
every step. The side-wall mesh nodes with $$y \ge 0.875$$ are fixed in both
directions, so the openings keep their size. On fluid meshes from 16 x 16 to
128 x 128 at $$\Delta t = 0.0125$$ s the trough converges at order 1.9 and the
mean at 1.35, but the peak, monotone only from 32 x 32, at order 0.4: the
peak extrapolates to about 0.280 m, below the 128 x 128 value of 0.2835 m.
The time step, the coupling tolerance and the solid resolution through the
thickness each change the response by less than $$10^{-5}$$ m or 0.03%. Two
model-form differences from solids4foam remain. The mesh nodes on the side
walls below the openings slide in Kratos and are fixed in solids4foam (see
"Side-wall mesh motion"). At the outlet, Kratos leaves the
outlet velocity to its natural condition, whereas solids4foam imposes a zero
gradient, and imposing $$u_y = 0$$ at the Kratos outlet changes the peak,
trough and mean by 0.5%, 1.7% and 1.0%. The stored curve is the 128 x 128
solution, written every fourth time step; the runs, inputs and scripts are in
the `paper-fsi-verification` repository,
`paper-data/kratos_mok_lid_driven_cavity/` (commit `fda144a`).

## Studies

The members of the first three studies use the IQN-ILS coupling with the
interface predictor, the FSI tolerance $$10^{-5}$$, `pimpleFluid` with the
second-order backward scheme and the tutorial's under-relaxed non-final PIMPLE
outer correctors, and a uniform mesh-motion diffusivity, as the tutorial does.
The mesh study below was recorded with the mesh motion of the tutorial, and so
of `Allverify`: `displacementLaplacian` without a non-orthogonal correction,
with the fluid mesh fixed on the side walls. The time-step and solid studies,
and the iteration counts under "FSI iterations", were recorded with the
`velocityLaplacian` motion and the mesh sliding along the side walls, and have
not been rerun. On the 64 mesh the fixed side walls raise the peak by 0.9% of
the peak (see "Side-wall mesh motion"); the time-step and solid studies measure
differences within one mesh motion.

The comparison window is $$t = 20$$-$$70$$ s, after the start-up transient. For
each member the driver records the mean peak and trough per lid period, the
time-mean, their distance outside the group B envelope, and the largest distance
of the history from the band between the Valdés and fixed-opening Kratos curves.
In the tables below, "FSI its" is the mean/maximum number of coupling iterations
per time step.

- `mesh`: the fluid and solid meshes are refined together (16, 32, 64 and 96
  cells across the cavity and along the membrane, eight cells through the
  membrane), with the time step reduced with the cell size (0.2, 0.1, 0.05 and
  0.025 s), on the high-order solid.
- `timestep`: $$\Delta t = 0.1$$, 0.05 and 0.025 s on the 64 mesh, high-order
  solid.
- `solid`: the standard solid with two and eight cells through the thickness
  against the high-order solid with eight, on the 64 mesh at
  $$\Delta t = 0.1$$ s.
- `monolithicMesh` and `monolithicTimestep`: the meshes and time steps of the
  `mesh` and `timestep` studies with the quasi-monolithic coupling, the default
  of the tutorial on OpenFOAM.com (OpenFOAM.com only).

### Mesh study (high-order solid, eight cells through the membrane)

| Mesh | $$\Delta t$$ (s) | Ranks | Peak (m) | Trough (m) | Mean (m) | FSI its |
|---|---|---|---|---|---|---|
| 16 x 16 | 0.2 | 2 | 0.2962 | 0.1927 | 0.2431 | 3.8/10 |
| 32 x 32 | 0.1 | 2 | 0.2923 | 0.1978 | 0.2440 | 2.5/5 |
| 64 x 64 | 0.05 | 4 | 0.2895 | 0.2014 | 0.2447 | 2.2/6 |
| 96 x 96 | 0.025 | 4 | 0.2882 | 0.2026 | 0.2448 | 1.9/6 |
| 128 x 128 | 0.025 | 4 | 0.2874 | 0.2032 | 0.2448 | 1.9/6 |

The 128 x 128 level is not part of `Allverify`; it uses the time step of the
96 x 96 level.

The peak falls by 1.32%, 0.96%, 0.45% and 0.27% between successive levels, and
the trough rises by 1.74%, 1.23%, 0.43% and 0.22% of the peak. The mean
changes by 0.3% of the peak between the two coarsest levels and by less than
0.03% from the 64 x 64 level on. The changes decrease with every refinement,
but the peak and the trough converge slowly, likely because of the corner
singularities at the lid and at the openings; neither sequence is shown to be
in the asymptotic range, so the remaining discretisation error is not
estimated. The time step matters much less than the mesh (see below).

The fluid mesh passes `checkMesh` at every written time of every level (every
0.2 s on the 16 and 32 meshes, every 0.25 s on the finer ones), with a
non-orthogonality of at most 64 degrees. The largest non-orthogonality is in
the lower corners, where the cells between the rising membrane end and the
fixed side wall are compressed.

### Side-wall mesh motion

The fluid mesh is fixed on the side walls (`fixedValue` for `walls` in
`0/fluid/pointDisplacement`). With the mesh free to slide along them (`slip`),
the wall point below the fixed lower corner of each opening ($$y = 0.875$$ m)
rises past that corner near every midpoint peak, and the wall face between
them is inverted. With the same settings as the mesh study, `checkMesh`
reports incorrectly oriented faces at 33 of the 281 written times on the
96 x 96 mesh (one face, by up to 0.15 mm) and at 106 of 281 on the 128 x 128
mesh (two faces, by up to 0.94 mm); the 16, 32 and 64 meshes stay valid. The
96 x 96 member recorded with `velocityLaplacian` and sliding walls has
both faces inverted at 87 of 281 times. Fixed side walls keep the mesh valid at
every level, at the cost of the more compressed lower corners. The table gives
the peak, trough and mean of each run.

| Mesh | Sliding walls (m) | Fixed walls (m) | Peak, sliding - fixed |
|---|---|---|---|
| 16 x 16 | 0.2932 / 0.1942 / 0.2424 | 0.2962 / 0.1927 / 0.2431 | -1.02% |
| 32 x 32 | 0.2886 / 0.1983 / 0.2424 | 0.2923 / 0.1978 / 0.2440 | -1.27% |
| 64 x 64 | 0.2868 / 0.2019 / 0.2435 | 0.2895 / 0.2014 / 0.2447 | -0.93% |
| 96 x 96 | 0.2860 / 0.2036 / 0.2441 | 0.2882 / 0.2026 / 0.2448 | -0.76% |
| 128 x 128 | 0.2853 / 0.2048 / 0.2443 | 0.2874 / 0.2032 / 0.2448 | -0.75% |

The side-wall condition shifts the peak by about 0.75% of the peak on the
finest meshes, and the gap does not close by 128 x 128. From 32 x 32 on, the
trough difference grows from 0.5 mm to 1.6 mm, and the mean difference shrinks
from 1.7 mm to 0.4 mm. The fixed-opening Kratos solution lets the side-wall
nodes below the openings slide (only the nodes with $$y \ge 0.875$$ m are
fixed), so it corresponds to the sliding walls; its peak lies 0.6-0.7% below
the sliding-wall peak and 1.4-1.6% below the fixed-wall peak from 64 x 64 on.

The following 128 x 128 run used sliding walls. An eight-rank run on UCD Sonic
with the tutorial's mesh motion, an earlier development build, the strict
coupling test (`requireAllResidualMeasures yes`, `nOuterCorr 100`),
`nOuterCorrectors 100` for the fluid and the full normal-momentum interface
pressure condition (`movingWallPressure` with `viscousTerm yes` in `0/fluid/p`)
gives a peak, trough and mean of 0.2853 m, 0.2048 m and 0.2443 m. All 2800
steps meet both residual measures; a step needs 4.0 coupling iterations on
average (median 3), 53 steps need more than 12, 27 more than 20 and 5 more than
50, and the worst, at $$t = 24.6$$ s, needs 72 of the 100 allowed. The slow
steps lie about 0.2 s after the midpoint peaks, at the phase at which the
sliding-wall mesh has inverted faces. With fixed walls the strict settings
stall on the 96 x 96 and 128 x 128 meshes (see "Coupling with fixed side walls"
below). With unrelaxed non-final PIMPLE outer correctors, `velocityLaplacian`
and sliding walls, the 128 x 128 level does not complete: with both solids,
with $$\Delta t = 0.1$$ and 0.025 s, with an initial relaxation factor of 0.02
and with eight outer correctors, the coupled iteration diverges within a single
time step and the solid PETSc SNES solve then fails.

### Coupling with fixed side walls

With fixed side walls and the tutorial settings, a step needs at most 6
coupling iterations on the 64 x 64, 96 x 96 and 128 x 128 levels of the mesh
study (mean 1.9 on the two finest). These settings accept a coupling iteration
when either of the two residual measures meets the tolerance
(`requireAllResidualMeasures` off), and the fluid PIMPLE loop often stops at
its limit of 30 outer correctors without confirmed convergence: in 2788 of the
5368 fluid solves on the 96 x 96 mesh and in 3468 of 5408 on the 128 x 128 mesh
(52% and 64%), and about half of these solves are near the midpoint peaks.

With the standard `corrected` scheme for the mesh motion
(`laplacian(diffusivity,cellDisplacement)`) and otherwise the tutorial
settings, the fixed-wall 128 x 128 run (four ranks, OpenFOAM v2512) does not
complete. Up to $$t = 8.5$$ s the fluid mesh passes `checkMesh`
(non-orthogonality 53 degrees, against 52 degrees with `uncorrected`), the
coupling needs at most 6 iterations per step, and the midpoint follows the
`uncorrected` run to within $$2.4 \times 10^{-5}$$ m. Then the initial
residual of the mesh-motion equation grows from step to step, the largest
Courant number rises from about 4 to 124 between $$t = 8.65$$ and 8.75 s, and
the run aborts in the fluid solve at 8.75 s.

The strict settings require both measures to meet the tolerance
(`requireAllResidualMeasures yes`, `outerCorrTolerance 1e-5`, `couplingReuse 5`
and `nOuterCorr 100` in `constant/fsiProperties.iqnils`) and allow up to 100
fluid outer correctors with residual control (`nOuterCorrectors 100`), with the
tutorial's mesh motion and, on the 96 x 96 and 128 x 128 meshes,
$$\Delta t = 0.025$$ s (UCD Sonic, solids4foam 62860e03f). With fixed walls the
coupling then stalls near the midpoint peaks on the fine meshes, where a step
reaches the coupling iteration limit without meeting the tolerance:

- 96 x 96, zero-gradient interface pressure (as in the tutorial), six ranks:
  stalls at $$t = 14.475$$ s, with the residual between $$2 \times 10^{-5}$$
  and $$3 \times 10^{-4}$$ over the 100 iterations. Every fluid solve
  converges, and the mesh passes `checkMesh`, with a non-orthogonality of
  60.9 degrees at 14.25 s and a skewness of up to 0.94.
- 96 x 96, full normal-momentum interface pressure (`movingWallPressure`
  with `viscousTerm yes`): with `nOuterCorr 50` the coupling stalls at
  $$t = 14.5$$ s; restarted with `nOuterCorr 100`, the run passes 14.5 s and
  stalls at 19.475 s, with the residual between $$10^{-4}$$ and $$10^{-3}$$.
- 128 x 128, zero-gradient interface pressure, eight ranks: stalls at
  $$t = 14.4$$ s, at a midpoint peak, with a final residual of
  $$1.0 \times 10^{-4}$$.
- 128 x 128, full interface pressure: stalls at $$t = 14.4$$ s.
- 16 x 16 (two ranks), 32 x 32 and 64 x 64, zero-gradient interface
  pressure: complete to $$t = 70$$ s, with at most 19 coupling iterations per
  step on 16 x 16 and 18 on 32 x 32. A serial 16 x 16 run diverges within one
  step at $$t = 39.2$$ s (the residual jumps to 1), whereas restarts from 35 s
  with `couplingReuse 0` and 5 both complete, so that failure depends on the
  accumulated IQN-ILS history.

The largest distortion on the 96 x 96 mesh at 14.25 s is in the first cell row
on the membrane, in the corner where the membrane meets the left wall, not at
the openings. With fixed walls the largest non-orthogonality (60.9 degrees;
62.7 degrees at 14.5 s with the full interface pressure) is on the cells two
to seven from the wall, $$x = 0.013$$-0.049 m. With sliding walls the same
angle (60.7 degrees at 15 s) is further from the wall, on cells six to nine,
$$x = 0.048$$-0.072 m, as the sliding wall nodes carry the shear away from the
wall, and the sliding-wall 96 x 96 run with the strict settings converges
with at most 19 coupling iterations. The largest angle alone therefore does
not explain the stall; the distribution of the deformation in that corner
likely does.

### Rank count (64 mesh)

The mesh levels above ran on different numbers of MPI ranks, and solids4foam
issue #696 shows that a small partition can change the result. To separate the
rank count from the refinement, the 64 x 64 level was run twice with identical
inputs, on two and on four ranks (scotch decomposition), with OpenFOAM v2512 on
macOS: the tutorial inputs of this case with the high-order solid, eight cells
through the membrane, $$\Delta t = 0.05$$ s to $$t = 70$$ s, and the strict
coupling settings (`requireAllResidualMeasures yes` and `nOuterCorr 100` in
`constant/fsiProperties.iqnils`, `nOuterCorrectors 100` in
`system/fluid/fvSolution.relaxed`), started with `./Allrun iqnils parallel`.

| Ranks | Peak (m) | Trough (m) | Mean (m) | FSI its |
|---|---|---|---|---|
| 2 | 0.289507 | 0.201388 | 0.244739 | 3.3/33 |
| 4 | 0.289507 | 0.201389 | 0.244739 | 3.2/27 |

The two midpoint histories differ by at most $$2 \times 10^{-6}$$ m at any time
and $$1 \times 10^{-6}$$ m after $$t = 20$$ s, the resolution of the written
history, against changes of 0.3-1.7% of the peak between mesh levels; the
coupling iteration counts differ, but every step meets the tolerance. For these
two runs the sensitivity of the midpoint displacement to the rank count is
therefore negligible. A pair with sliding side walls gives the same agreement.
For the 96 and 128 levels no comparison changing only the rank count was made.
These strict settings change the result of the tutorial settings at this level
by less than $$10^{-5}$$ m. In both runs the fluid mesh, written every 0.25 s,
passes `checkMesh` at every written time.

### Time-step study (64 mesh, high-order solid, 2 ranks)

Recorded with `velocityLaplacian` and sliding side walls.

| $$\Delta t$$ (s) | Peak (m) | Trough (m) | Mean (m) | FSI its |
|---|---|---|---|---|
| 0.1 | 0.2869 | 0.2024 | 0.2438 | 2.5/7 |
| 0.05 | 0.2868 | 0.2019 | 0.2435 | 2.2/6 |
| 0.025 | 0.2868 | 0.2018 | 0.2435 | 1.9/5 |

The response changes by 0.18% and then 0.05% of the peak, much less than the
spread of the references and than the changes between meshes.

### Solid discretisation study (64 mesh, $$\Delta t = 0.1$$ s, serial)

Recorded with `velocityLaplacian` and sliding side walls.

| Solid | Cells in $$h$$ | Peak (m) | Trough (m) | Mean (m) | FSI its | Clock |
|---|---|---|---|---|---|---|
| standard | 2 | 0.2868 | 0.2025 | 0.2438 | 2.5/6 | 2477 |
| standard | 8 | 0.2868 | 0.2025 | 0.2439 | 2.5/6 | 2499 |
| high-order | 8 | 0.2869 | 0.2024 | 0.2438 | 2.5/7 | 3629 |

The standard and the high-order solids give the same response to 0.03% of the
peak, and the standard solid needs only two cells through the thickness. The
membrane carries the pressure almost entirely through tension (its bending
stiffness is $$h^2 / (12 L^2) \approx 3 \times 10^{-7}$$ of $$EA L^2$$), so the
second-order finite volume solid does not suffer the slow convergence seen for
bending-dominated slender structures. The high-order solid gives no accuracy
benefit here and costs 1.5 times as much in this run (1.2 times in an earlier
run on UCD Sonic). It is also more demanding of the
mesh: on the 32 mesh, with two or four cells through the thickness its PETSc
SNES solve stalls within the first second, whereas eight cells work, so the
tutorial and the studies use eight. The high-order solid is the default of the
partitioned case because it was requested; `./Allrun standard` selects the
cheaper standard solid with the same result.

### Quasi-monolithic coupling (6 ranks)

| Study | Mesh | $$\Delta t$$ (s) | Peak (m) | Trough (m) | Mean (m) | Its |
|---|---|---|---|---|---|---|
| `monolithicMesh` | 16 x 16 | 0.2 | 0.2905 | 0.1963 | 0.2427 | 3.6/4 |
| `monolithicMesh` | 32 x 32 | 0.1 | 0.2893 | 0.1996 | 0.2437 | 3.0/4 |
| `monolithicMesh` | 64 x 64 | 0.05 | 0.2879 | 0.2023 | 0.2445 | 3.0/3 |
| `monolithicMesh` | 96 x 96 | 0.025 | 0.2869 | 0.2032 | 0.2445 | 3.0/3 |
| `monolithicTimestep` | 64 x 64 | 0.1 | 0.2880 | 0.2029 | 0.2448 | 3.0/4 |
| `monolithicTimestep` | 64 x 64 | 0.05 | 0.2879 | 0.2023 | 0.2445 | 3.0/3 |
| `monolithicTimestep` | 64 x 64 | 0.025 | 0.2877 | 0.2021 | 0.2443 | 3.0/3 |

"Its" is the mean/maximum number of Newton iterations per time step.

The response changes by 1.13%, 0.97% and 0.34% of the peak between successive
meshes, and by 0.21% and 0.09% between successive time steps. On the 96 x 96
mesh the peak, trough and mean are within 0.5% of the partitioned ones. As for
the partitioned coupling, the sequence is not shown to be in the asymptotic
range.

The start-up is more sensitive to the mesh than the periodic response: the
history differs from that on the 96 x 96 mesh by at most 22 mm on the 32 x 32
mesh and 7.4 mm on the 64 x 64 mesh, both between 5 and 6 s, against 4.4 mm and
1.0 mm after 20 s.

The moving fluid mesh passes `checkMesh` at all 36 written times of every
member, with a non-orthogonality of at most 66 degrees, and the peak and the
trough repeat from one lid period to the next to 0.2% of the peak.

### FSI iterations

With IQN-ILS and the predictor, a time step needs 2.5 coupling iterations on
average on the 32 mesh at $$\Delta t = 0.1$$ s (at most 6), and 2.5 on the 64
mesh at $$\Delta t = 0.1$$ s; halving the time step reduces this to 2.2 and
1.9. Aitken relaxation
(`./Allrun aitken`) gives the same response with 5.1 iterations per step on the
32 mesh.
For comparison, at $$\Delta t = 0.1$$ s Mok (2001) reports 15
iterations in the first step without relaxation and 8 with the best fixed
relaxation factor 0.825, with Aitken and steepest-descent relaxation 1-2
iterations cheaper than that over the run; Küttler and Wall (2008, Fig. 4,
tolerance $$10^{-7}$$, constant predictor) report about 5-7 iterations for
Aitken and 2-4 for their Newton-Krylov variants; Kassiotis et al. (2011) report
a mean of 17 for Aitken at tolerance $$10^{-7}$$; Valdés (2007) reports 6-8
for Aitken at $$\Delta t = 0.01$$ s. Bogaers et al. (2014) do not use this
case. The residual definitions and tolerances differ, so the comparison is
indicative only: IQN-ILS needs fewer iterations than the published
relaxation methods, and the solids4foam Aitken implementation about as many.

The relaxed PIMPLE outer correctors make each fluid solve more expensive: the
tutorial (32 mesh, serial) takes 1.5 times as long as with four unrelaxed outer
correctors, and on the 64 and 96 meshes about one fluid solve per time step
reaches the limit of 30 outer correctors (with fixed side walls 52% and 64% of
the fluid solves on the 96 and 128 meshes reach it; see "Coupling with fixed
side walls"). In exchange the coupling converges also when every residual
measure must meet the tolerance (`requireAllResidualMeasures`): with four
unrelaxed correctors, IQN-ILS then stagnates above the tolerance in some time
steps on the 16, 96 and 128 meshes and on the 64 mesh at $$\Delta t = 0.1$$ s,
whereas with the relaxed correctors these runs meet it in every time step to
$$t = 70$$ s. With fixed side walls the relaxed correctors do not prevent the
stall on the 96 and 128 meshes (see "Coupling with fixed side walls"). The
relaxation changes the peak, trough and mean of the tutorial by 0.10%, 0.21%
and 0.14%.

A fluid solve that reaches the limit of 30 is accepted without confirmed
convergence (PIMPLE does not check the residuals at its last permitted
corrector). In the solve of the last coupling iteration, which gives the
accepted solution, this happens in 3.6% of the time steps on the 64 mesh, 27%
on the 96 mesh and 0.1% on the 64 mesh at $$\Delta t = 0.1$$ s, with pre-final
velocity residuals up to 8.6 times the tolerance. To measure the effect, these
three members were rerun (OpenFOAM v2512, two ranks) with a limit of 100, which
no fluid solve reaches (at most 74 outer correctors), and with a limit of 100
together with ten times tighter residual tolerances (pressure $$10^{-5}$$,
velocity $$10^{-7}$$) and linear solver tolerances of $$10^{-10}$$ (at most
91). The peak, trough and mean change by at most 0.002%, and the midpoint
history by at most $$2.2 \times 10^{-5}$$ m (0.008% of the peak) at any time,
against changes of 0.4-1.6% of the peak between mesh levels. For these three
members the sensitivity of the midpoint displacement to the limit of 30 is
therefore negligible against the changes between meshes, and the limit is kept.
The periodic peak and trough of the vertical force on the membrane change by up
to 0.25% and 0.43% (96 mesh), against 2.5% and 1.5% between the 64 and 96
meshes. On the 96 mesh the instantaneous force fluctuates from step to step by
up to 7% of its peak; the two runs with a limit of 100 differ from each other
in this fluctuation about as much as from the run with 30, so tighter fluid
convergence does not remove it.

## Acceptance criteria

`Allverify` returns zero only when every check passes. The numbers are in
`reference/mokLidDrivenCavity_verification_references.json`.

- `mesh`, `timestep` and their monolithic counterparts: the change in the
  periodic response (the larger of the peak and trough changes) between
  successive members decreases, or is already below 0.1% of the peak, and the
  last change is below 1% of the peak.
- `monolithicMesh` and `monolithicTimestep`, every member: the fluid mesh,
  written every 2 s, always passes `checkMesh` with a non-orthogonality below 70
  degrees, and the peak and the trough repeat from period to period to 0.5% of
  the peak. These checks cover the failures seen with other mesh motions late in
  the run, which the regression test, to 5 s, cannot see.
- `solid`: every member agrees with the high-order solid to 1% of the peak.
- For the finest member of each mesh and time-step study and every `solid`
  member, the result is compared with the group B references rather than with
  any single one of them:
  - the peak, trough and mean must lie within 5% of the envelope spanned by
    Valdés, the fixed-opening Kratos solution and Tiba et al. (Tiba gives
    only the peak and the mean): at most 5% above its maximum and at most 5%
    below its minimum. The envelopes are 0.2695-0.2835 m for the peak,
    0.1967-0.2057 m for the trough and 0.2321-0.2466 m for the mean;
  - after $$t = 20$$ s, the history must stay within 10% of the peak of the
    band between the Valdés and fixed-opening Kratos curves, which at each
    time runs from the lower to the higher of the two. The peak used is the
    smaller of the two curve peaks.

The published group B values are single-mesh results, so the checks accept any
result within the spread of the independent group B codes plus a 5% allowance,
and reject results that leave it. The fixed-opening Kratos solution is the
only one of them with its own convergence study.

A `--quick` run exercises the two coarsest members of each study to
$$t = 10$$ s, before the periodic state, and checks only that they complete.

## Interpretation

- None of the published references demonstrates mesh or time-step insensitivity:
  each gives one solution on one mesh (32 x 32 fluid elements in Mok, Valdés,
  the Kratos example and Kassiotis et al., 64 x 64 in Wall) at one time step.
  The fixed-opening Kratos solution is the exception.
- The measured changes of the solids4foam solution with the mesh and the time
  step are small: the peak changes by 0.45% of itself between the 64 and 96
  meshes and by a further 0.27% on the 128 mesh, and, with `velocityLaplacian`
  and sliding side walls, by 0.05% of the peak between $$\Delta t = 0.05$$ and
  0.025 s. The standard and the high-order solids agree to 0.03%. These
  changes do not bound the remaining discretisation error, which has not been
  estimated: the peak and the trough have not been shown to be in the
  asymptotic range.
- The fixed-opening Kratos solution agrees with solids4foam to about 1.5%. On
  the same combined sequence (16 x 16 at 0.2 s to 96 x 96 at 0.025 s) the peak
  differs by -2.9%, -1.4%, -1.6% and -1.5%, the trough by +6.5%, +5.0%, +2.5%
  and +1.6%, and the mean by +1.1%, +1.4%, +0.08% and -0.25% (Kratos relative to
  solids4foam); on the 128 x 128 mesh (Kratos at $$\Delta t = 0.0125$$ s) by
  -1.4%, +1.2% and -0.34%. The trough difference shrinks with every refinement
  and the peak difference stays at about 1.5% from 32 x 32 on. After
  $$t = 20$$ s the 128 x 128 history differs from the Kratos 128 x 128 curve by
  at most 4.4 mm, 1.5% of the peak. With the solids4foam mesh sliding along
  the side walls, as the Kratos mesh does below the openings, the solids4foam
  peak is about 0.75% lower (see "Side-wall mesh motion"), so the side walls
  likely account for part of the difference; the sliding runs invert wall faces
  on the two finest meshes, so the size of that part is not established. The
  different outlet conditions move the Kratos peak by about 0.5%.
- Both codes therefore place the peak on their finest meshes above the published
  group B values of Valdés and Tiba et al., and the trough above that of Valdés
  (Tiba et al. give no trough), with the mean inside their range. The published
  solutions use numerically dissipative time integrators (generalised-alpha and
  Bossak schemes) on single, coarse meshes, but whether that explains the
  difference has not been established.
- The peak is still changing with refinement in both codes: in solids4foam by
  0.45% from the 64 to the 96 mesh and by 0.27% from the 96 to the 128 mesh; in
  Kratos at a fixed time step at an observed order of about 0.4, towards an
  extrapolated 0.280 m. The outlet condition alone changes the Kratos peak by
  about 0.5%, and the side-wall condition the solids4foam peak by about 0.75%.
  The remaining peak difference between the codes is therefore not attributed to
  the discretisation error of either code.

## Recorded results

The mesh study was recorded on 19-20 December 2026 on a Mac Studio (macOS,
OpenFOAM v2512, PETSc), with solids4foam built from this branch. Each level ran
as `./Allrun iqnils parallel` on a copy of the tutorial with the mesh, time step
and end time that `Allverify` sets, with the fluid mesh written every 0.25 s
(0.2 s on the 16 and 32 meshes) for `checkMesh`, on two ranks for the 16 and 32
meshes and four for the finer ones. The members were not run through `Allverify`
itself; its mesh-study checks, evaluated with the driver's own functions on
these runs, pass. The 128 x 128 level took 9159 s on four ranks, with other runs
on the same machine.

The time-step and solid studies, and an earlier mesh study with the same mesh
motion, were recorded on 3-4 December 2026 on xenosim, a UCD Slurm node with two
AMD EPYC 9684X processors, with the Linux OpenFOAM v2512 package, PETSc 3.24,
and solids4foam built natively from this branch (source identical to
`development` at `d98596197`; only this case's documentation and verification
inputs differ). Each member ran as its own Slurm job with the driver's own case
set-up, on two ranks for `mesh` and `timestep` (four for the 96 x 96 member) and
serially for `solid`, so no member is affected by the small-partition fault of
solids4foam issue #696, which appears on eight ranks for the 16 x 16 and 32 x 32
meshes. The combined summary was then written by `./Allverify --reuse`, which
passes every check. The peak, trough and mean reproduce the values recorded
earlier on UCD Sonic with the same settings to the four digits of the tables,
and those of the 64 x 64 and 96 x 96 members to $$10^{-6}$$ m.

The margins of the finest members to the acceptance limits are:

| Member | Check | Value | Outside envelope | Margin to limit |
|---|---|---|---|---|
| mesh96 | peak | 0.2882 m | +1.67% | 3.33% |
| mesh96 | trough | 0.2026 m | inside | 6.52% |
| mesh96 | mean | 0.2448 m | inside | 5.73% |
| mesh96 | history band | 1.93% of peak | - | 8.07% |
| dt0.025 | peak | 0.2868 m | +1.17% | 3.83% |
| dt0.025 | trough | 0.2018 m | inside | 6.93% |
| dt0.025 | mean | 0.2435 m | inside | 6.27% |
| dt0.025 | history band | 1.36% of peak | - | 8.64% |
| highOrder_ny8 | peak | 0.2869 m | +1.19% | 3.81% |
| highOrder_ny8 | trough | 0.2024 m | inside | 6.62% |
| highOrder_ny8 | mean | 0.2438 m | inside | 6.14% |
| highOrder_ny8 | history band | 1.31% of peak | - | 8.69% |

The mesh96 rows are for the fixed side walls, the dt0.025 and highOrder_ny8 rows
for `velocityLaplacian` with sliding walls. Every result lies inside, or within
1.7% of, the group B envelope; the peak is the binding check. On the 128 x 128
mesh the peak lies 1.40% above the envelope. The mesh and time-step tables give
no clock times. The xenosim node was shared with other users' jobs, and there
the 64 x 64 member took 4211 s on two ranks, 2.8 times as long as in the earlier
Sonic run, so the xenosim times, including the solver clock times in seconds in
the solid table, indicate the relative, not the absolute, cost. The 96 x 96
member took 10461 s on four ranks.

With `--quick` the driver runs the two coarsest members of each study to
$$t = 10$$ s, which took about 12 minutes on two ranks in the earlier Sonic
run (not repeated on xenosim).

The quasi-monolithic studies were recorded on 17 December 2026 on a Mac Studio
(macOS, OpenFOAM v2512, PETSc), on six ranks per member, and pass every
check: `./Allverify --study monolithicMesh,monolithicTimestep --cores 6`. The
96 x 96 member took 1407 s on six ranks, with other runs on the same machine.

## Known limitations

- The finest level of the mesh study is 96 x 96; the 128 x 128 level (see the
  mesh study) is not part of `Allverify`. The time-step and solid studies were
  recorded with `velocityLaplacian` and sliding side walls, which on the
  96 x 96 and 128 x 128 meshes invert wall faces below the openings, and have
  not been rerun with the tutorial's mesh motion.
- The study was run on OpenFOAM.com only. The tutorial also runs on OpenFOAM.org
  and foam-extend, but their results differ (see the tutorial README): on
  foam-extend, which runs with four unrelaxed PIMPLE outer correctors until #795
  is fixed, and with `velocityLaplacian` and the mesh sliding along the side
  walls (untested with fixed walls), the midpoint displacement at t = 5 s is 4%
  smaller and the vertical force on the membrane about 0.08 of that on the
  other forks. The difference includes the side-wall condition as well as a
  lower pressure next to the membrane.
- With fixed side walls, the strict coupling settings stall near the midpoint peaks
  on the 96 x 96 and 128 x 128 meshes (see "Coupling with fixed side
  walls").
- Two group B references give the full history: Valdés, extracted from vector
  data, and the fixed-opening Kratos solution, as computed. Tiba et al. give
  scalar values only. The Kratos and solids4foam outlet and side-wall mesh
  conditions differ, and the two codes agree to about 1.5%.

`verification/Allclean` removes the generated `work/` and `postProcessing/`
directories, as does `./Allclean all` in the case directory; the plain case
`./Allclean` keeps them.

## References

- Wall, W.A. (1999). Fluid-Struktur-Interaktion mit stabilisierten Finiten
  Elementen. PhD thesis, Universität Stuttgart.
- Mok, D.P. (2001). Partitionierte Lösungsansätze in der Strukturdynamik und
  der Fluid-Struktur-Interaktion. PhD thesis, Universität Stuttgart.
- Gerbeau, J.-F., Vidrascu, M. (2003). A quasi-Newton algorithm based on a
  reduced model for fluid-structure interaction problems in blood flows.
  INRIA Research Report 4691.
- Förster, C., Wall, W.A., Ramm, E. (2007). Artificial added mass instabilities
  in sequential staggered coupling of nonlinear structures and incompressible
  viscous flows. Comput. Methods Appl. Mech. Engrg. 196:1278-1293.
- Valdés Vázquez, J.G. (2007). Nonlinear analysis of orthotropic membrane and
  shell structures including fluid-structure interaction. PhD thesis,
  Universitat Politècnica de Catalunya.
- Küttler, U., Wall, W.A. (2008). Fixed-point fluid-structure interaction
  solvers with dynamic relaxation. Comput. Mech. 43:61-72.
- Kassiotis, C., Ibrahimbegovic, A., Niekamp, R., Matthies, H.G. (2011).
  Nonlinear fluid-structure interaction problem. Part I: implicit partitioned
  algorithm, nonlinear stability proof and validation examples. Comput. Mech.
  47:305-323.
- Kratos Multiphysics Examples, FSI lid driven cavity (R. Zorrilla).
- Taran, A. (2026). Kratos Multiphysics 10.3.0 solution of the group B lid
  driven cavity with fixed openings. paper-fsi-verification,
  `paper-data/kratos_mok_lid_driven_cavity/`.
- Tiba, A. et al. (2026). Online adaptive non-intrusive model reduction via
  manifold interpolation and subspace updates: application to FSI convergence
  acceleration. arXiv:2609.16876.
