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
thickness each change the response by less than $$10^{-5}$$ m or 0.03%. The
one model-form difference from solids4foam is the outlet: Kratos leaves the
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
Their results below were recorded with `velocityLaplacian` mesh motion, whereas
the partitioned tutorial, and so `Allverify`, uses `displacementLaplacian`. The
change of mesh motion moves the peak, trough and mean by +0.02%, +0.12% and
+0.06% on the 16 mesh, by less than 0.01%, +0.06% and +0.02% on the 32 mesh, and
by +0.02%, -0.25% and -0.10% on the 96 mesh (see the mesh study); the 64 member
has not been rerun with the tutorial settings.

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

### Mesh study (high-order solid, eight cells through the membrane, 2 ranks)

| Mesh | $$\Delta t$$ (s) | Peak (m) | Trough (m) | Mean (m) | FSI its |
|---|---|---|---|---|---|
| 16 x 16 | 0.2 | 0.2932 | 0.1939 | 0.2423 | 3.8/8 |
| 32 x 32 | 0.1 | 0.2886 | 0.1982 | 0.2423 | 2.5/6 |
| 64 x 64 | 0.05 | 0.2868 | 0.2019 | 0.2435 | 2.2/6 |
| 96 x 96 | 0.025 | 0.2860 | 0.2041 | 0.2443 | 1.9/5 |

The 96 x 96 member ran on four ranks.

The response changes by 1.61%, 1.29% and 0.77% of the peak between successive
levels. The mean varies by 0.8% over the four levels. The 16, 32 and 64 levels
give the peak an observed order of about 1.4 and an extrapolated value of
about 0.286 m, which the 128 level below falls under. The trough changes more
slowly, at an observed order below 0.5, and is still rising by 0.8% of the
peak at the finest level. Neither sequence is shown to be in the asymptotic
range, so the remaining discretisation error is not estimated. The time step
matters much less than the mesh (see below), so halving it with each mesh
level only removes a small contribution.

A 128 x 128 level at $$\Delta t = 0.025$$ s, run separately on four ranks
(3.5 hours, on UCD Sonic with the same settings), with the earlier
`velocityLaplacian` mesh motion, and not part of the study, completes: peak
0.2848 m, trough 0.2058 m and mean 0.2446 m, with 1.9/6 coupling iterations,
within 0.5% of the fixed-opening Kratos solution on the same mesh (Kratos lower
by 0.46%, 0.03% and 0.28%). The response changes by 0.59% of the peak from the
96 level, continuing the decrease, but the peak falls by 0.42%, more than
between the 64 and 96 levels and below the 0.286 m extrapolated from the coarser
levels: the peak, too, is still changing by about 0.4% per refinement.

With the current mesh motion the same level was run on eight ranks (scotch) on
UCD Sonic, with an earlier development build of solids4foam and the tutorial
inputs (`./Allrun iqnils`, high-order solid) changed only in: the strict
coupling test (`requireAllResidualMeasures yes`, with the tutorial's tolerance
of $$10^{-5}$$) with `nOuterCorr 100`; `nOuterCorrectors 100` for the fluid; and
the full normal-momentum pressure condition on the interface
(`movingWallPressure` with `viscousTerm yes` in `0/fluid/p`, where the tutorial
uses `zeroGradient`). It gives a peak of 0.2853 m, a trough of 0.2048 m and a
mean of 0.2443 m; the fixed-opening Kratos solution differs by -0.63%, +0.48%
and -0.15%. All 2800 time steps meet both residual measures, and no fluid solve
reaches its corrector limit. A step needs 4.0 coupling iterations on average
(median 3); 53 steps need more than 12, 27 more than 20 and 5 more than 50, and
the worst step, at $$t = 24.6$$ s, needs 72 of the 100 allowed. The slow steps
lie about 0.2 s after the midpoint peaks, at the phase at which the two-rank
repeat below has inverted wall faces (this run was checked every 5 s only), and
the mesh-motion residual falls steadily through them. The worst step leaves a
margin of 28 iterations to the limit.

A repeat of this level to $$t = 20$$ s on two ranks, on macOS with the build
of this branch, the same strict coupling settings and the tutorial's
`zeroGradient` interface pressure, needs at most 7 coupling iterations per
step (mean 2.5), where the eight-rank run needs up to 50 (at
$$t = 14.625$$ s). The two runs differ in the interface pressure condition,
the build, the machine and the rank count, and these effects have not been
separated.

The 128 x 128 mesh with the current mesh motion is not valid throughout the run,
so this level is not clean convergence evidence. Around the midpoint peaks from
the third lid period on, two side-wall faces, one directly below each opening,
are inverted: the mesh slides along the side walls, and the wall point below the
fixed lower corner of each opening rises past that corner, by up to 0.94 mm on
the left and 0.61 mm on the right. `checkMesh` then reports two incorrectly
oriented faces and two highly skewed faces; all cell volumes stay positive. In
the eight-rank run, whose fields were reconstructed every 5 s only, `checkMesh`
passes at 5 and 10 s and fails at every written time from 15 to 70 s, with the
same two incorrectly oriented faces, two highly skewed faces (skewness 4.7-4.8),
a non-orthogonality of at most 62 degrees and a smallest cell volume of
$$1.7 \times 10^{-6}$$ m$$^3$$; the 5 s spacing cannot show whether its mesh
recovers between the peaks. In the two-rank repeat (fluid mesh written every
0.25 s) the faces are inverted from $$t = 13.5$$ to 15.5 s and from 18.5 s to
the end of the run, around the midpoint peaks at 14.4 and 19.5 s, and valid in
between. The 96 x 96 mesh has the same problem. A rerun of the 96 x 96 member of
the mesh study with its recorded inputs (`velocityLaplacian`, four ranks, fluid
mesh written every 0.25 s; on macOS with the build of this branch) reproduces
its peak, trough and mean to the four digits of the table (0.285964 m,
0.204118 m and 0.244298 m), and the same two wall faces are inverted around
every midpoint peak from $$t = 13.75$$ s to the end of the run, for 1.5-2 s each
time, at 87 of the 281 written times; the wall points rise past the opening
corners by up to 1.07 mm on the left and 0.85 mm on the right. With the current
mesh motion and the tutorial settings, the same level (four ranks, written every
0.25 s) gives a peak, trough and mean of 0.286035 m, 0.203606 m and 0.244058 m,
within 0.25% of the recorded member. Only the left face is then inverted, by up
to 0.15 mm, for about 0.75 s around every peak from $$t = 19.25$$ s on (33 of
the 281 written times), and one face is highly skewed (skewness up to 4.7)
around every peak from 14.25 s; the right wall point stays 0.26 mm below its
corner. The current mesh motion therefore reduces the inversion on the 96 x 96
mesh but does not avoid it. In the two 64 x 64 runs with the current mesh motion
below, the fluid mesh passes `checkMesh` at every written time. Keeping these
faces valid needs a different mesh motion next to the openings.

With unrelaxed non-final PIMPLE outer correctors the 128 x 128 level does not
complete: with both solids, with $$\Delta t = 0.1$$ and 0.025 s, with an initial
relaxation factor of 0.02 and with eight outer correctors, the coupled iteration
diverges within a single time step and the solid PETSc SNES solve then fails.

### Rank count (64 mesh, current mesh motion)

The mesh levels above ran on different numbers of MPI ranks, and solids4foam
issue #696 shows that a small partition can change the result. To separate the
rank count from the refinement, the 64 x 64 level was run twice with identical
inputs, on two and on four ranks (scotch decomposition), with OpenFOAM v2512 on
macOS: the tutorial inputs of this case with the high-order solid, eight cells
through the membrane, $$\Delta t = 0.05$$ s to $$t = 70$$ s, and the strict
coupling settings of the 128 x 128 run (`requireAllResidualMeasures yes` and
`nOuterCorr 100` in `constant/fsiProperties.iqnils`, `nOuterCorrectors 100` in
`system/fluid/fvSolution.relaxed`), with the tutorial's `zeroGradient` interface
pressure, started with `./Allrun iqnils parallel`.

| Ranks | Peak (m) | Trough (m) | Mean (m) | FSI its |
|---|---|---|---|---|
| 2 | 0.286819 | 0.201909 | 0.243512 | 2.7/6 |
| 4 | 0.286819 | 0.201909 | 0.243512 | 2.7/6 |

The two midpoint histories differ by at most $$2 \times 10^{-6}$$ m at any time
and $$1 \times 10^{-6}$$ m after $$t = 20$$ s, the resolution of the written
history, against changes of 0.6-1.6% of the peak between mesh levels. For these
two runs the sensitivity of the midpoint displacement to the rank count is
therefore negligible; for the 96 and 128 levels, and the recorded
`velocityLaplacian` members, no comparison changing only the rank count was
made. In both runs the fluid mesh, written every 0.25 s, passes `checkMesh` at
every written time, with a non-orthogonality of at most 60 degrees. The same
level in the series behind the current-motion 128 x 128 result above, run on
four ranks on UCD Sonic with the earlier build and the `movingWallPressure`
interface condition, gave a peak, trough and mean lower by
$$2.3 \times 10^{-5}$$, $$1.2 \times 10^{-4}$$ and $$4.9 \times 10^{-5}$$ m (at
most 0.06% of the peak). The rank count was the same; the interface pressure
condition, the build and the machine differ, and their effects were not
separated.

### Time-step study (64 mesh, high-order solid, 2 ranks)

| $$\Delta t$$ (s) | Peak (m) | Trough (m) | Mean (m) | FSI its |
|---|---|---|---|---|
| 0.1 | 0.2869 | 0.2024 | 0.2438 | 2.5/7 |
| 0.05 | 0.2868 | 0.2019 | 0.2435 | 2.2/6 |
| 0.025 | 0.2868 | 0.2018 | 0.2435 | 1.9/5 |

The response changes by 0.18% and then 0.05% of the peak, much less than the
spread of the references and than the changes between meshes.

### Solid discretisation study (64 mesh, $$\Delta t = 0.1$$ s, serial)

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
reaches the limit of 30 outer correctors. In exchange the coupling converges
also when every residual measure must meet the tolerance
(`requireAllResidualMeasures`): with four unrelaxed correctors, IQN-ILS then
stagnates above the tolerance in some time steps on the 16, 96 and 128 meshes
and on the 64 mesh at $$\Delta t = 0.1$$ s, whereas with the relaxed
correctors these runs meet it in every time step to $$t = 70$$ s. The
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

- None of the published references demonstrates mesh or time-step
  insensitivity: each gives one solution on one mesh (32 x 32 fluid elements
  in Mok, Valdés, the Kratos example and Kassiotis et al., 64 x 64 in Wall) at
  one time step. The fixed-opening Kratos solution is the exception.
- The measured changes of the solids4foam solution with the mesh and the
  time step are small: the peak changes by 0.3% of itself between the 64 and
  96 meshes (the whole response by 0.8% of the peak) and by a further 0.4% on
  the separate 128 mesh, and by 0.05% of the peak between
  $$\Delta t = 0.05$$ and 0.025 s. The standard and the high-order solids
  agree to 0.03%. These changes do not bound the remaining discretisation
  error, which has not been estimated: the peak and the trough have not been
  shown to be in the asymptotic range.
- The fixed-opening Kratos solution agrees closely with solids4foam. On the
  same combined sequence (16 x 16 at 0.2 s to 96 x 96 at 0.025 s) the peak
  differs by -1.9%, -0.14%, -0.64% and -0.71%, the trough by +5.8%, +4.8%,
  +2.2% and +0.86%, and the mean by +1.5%, +2.1%, +0.57% and -0.04% (Kratos
  relative to solids4foam). The trough difference shrinks with every
  refinement and the mean difference from 32 x 32 on, the peak difference
  stays below 1% from 32 x 32 on, and the largest difference between the
  96 x 96 histories after $$t = 20$$ s is 2.3 mm, 0.8% of the peak. On the
  128 x 128 mesh the peaks differ by 0.46%. This is within the resolution of
  about 1% set by the different outlet conditions.
- Both codes therefore place the peak on their finest meshes above the
  published group B values of Valdés and Tiba et al., and the trough above
  that of Valdés (Tiba et al. give no trough), with the mean inside their
  range. The published solutions use numerically dissipative
  time integrators (generalised-alpha and Bossak schemes) on single, coarse
  meshes, but whether that explains the difference has not been established.
- The peak is still changing with refinement in both codes: in solids4foam by
  0.3% from the 64 to the 96 mesh and by 0.42% from the 96 to the 128 mesh;
  in Kratos at a fixed time step at an observed order of about 0.4, towards an
  extrapolated 0.280 m. The outlet condition alone changes the Kratos peak by
  about 0.5%. The remaining peak difference between the codes is therefore
  not attributed to the discretisation error of either code.

## Recorded results

Recorded on 3-4 December 2026 on xenosim, a UCD Slurm node with two AMD EPYC
9684X processors, with the Linux OpenFOAM v2512 package, PETSc 3.24, and
solids4foam built natively from this branch (source identical to
`development` at `d98596197`; only this case's documentation and verification
inputs differ). Each of the ten members ran as its own Slurm job with the
driver's own case set-up, on two ranks for `mesh` and `timestep` (four for the
96 x 96 member) and serially for `solid`, so no member is affected by the
small-partition fault of solids4foam issue #696, which appears on eight ranks
for the 16 x 16 and 32 x 32 meshes.
The combined summary was then written by `./Allverify --reuse`, which passes
every check. The peak, trough and mean reproduce the values recorded earlier
on UCD Sonic with the same settings to the four digits of the tables, and
those of the 64 x 64 and 96 x 96 members to $$10^{-6}$$ m. The case
regression test (`regressionTest.sh`) passes with the OpenFOAM.com references
unchanged.

The margins of the finest members to the acceptance limits are:

| Member | Check | Value | Outside envelope | Margin to limit |
|---|---|---|---|---|
| mesh96 | peak | 0.2860 m | +0.88% | 4.12% |
| mesh96 | trough | 0.2041 m | inside | 5.79% |
| mesh96 | mean | 0.2443 m | inside | 5.93% |
| mesh96 | history band | 1.07% of peak | - | 8.93% |
| dt0.025 | peak | 0.2868 m | +1.17% | 3.83% |
| dt0.025 | trough | 0.2018 m | inside | 6.93% |
| dt0.025 | mean | 0.2435 m | inside | 6.27% |
| dt0.025 | history band | 1.36% of peak | - | 8.64% |
| highOrder_ny8 | peak | 0.2869 m | +1.19% | 3.81% |
| highOrder_ny8 | trough | 0.2024 m | inside | 6.62% |
| highOrder_ny8 | mean | 0.2438 m | inside | 6.14% |
| highOrder_ny8 | history band | 1.31% of peak | - | 8.69% |

Every result lies inside, or within 1.2% of, the group B envelope; the peak
is the binding check. The mesh and time-step tables give no clock times. The
xenosim node was shared with other users' jobs, and there the 64 x 64 member
took 4211 s on two ranks, 2.8 times as long as in the earlier Sonic run, so
the xenosim times, including the solver clock times in seconds in the solid
table, indicate the relative, not the absolute, cost. The 96 x 96 member took
10461 s on four ranks.

With `--quick` the driver runs the two coarsest members of each study to
$$t = 10$$ s, which took about 12 minutes on two ranks in the earlier Sonic
run (not repeated on xenosim).

The quasi-monolithic studies were recorded on 17 December 2026 on a Mac Studio
(macOS, OpenFOAM v2512, PETSc), on six ranks per member, and pass every
check: `./Allverify --study monolithicMesh,monolithicTimestep --cores 6`. The
96 x 96 member took 1407 s on six ranks, with other runs on the same machine.

## Known limitations

- The finest level of the mesh study is 96 x 96; a separate 128 x 128 run (see
  the mesh study) is not part of it. On the 128 x 128 mesh two side-wall faces
  below the openings are inverted: with the current mesh motion around the peaks
  from the third lid period on, and with `velocityLaplacian` at least at
  $$t = 70$$ s. The 128 x 128 results, including the peak changes quoted for
  them above and in the tutorial README, are therefore not clean convergence
  evidence. The 96 x 96 member, recorded with `velocityLaplacian`, has the same
  two faces inverted around every peak from $$t = 13.75$$ s on, and with the
  current mesh motion one of them is still inverted around every peak from
  $$t = 19.25$$ s on, so the 96 x 96 level is not clean convergence evidence
  either.
- The study was run on OpenFOAM.com only. The tutorial also runs on OpenFOAM.org
  and foam-extend, but their results differ (see the tutorial README): on
  foam-extend, which runs with four unrelaxed PIMPLE outer correctors until #795
  is fixed, the midpoint displacement at t = 5 s is 3% smaller and the vertical
  force on the membrane about a tenth.
- Two group B references give the full history: Valdés, extracted from vector
  data, and the fixed-opening Kratos solution, as computed. Tiba et al. give
  scalar values only. The Kratos and solids4foam outlet conditions differ, which
  limits their comparison to about 1%.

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
