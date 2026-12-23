---
sort: 17
---

# Flexible riser in a uniform current: `flexibleRiser`

Prepared by Ivan Batistić

This case is work in progress: four coupled runs have failed, the longest one
67 time units after the coupling started, and the mesh motion solver set
after it has only been used for six coupled time-steps (see
[Status](#status)).

---

## Tutorial Aims

- Demonstrates a three-dimensional fluid-solid interaction case with a
  slender structure under tension: a riser with a length of 50 diameters.
- Shows how to apply the tension as a prestress (`prestress yes;` and
  `0/solid/Fpre`) with both ends of the riser fixed.
- Shows how to build fluid and solid meshes that conform at the interface
  when the fluid mesh is refined locally with `refineMesh`.
- Shows how to solve only the fluid at first and switch the coupling on later
  (`couplingStartTime`).

---

## Case Overview

Vortex-induced vibration of a tensioned riser in a uniform current. The
set-up follows Section 7.4.3 and Fig. 7.21 of Jaiman and Joshi (2021), but
with a riser 50 diameters long instead of 481.5, so the results cannot be
compared with the book or with the experiment it uses. They are meant to be
compared with an independent code.

Everything is non-dimensional: the riser diameter is `D = 1`, the inlet
velocity is `U = 1` and the fluid density is 1, so time is in units of `D/U`.

| Quantity | Value | Where it is set |
| --- | --- | --- |
| Reynolds number | 4000 | `nu` in `constant/fluid/transportProperties` |
| Riser length | 50 D | the fluid and solid mesh dictionaries |
| Mass ratio | 2.23 | `rho` in `constant/solid/mechanicalProperties` |
| Bending stiffness | 2460.2 | `E` in `constant/solid/mechanicalProperties` |
| Tension | 550.617 | `0/solid/Fpre` |
| Time-step | 1/64 | `deltaT` in `system/controlDict` |

The riser length appears as `zTop` in `system/fluid/blockMeshDict`, as
`thickness` in `system/fluid/extrudeMeshDict` and as `zMin` in
`system/solid/blockMeshDict`.

The tension and the bending stiffness are those of the book scaled with the
square and the fourth power of the riser length, which leaves the natural
frequencies of the riser unchanged. In vacuum the first two are 0.195 and
0.401 with the fixed ends used here; with the pinned ends of the book they
would be 0.179 and 0.367.

Other differences from the book:

- the riser is a solid cylinder, not a pipe;
- both ends are fixed (`fixedDisplacement`), not pinned, and the tension is
  applied as a prestress (`prestress yes;` and `0/solid/Fpre`), so it is not
  held constant as the riser deflects;
- there is no turbulence model;
- Poisson's ratio is not given in the book: 0.3 is assumed.

The fluid and solid meshes conform at the riser, with 96 faces around it and
100 along it, and `directMap` transfers the interface data.

| Mesh | Cells | Maximum aspect ratio |
| --- | --- | --- |
| Fluid | 884,800 | 158 |
| Solid | 96,000 | 37 |

Both meshes pass all `checkMesh` checks. The first cell at the riser is
0.0032 D thick, which gave `y+` of about 1 (maximum 1.3, mean 0.8) in the
start-up flow of an earlier, longer version of the case with the same
cross-section mesh.

The time-step is fixed at 1/64 (0.015625), which gives 320 time-steps in 5
time units. The aim is to keep the Courant number that the solver prints
below 5: in the runs so far, which used an adjustable time-step, this
time-step would have given at most 4.

The coupling tolerance is set by three entries in `constant/fsiProperties`.
`requireAllResidualMeasures yes;` makes both coupling residuals count, not
the smaller of the two, and `outerCorrAbsoluteTolerance` also accepts a
time-step once the largest distance between the fluid and solid interface
points is below 1e-6 D. The fluid force on the riser depends on its
acceleration, so the error in the force grows with this distance divided by
the square of the time-step.

---

## Requirements

- OpenFOAM v2606 or v2412: the case has been run with both.
- solids4foam built from the `development` branch. The build must include the
  prestress feature: the solver log then prints a line starting `Prestress:`.
  An older build ignores `prestress yes;` without warning and runs the riser
  with no tension.
- PETSc, for the solid solver. `Allrun` exits without a message if PETSc is
  not found.
- `python3`, standard library only, for `projectRingPoints.py`.
- gnuplot with its `pngcairo` terminal, for the optional
  `plotRiserResponse.gnuplot`. Checked with gnuplot 6.0.
- ParaView, for the optional `plotRiserVortices.py`, which runs with its
  `pvbatch`. Checked with ParaView 5.13.

---

## Running the Case

```bash
./Allclean
./Allrun parallel
```

Run `./Allclean` first: `Allrun` skips every step whose `log.*` file already
exists, including the solver.

`./Allrun parallel` uses 32 processors. The number is set in three files that
must agree: `system/decomposeParDict`, `system/fluid/decomposeParDict` and
`system/solid/decomposeParDict`. `./Allrun` without an argument runs in serial.

`Allrun` builds the fluid mesh in four steps: `blockMesh` makes a slab one
cell thick, `refineMesh` refines it in the O-grid ring around the riser and in
the near wake (`setSet.batch`), `projectRingPoints.py` moves the points that
`refineMesh` added to the ring from the chords onto the circles, and
`extrudeMesh` extrudes the slab along the riser.

Until `couplingStartTime` (100, in `constant/fsiProperties`) only the fluid is
solved, with the riser rigid. The coupling then switches on with the full
fluid load on the riser.

The fields are written in binary every 5 time units, which gives 60 time
directories in a run to `endTime`. A time directory of the coupled part takes
about 0.4 GB on 8 processors, so a full run takes roughly 20 GB, and about
twice that once `reconstructPar` has run at the end of `./Allrun parallel`.
`projectRingPoints.py` reads the points in binary or in ascii.

The `riserAxis` function object in `system/controlDict`
(`solidPointDisplacementAlongLine`) writes the displacement of the 101 mesh
points on the axis of the riser every 8 time-steps (0.125 time units) to
`postProcessing/<startTime>/solidPointDisplacementAlongLine_riserAxis.dat`,
about 8 MB in a run to `endTime`. From this file

```bash
gnuplot -c plotRiserResponse.gnuplot [start [end [span]]]
```

writes three figures, after Figs. 7.24 to 7.26 of Jaiman and Joshi (2021):
the power spectrum and the root mean square of the in-line and cross-flow
displacement along the riser (`riserSpectrumRms.png`), the response envelope
(`riserEnvelope.png`), and the displacement against time and position along
the riser (`riserSpaceTime.png`). `Allrun` runs it at the end if gnuplot is
installed. It uses the samples from `start` (130) to `end` (`-` or none: the
last sample), and the last `span` (30) time units of them in
`riserSpaceTime.png`. It reads the files of a continued run too: the samples
of a later `postProcessing/<startTime>` replace those of an earlier one from
its first time on.

From the fields at one written time,

```bash
pvbatch plotRiserVortices.py --time 300
```

writes two figures, after Fig. 7.27 of Jaiman and Joshi (2021): the
Z-vorticity on six cross-sections of the wake, where its size is above 0.5,
with the deformed riser coloured by the size of its displacement
(`riserVortexSections.png`), and the iso-surfaces of the Q-criterion at
Q = 0.1, coloured by the Z-vorticity (`riserQCriterion.png`). It reads the
reconstructed fields, or the decomposed ones if there are none, and without
`--time` it uses the last written time. `--sections`, `--omega` and `--q`
change the cross-sections and the two thresholds.

To continue a stopped run from the last written time, set
`startFrom latestTime;` in `system/controlDict` and start the solver again.
`restart yes;` in `constant/solid/solidProperties` makes the solid write the
fields that this needs. Checked for a run stopped after eight time-steps and
continued for three more: the fluid force on the riser continues smoothly.
`Allrun` does not start the solver while `log.solids4Foam` exists.

---

## Settings That Must Stay Consistent

- `nLayers` in `system/fluid/extrudeMeshDict` and `nZ` in
  `system/solid/blockMeshDict` must be equal.
- `nCirc` in the solid `blockMeshDict` (24) must be twice `nCirc` in the fluid
  `blockMeshDict` (12).
- The last two arguments of `projectRingPoints.py` in `Allrun` are the fluid
  `nCirc` (12) and the radius of the O-grid ring (1.5).
- The stretches in `0/solid/Fpre` must be recalculated if `E`, `nu` or the
  tension change: see the comment in that file.

---

## Status

Checked with the meshes as they are (50 D, 100 layers), with `Gauss linear`
and IQN-ILS:

- the meshes pass `checkMesh`, and the interface points of the fluid and
  solid meshes coincide;
- the fluid alone, on 8 processors and with an adjustable time-step, to
  `t = 90.9`. Vortex shedding starts at about `t = 20`, with a frequency of
  about 0.215. For `t > 70` the mean drag coefficient is about 1.35 and the
  lift coefficient is within about 0.3 of zero; its amplitude was still
  decreasing slowly when the run was stopped;
- with the coupling switched on at `t = 0.5` and a time-step of 0.1, on 4
  processors: the solver reads the prestress, and six coupled time-steps
  converge to the tolerance of 1e-5 in 10 to 15 coupling iterations each.

A full run on 32 processors with OpenFOAM v2412, with an adjustable
time-step (`maxCo 3`) and without `requireAllResidualMeasures` and
`outerCorrAbsoluteTolerance`, failed at `t = 118.4`:

- the first 25 coupled time-steps converged, in up to 67 coupling
  iterations;
- after that, almost every time-step was accepted after one to three
  coupling iterations, because the smaller of the two coupling residuals is
  the one relative to the total deflection of the riser;
- the lift force then changed by about 4 to 5 (0.2 in the lift coefficient)
  from one time-step to the next, and the time-step fell from 0.024 to
  0.006;
- at `t = 118.4` the coupling iterations diverged within one time-step and
  the solid solver stopped with a PETSc error.

A fluid-only time-step took about 1.3 s and a coupling iteration about 2.6 s.

The fixed time-step and the two coupling tolerance entries were set after
this run. Checked with them, on 8 processors with OpenFOAM v2606, from the
fluid-only solution at `t = 90.9` and with the coupling switched on at
`t = 91`:

- 13 coupled time-steps are each accepted by `outerCorrAbsoluteTolerance`
  after two to five coupling iterations;
- the fluid force on the riser changes smoothly from one time-step to the
  next.

A second full run on 32 processors with OpenFOAM v2412, with these settings,
failed at `t = 108.1`:

- 516 coupled time-steps were each accepted by `outerCorrAbsoluteTolerance`,
  after 2.7 coupling iterations on average, and the fluid force on the riser
  changed smoothly from one time-step to the next;
- in the next time-step the largest distance between the fluid and solid
  interface points stayed between 1.4e-6 and 3.3e-6 D for 100 coupling
  iterations. From the 14th iteration on nothing changed: the interface was
  not moved, and the solid solver made no iterations, because its residual
  was already below `snes_atol` (then 1e-3);
- before that, more than half of the solid solutions had stopped on
  `snes_stol` (then 1e-6) with a residual above `snes_atol`.

A fluid-only time-step took about 0.9 s and a coupled time-step about 3.6 s.

`snes_stol` and `snes_atol` in `system/solid/fvSolution` were tightened to
1e-9 and 1e-5 after this run.

A third run, continued from `t = 95` with these tolerances, failed at
`t = 125.7`:

- 1,641 coupled time-steps were accepted, after 2.7 coupling iterations on
  average, with four to seven iterations of the solid solver in each;
- two time-steps still needed 37 and 65 coupling iterations, with the
  interface distance just above the tolerance for most of them, so the
  solid solver tolerances were at most part of that problem;
- in the last time-step the coupling iterations diverged, first at a few
  interface points only;
- at `t = 125` the fluid mesh had 143 faces with a non-orthogonality above
  70 degrees (maximum 87), all between the first two cell layers at the
  riser wall, in the first layer of cells along the riser at each end. The
  maximum deflection of the riser was 0.64 D.

The cause was the `slip` condition for the mesh motion on the `top` and
`bottom` patches: on these planes the riser points are fixed, but the points
next to them moved by 65 % of the height of the first cell. The condition is
now `fixedValue`. Checked by moving the mesh in one step to the riser shape
at `t = 125`, and to that shape scaled:

| Top and bottom | Deflection | Maximum non-orthogonality | Faces above 70 |
| --- | --- | --- | --- |
| mesh not moved | 0 | 53.6 | 0 |
| `slip` | 0.64 D | 87.3 | 145 |
| `fixedValue` | 0.64 D | 66.5 | 0 |
| `fixedValue` | 0.96 D | 75.8 | 23 |
| `fixedValue` | 1.28 D | 80.7 | 67 |

A fourth run, from `t = 100` with `fixedValue`, failed at `t = 167.1`:

- 4,292 coupled time-steps were accepted, after 2.9 coupling iterations on
  average. A coupled time-step took about 5.4 s;
- the deflection did not grow: at `z/L = 0.55` it stayed between 0.55 and
  0.76 D from `t = 110` on, with a cross-flow period of about 5.4;
- in the last two time-steps the pressure correctors of the fluid solver
  stopped converging, and the Courant number then rose from 3.8 to 1000 in
  four coupling iterations;
- at `t = 165` the fluid mesh had 96 faces with a non-orthogonality above 70
  degrees (maximum 84.1), in the first five cell layers at the riser wall,
  scattered along the riser. Moving the undeformed mesh in one step to the
  same riser shape gives a maximum of 66.0 degrees and no such faces.

The cause was the solution of the mesh motion equation, with
`velocityLaplacian` and `quadratic inverseDistance` as it was then:

- with OpenFOAM v2412 and earlier, `inverseDistance` gives an unbounded
  diffusivity on the faces of the riser. The residual that the linear solver
  checks is then about 1e-18 after one iteration, whatever the error in the
  rest of the mesh, so all 12,600 mesh motion solutions of this run stopped
  after one multigrid cycle;
- at `t = 165` the mesh velocity that the run wrote is about 500 times the
  converged solution for the same riser motion;
- `velocityLaplacian` adds up the mesh velocities, so these errors stayed in
  the mesh;
- OpenFOAM v2606 is not affected: the same solver makes three to six
  iterations there.

The mesh motion now uses `displacementLaplacian`, which finds the mesh from
the displacement of the riser, and `quadratic inverseFaceDistance`, with a
solver tolerance of 1e-9. Checked:

- moving the mesh alone to the riser shape at `t = 165`, with OpenFOAM v2412
  and v2606: both make four iterations for the first tolerance of 1e-6 and
  give the same mesh (maximum non-orthogonality 66.0 degrees, and 64.2 after
  two more solutions for the same shape);
- coupled, with OpenFOAM v2606 on 8 processors: six coupled time-steps are
  accepted after two or three coupling iterations, with 6 to 17 iterations
  of the mesh motion solver, and a run continued from a written time gives
  the fluid force within 1 % of the run that was not stopped;
- `./Allrun parallel` from a clean case with OpenFOAM v2606 on 8 processors,
  shortened to six time-steps with the coupling on from the third: it runs
  to the end;
- the same with OpenFOAM v2412, shortened to six time-steps with the
  coupling on from the second: the five coupled time-steps are accepted
  after three to five coupling iterations, with 3 to 17 iterations of the
  mesh motion solver, and the `riserAxis` output at `z = -22.5` equals that
  of `pointDisp`;
- a coupled time-step takes about 12 % longer than with `velocityLaplacian`
  when both converge.

Not checked:

- a coupled run with these mesh motion settings beyond six coupled
  time-steps;
- whether `velocityLaplacian` keeps the mesh when its solutions converge;
- the value of `outerCorrAbsoluteTolerance`, which is an estimate.

Known problems:

- The fluid mesh degrades at the ends of the riser as the deflection grows
  (see the table above): the cells along the riser (0.5 D) are coarse for
  the bending of the riser next to its fixed ends, compared with the first
  cell at the wall (0.0032 D). A deflection well above 1 D needs thinner
  cell layers along the riser near its ends, or a thicker first cell.
- With `leastSquares` as the fluid `gradSchemes`, the coupled solution of an
  earlier version of the case, with a riser 481.5 diameters long, diverged
  in the first coupled time-step. It started in the cells next to the riser
  near its fixed ends, where the motion of the riser varies along its
  length. `Gauss linear` is used instead; `leastSquares` has not been tried
  again with this riser.
- The settings that made the solid solver converge are `snes_atol` and
  `ksp_rtol` in `system/solid/fvSolution`. The second failed run suggests
  that the coupling iterations stall when `snes_stol` and `snes_atol` are
  loose compared with the coupling tolerance; this has not been confirmed
  with a run.

---

## References

- Jaiman, R. K. and Joshi, V. (2021). Computational Mechanics of
  Fluid-Structure Interaction. Springer.
