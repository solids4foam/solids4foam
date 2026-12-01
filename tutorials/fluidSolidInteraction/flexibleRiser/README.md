---
sort: 16
---

# Flexible riser in a uniform current: `flexibleRiser`

Prepared by Ivan Batistić

This case is work in progress: the coupling does not yet converge reliably
once the wake has developed (see [Status](#status)).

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
| Maximum Courant number | 5 | `maxCo` in `system/controlDict` |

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

The time-step is adjusted during the run. `maxCo` is 3 rather than 5 because
the solver sets the time-step from a Courant number based on the distance
between the cell centres, which is here about 1.5 times smaller than the
Courant number that it prints.

---

## Requirements

- OpenFOAM v2606: the case has not been tried with any other version.
- solids4foam built from the `development` branch. The build must include the
  prestress feature: the solver log then prints a line starting `Prestress:`.
  An older build ignores `prestress yes;` without warning and runs the riser
  with no tension.
- PETSc, for the solid solver. `Allrun` exits without a message if PETSc is
  not found.
- `python3`, standard library only, for `projectRingPoints.py`.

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

Checked with the case as it is (50 D, 100 layers, `Gauss linear`, IQN-ILS):

- the meshes pass `checkMesh`, and the interface points of the fluid and
  solid meshes coincide;
- the fluid alone, on 8 processors, to `t = 90.9`. Vortex shedding starts at
  about `t = 20`, with a frequency of about 0.215. For `t > 70` the mean drag
  coefficient is about 1.35 and the lift coefficient is within about 0.3 of
  zero; its amplitude was still decreasing slowly when the run was stopped.
  The time-step settles at about 0.025, and a time-step takes about 2 s;
- the Courant number that the solver prints stays below 5, except in 10
  time-steps of the inlet ramp, where it reaches 5.2;
- with the coupling switched on at `t = 0.5` and a time-step of 0.1, on 4
  processors: the solver reads the prestress, and six coupled time-steps
  converge to the tolerance of 1e-5 in 10 to 15 coupling iterations each.

Not checked:

- a run on 32 processors;
- a coupled run beyond the first time-steps.

Known problems:

- With the coupling switched on in the developed wake (`t = 91`, time-step
  about 0.025, 8 processors), the number of coupling iterations grows from
  one time-step to the next: 9, 18, 27, 50 and 61. The sixth time-step had
  not converged after 36 iterations when the test was stopped. The cause has
  not been found. As set, the run is likely to reach `nOuterCorr` (100) soon
  after `couplingStartTime`, and the solver then stops with an error.
- With `leastSquares` as the fluid `gradSchemes`, the coupled solution of an
  earlier version of the case, with a riser 481.5 diameters long, diverged
  in the first coupled time-step. It started in the cells next to the riser
  near its fixed ends, where the motion of the riser varies along its
  length. `Gauss linear` is used instead; `leastSquares` has not been tried
  again with this riser.
- The settings that made the solid solver converge are `snes_atol` and
  `ksp_rtol` in `system/solid/fvSolution`.
- To continue a stopped run, the solver asks for a `restart` entry in
  `constant/solid/solidProperties` and explains the choice in its error
  message.

---

## References

- Jaiman, R. K. and Joshi, V. (2021). Computational Mechanics of
  Fluid-Structure Interaction. Springer.
