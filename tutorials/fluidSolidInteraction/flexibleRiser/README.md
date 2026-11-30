---
sort: 16
---

# Flexible riser in a uniform current: `flexibleRiser`

Prepared by Ivan Batistić

This case is work in progress: it has only been run for its first coupled
time steps (see [Status](#status)).

---

## Tutorial Aims

- Demonstrates a three-dimensional fluid-solid interaction case with a long,
  slender structure under tension: a riser with a length of 481.5 diameters.
- Shows how to apply the tension as a prestress (`prestress yes;` and
  `0/solid/Fpre`) with both ends of the riser fixed.
- Shows how to build fluid and solid meshes that conform at the interface
  when the fluid mesh is refined locally with `refineMesh`.
- Shows how to solve only the fluid at first and switch the coupling on later
  (`couplingStartTime`).

---

## Case Overview

Vortex-induced vibration of a long tensioned riser in a uniform current, from
Section 7.4.3 and Fig. 7.21 of Jaiman and Joshi (2021). The book compares with
test case 1103 of the ExxonMobil data in the MIT vortex-induced vibration data
repository.

Everything is non-dimensional: the riser diameter is `D = 1`, the inlet
velocity is `U = 1` and the fluid density is 1, so time is in units of `D/U`.

| Quantity | Value | Where it is set |
| --- | --- | --- |
| Reynolds number | 4000 | `nu` in `constant/fluid/transportProperties` |
| Riser length | 481.5 D | the fluid and solid mesh dictionaries |
| Mass ratio | 2.23 | `rho` in `constant/solid/mechanicalProperties` |
| Bending stiffness | 2.1158e7 | `E` in `constant/solid/mechanicalProperties` |
| Top tension | 5.10625e4 | `0/solid/Fpre` |
| Time step | 0.1 | `system/controlDict` |

The riser length appears as `zTop` in `system/fluid/blockMeshDict`, as
`thickness` in `system/fluid/extrudeMeshDict` and as `zMin` in
`system/solid/blockMeshDict`.

Differences from the book:

- the riser is a solid cylinder with the same bending stiffness and mass
  ratio, not a pipe;
- both ends are fixed (`fixedDisplacement`), not pinned, and the tension is
  applied as a prestress (`prestress yes;` and `0/solid/Fpre`), so it is not
  held constant as the riser deflects;
- there is no turbulence model;
- Poisson's ratio is not given in the book: 0.3 is assumed.

The fluid and solid meshes conform at the riser, with 96 faces around it and
150 along it, and `directMap` transfers the interface data.

| Mesh | Cells | Maximum aspect ratio |
| --- | --- | --- |
| Fluid | 1,327,200 | 1012 |
| Solid | 144,000 | 236 |

`checkMesh` reports the fluid aspect ratio as a failed check; all other checks
pass. On the riser `y+` is about 1 (maximum 1.3, mean 0.8, from the fluid-only
flow at `t = 5.9`).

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

Until `couplingStartTime` (50, in `constant/fsiProperties`) only the fluid is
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

Checked with the case as it is (150 layers, `Gauss linear`, IQN-ILS), in
parallel on 8 processors, with the coupling switched on at `t = 0.5` instead
of 50:

- the meshes are decomposed and the solver reads the prestress;
- the coupling switches on, and the first three coupled time steps converge
  to the tolerance of 1e-5 in 10, 11 and 11 coupling iterations;
- a fluid-only time step takes about 1.5 s and a coupled time step about
  90 s.

Checked earlier on the 100-layer meshes, in serial:

- the fluid alone runs to `t = 6`;
- the prestressed riser alone, under a uniform lateral load, moves as expected
  in the first time step;
- with the coupling switched on at `t = 6`, the first two coupled time steps
  converge in 13 and 11 coupling iterations.

Not checked:

- a run on 32 processors;
- anything beyond the first coupled time steps, and the switch-on at `t = 50`
  with a developed wake.

Known problems:

- With `leastSquares` as the fluid `gradSchemes`, the coupled solution
  diverges in the first coupled time step, with both 100 and 200 layers. It
  starts in the cells next to the riser near its fixed ends, where the motion
  of the riser varies along its length. `Gauss linear` is used instead.
- The solid solver is slow in serial: about a minute per coupling iteration
  on the 100-layer mesh. The settings that made it converge are `snes_atol`
  and `ksp_rtol` in `system/solid/fvSolution`.
- To continue a stopped run, the solver asks for a `restart` entry in
  `constant/solid/solidProperties` and explains the choice in its error
  message.

---

## References

- Jaiman, R. K. and Joshi, V. (2021). Computational Mechanics of
  Fluid-Structure Interaction. Springer.
