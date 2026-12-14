---
sort: 3
---

# Turek-Hron fluid-solid interaction benchmark: `TurekHron2006`

---

Prepared by Željko Tuković and Philip Cardiff

---

## Tutorial Aims

- Demonstrates how to simulate the well-known Turek and Hron [1] fluid-solid
  interaction benchmark in its three variants, `FSI1`, `FSI2` and `FSI3`.

---

## Case Overview

An elastic plate behind a rigid cylinder is a well-known benchmark fluid-solid
interaction case proposed by Turek and Hron [1]. The geometry (Figure 1)
consists of a horizontal channel of 0.41 m in height and 2.5 m in length,
containing a rigid cylinder with a radius of 0.05 m; the centre of the cylinder
is positioned 0.2 m away from the bottom and inlet (left) boundaries of the
channel. An elastic plate of 0.35 m in length and 0.02 m in height is attached
to the right-hand side of the rigid cylinder.

Fluid enters the channel from the left-hand side with a parabolic velocity
profile. A constant pressure is imposed at the channel outlet, and a no-slip
boundary condition is applied at the walls. The fluid flow is assumed to be
laminar, and the plate deformation is computed under the plane strain
assumption. Turek and Hron [1] examined three variants of this case, which
differ in the inflow velocity and the plate material (Table 1):

- `FSI1` has a low inflow velocity (`Re = 20`), and the flow and the plate
  settle to a steady state;
- `FSI2` has a heavy, soft plate that flaps periodically with a large
  amplitude (`Re = 100`);
- `FSI3` has the highest inflow velocity (`Re = 200`) and a stiffer plate,
  which oscillates periodically with a smaller amplitude and a higher
  frequency.

`FSI3` is the default variant of the tutorial. For `FSI3`, the inlet velocity
profile is applied without a gradual increase in the mean velocity, so that
the periodic motion is reached quickly. For `FSI1` and `FSI2`, it is ramped
over 2 s with the smooth ramp of the benchmark. In all three variants, the
coupling between the fluid and the solid is activated after 2 s.

The tutorial and verification study both use `StVenantKirchhoffElastic`,
the St. Venant-Kirchhoff constitutive law specified by the benchmark.
For FSI3, the tutorial uses `outerCorrTolerance 1e-5`, as at `1e-6` the
IQN-ILS residual occasionally stalls just above the tolerance during longer
runs; the verification study uses `1e-6`.

The fluid mesh is the level-0 mesh of the Gmsh family of the verification
study (`verification/gmsh/fsi3_gmsh_mesh.py`): 27 610 quadrilateral-dominant
cells, with structured layer collars, five cells across their 4 mm thickness,
around the cylinder and the plate, structured layer strips along the channel
walls, and an unstructured mesh elsewhere whose size grows with the distance
from the cylinder and plate, up to `7 mm` in the wake and `16 mm` elsewhere.
The first cell next to the cylinder, the plate and the channel walls is
`0.3`, `0.3` and `0.4 mm` high, and each long side of the plate is lined by
222 faces, 215 of them uniform. The mesh is stored, gzipped, in
`constant/fluid/polyMesh.orig`, which `Allrun` copies to
`constant/fluid/polyMesh`. It is regenerated, with Gmsh 4.11.1, by

```bash
python3 verification/gmsh/fsi3_gmsh_mesh.py --level 0 --out L0
python3 verification/gmsh/extrude_msh.py L0/mesh2d.msh L0/mesh.msh --dz 0.015
```

followed by `gmshToFoam` and the boundary changes the verification driver
makes (`frontAndBackPlanes` empty, no `physicalType` entries). The solid mesh
is the two-block plate of the verification study, with `(31 + 184) x 12`
uniform cells of about the fluid spacing along the plate, made by `blockMesh`.

![Figure 1: Computational domain with a structural detail for the elas\
tic plate case. All dimensions are in m.](./images/HronTurekFsi3-geometry.pdf)

**Figure 1: Computational domain with a structural detail for the elastic plate
case. All dimensions are in m.**

### Table 1: Problem Physical Parameters

|            Parameter             | FSI1 | FSI2  | FSI3 |   Units    |
| :------------------------------: | :--: | :---: | :--: | :--------: |
|    Fluid density, $$\rho_F$$     | 1000 | 1000  | 1000 | kg/m$$^3$$ |
|    Fluid viscosity, $$\nu_F$$    | 0.001 | 0.001 | 0.001 | m$$^2$$/s  |
| Mean inlet velocity, $$\bar{u}$$ | 0.2  |   1   |  2   |    m/s     |
|    Solid density, $$\rho_S$$     | 1000 | 10000 | 1000 | kg/m$$^3$$ |
|  Solid Young's modulus, $$E_S$$  | 1.4  |  1.4  | 5.6  |    MPa     |
| Solid Poisson's ratio, $$\nu_S$$ | 0.4  |  0.4  | 0.4  |            |
|      Reynolds number, $$Re$$     |  20  |  100  | 200  |            |

---

## Expected Results

The benchmark reports the displacement of the plate tip point A at
`(0.6, 0.2)` and the drag and lift on the cylinder and plate together, per unit
depth. For the periodic variants they are given as `mean ± amplitude
[frequency]`, where the mean and amplitude are calculated from the maximum and
the minimum over the last period. Table 2 gives the Featflow reference values
[4] and results of an earlier verification study of this tutorial on
block-structured fluid meshes, which the tutorial does not contain, so the
results cannot be reproduced with it. The FSI3 results on the Gmsh family are
in the verification README (see [Verification Study](#verification-study)).

**Table 2: Displacement of point A and the force on the cylinder and plate.
The displacements are in mm and the forces in N/m. The periodic values are
given as mean ± amplitude [frequency in Hz]. For FSI3, only the quantities
recorded for that study are shown.**

| Variant | Quantity | solids4foam, earlier block mesh (2x) | Featflow [4] |
| :-----: | :------: | :------------------: | :----------: |
| FSI1 | $$u_x$$ | 0.02248 | 0.02270 |
| FSI1 | $$u_y$$ | 0.7828 | 0.8209 |
| FSI1 | drag | 14.261 | 14.294 |
| FSI1 | lift | 0.7756 | 0.7637 |
| FSI2 | $$u_x$$ | −14.40 ± 12.46 [3.93] | −14.85 ± 12.70 [3.86] |
| FSI2 | $$u_y$$ | 1.25 ± 80.55 [1.96] | 1.30 ± 81.6 [1.93] |
| FSI2 | drag | 216.0 ± 79.2 [3.93] | 215.1 ± 77.7 [3.86] |
| FSI2 | lift | −0.9 ± 256.3 [1.96] | 0.6 ± 237.8 [1.93] |
| FSI3 | $$u_x$$ | −2.79 ± 2.66 | −2.88 ± 2.72 [10.93] |
| FSI3 | $$u_y$$ | ± 34.17 [5.52] | 1.47 ± 34.99 [5.46] |
| FSI3 | drag | 459.3 ± 28.1 | 460.5 ± 27.7 [10.93] |
| FSI3 | lift | ± 174.4 | 2.50 ± 153.9 [5.46] |

On that 2x block mesh, the displacements, drag and frequencies were within
about `2–5%` of the reference, and the lift amplitude, which converges
slowest, was `8%` (FSI2) and `13%` (FSI3) high.

### FSI3

Figure 2 shows the plate deformation at the time instant when the plate tip
point (A) is at its highest position. Video 1 shows the time evolution of the
pressure field in the fluid and the displacement magnitude field in the solid.
Figures 3 and 4 show the plate tip displacement and the total force on the
plate and cylinder, after the periodic solution has been reached, from
Tuković et al. [2].

```note
Figures 3 and 4 were generated with the mesh and time settings used in
Tuković et al. [2], whereas Figure 2 and Video 1 were generated using the
default settings of the tutorial on its earlier block-structured mesh.
```

![Figure 2: Snapshot of the pressure field in the fluid and the equivalent (von Mises) stress field in the solid](./images/HronTurekFsi3-results.png)

**Figure 2: Snapshot of the pressure field in the fluid and the equivalent (von
Mises) stress field in the solid**

{% include youtube.html id="GCwZ3tC-Iig" %}

**Video 1: Time evolution of the pressure field in the fluid and the
displacement magnitude field in the solid.**

![Figure 3: Displacement of the plate tip point A for the elastic plat\
e behind a rigid cylinder case](./images/HronTurekFsi3-displacement.pdf)

**Figure 3: Displacement of the plate tip point A for the elastic plate behind a
rigid cylinder case**

![Figure 4: Force on the plate and the cylinder for the elastic plate behind a
rigid cylinder case](./images/HronTurekFsi3-force.pdf)

**Figure 4: Force on the plate and the cylinder for the elastic plate behind a
rigid cylinder case**

### FSI2

The plate flaps with a tip amplitude of about 80 mm at about 1.9 Hz. The
flapping grows from rest after the coupling starts and saturated after about
7.5 s on the earlier block-structured meshes, on which the variant was set up
to stop at 10.5 s: with the `velocityLaplacian` mesh motion used there, the
fluid mesh distorted slowly while the plate flapped, and IQN-ILS stopped
converging after about 11.4 s on the 2x mesh.

### FSI1

The plate settles to a steady deflection of about 0.8 mm. Figure 5 shows the
tip displacement of a run with `./Allrun fsi1` on the earlier block-structured
tutorial mesh, which was within `0.1%` of its final value from about
`t = 9 s`. Its steady `u_y(A)` of `0.705 mm` was `14%` below the Featflow value
(dashed), and `4.6%` below it on the 2x block mesh (Table 2).

![Figure 5: FSI1 tip displacement history of a tutorial run on the earlier
block-structured mesh](./images/HronTurekFsi1-displacement.png)

**Figure 5: FSI1 tip displacement history of a tutorial run on the earlier
block-structured mesh.**

---

## Running the Case

The tutorial case is located at
`solids4foam/tutorials/fluidSolidInteraction/TurekHron2006`. The case can be
run using the included `Allrun` script, i.e. `> ./Allrun`, which runs the `FSI3`
variant. The `Allrun` script creates the solid mesh with `blockMesh`
(`> blockMesh -region solid`), copies the stored fluid mesh into
`constant/fluid/polyMesh`, and runs the case with the `solids4foam` solver
(`> solids4Foam`). On OpenFOAM.com with PETSc, the default `FSI3` run takes
about 2.2 hours in serial on an Apple M1 Ultra: 8 minutes for the 2 s with
the plate held fixed, and about 1.8 s per coupled time step afterwards.
Optionally, if `gnuplot` is installed, a file `deflection.pdf` will be created
with the displacement history of point A and a file `force.pdf` will be
created with the history of the force on the cylinder and plate.

The case does not run with foam-extend: its results differ from those of
OpenFOAM.com and OpenFOAM.org by more than the regression tolerances, for a
reason not yet known
([#871](https://github.com/solids4foam/solids4foam/issues/871)).

The variant is selected with `fsi1`, `fsi2` or `fsi3` (the default):

```bash
./Allrun                   # FSI3, Dirichlet-Neumann IQN-ILS coupling
./Allrun fsi1              # FSI1
./Allrun fsi2 parallel     # FSI2 in parallel
./Allrun fsi3 robin        # FSI3 with Robin-Neumann coupling
./Allrun rbf               # FSI3 with the RBF fluid mesh motion solver
./Allrun monolithic        # FSI3 with the quasi-monolithic Newton coupling
```

The case is stored as `FSI3`. For `fsi1` and `fsi2`, `Allrun` edits the inlet
velocity and ramp (`0/fluid/U.*`), the plate density and Young's modulus
(`constant/solid/mechanicalProperties`) and the time step, end time and write
interval (`system/controlDict`). It keeps the stored files as `*.stored` and
restores them when it exits, so edits made to these files during the run,
for example to the `controlDict`, are discarded. `FSI1` runs as a
pseudo-transient route to the steady state with `Δt = 0.025 s` to `t = 30 s`.
Its loads are 30 to 40 times smaller than those of `FSI3`, so it also tightens
the fluid solver tolerances to `1e-9` and uses an interface tolerance
`outerCorrTolerance` of `1e-5`. `FSI2` runs with
`Δt = 0.001 s` to `t = 10.5 s` with `outerCorrTolerance 1e-6`. These
settings were chosen on the earlier block-structured meshes. If a run was
interrupted, `Allrun` refuses to start until `Allclean` has restored the
stored files.

By default, the case uses Dirichlet-Neumann coupling accelerated with the
IQN-ILS algorithm. The Robin-Neumann coupling of Tuković et al. [3], where the
fluid interface pressure uses the `elasticWallPressure` Robin condition with an
automatically selected coefficient and the interface iterations are unrelaxed
fixed-point iterations, can be selected with `robin`. Any variant can be run
in parallel by appending `parallel`. The Robin-Neumann variant is included for
comparison rather than for routine use: on `FSI3`, with a thin plate wetted on
both sides, coupled time steps need of the order of 150 fixed-point
iterations against a few IQN-ILS iterations. The plate is wetted on both
faces, so its interface has two very different impedances: about
10 kg/m$$^2$$ when both faces are pushed the same way (translation and
bending), and about 540 kg/m$$^2$$ when the plate is squeezed through its
thickness. A single Robin coefficient cannot match both, and the squeeze modes
contract by at best about 0.96 per iteration (see the `elasticWallPressure`
documentation and the verification README).

`monolithic` selects the quasi-monolithic Newton coupling, stored as the
`*.monolithic` files (`FSI3` only, OpenFOAM.com with PETSc). The fluid and
solid interface faces do not match, so the interface data are transferred
with AMI.

On OpenFOAM.com with PETSc, the fluid mesh moves with a linear elastic
pseudo-solid (`solids4foamSolidModel` with `meshMotionTotalDisplacement`, the
`*.pseudoSolid` files, which `Allrun` selects), whose stiffness is scaled by
the inverse distance from the plate and the cylinder. On OpenFOAM.org, which
does not build that model, and on OpenFOAM.com without
PETSc, `Allrun` uses the finite volume `velocityLaplacian` mesh motion solver
instead. It folds cells of the Gmsh fluid meshes at the full plate amplitude of
`FSI2` and `FSI3`, so on these builds only short runs, such as that of the
regression test, are supported, not the full `FSI2` and `FSI3` runs. With
`rbf`, which can be combined with the other options on OpenFOAM.com, the mesh
moves with the radial basis function `RBFMeshMotionSolver` instead: `Allrun`
copies `constant/fluid/dynamicMeshDict.rbf` to
`constant/fluid/dynamicMeshDict`, and restores it when it exits. The `plate`
patch points follow the solid interface, and the inlet, outlet, cylinder and
channel walls are fixed. The solver settings are described in
`src/RBFMeshMotionSolver/README.md`.

The regression test (`regressionTest.sh`) runs 100 time steps of `FSI3`,
coupled from the start, with the inflow ramped up over the run, instead of
the 2 s with the plate held fixed that the benchmark starts with.

---

## Verification Study

The opt-in [`verification/`](verification/) directory runs the `FSI3` study
of the solids4foam verification paper on the Gmsh fluid mesh family, levels
1 to 3, of which the tutorial mesh is the coarser level 0. It compares the
mean, amplitude and frequency of the point-A displacement and of the drag and
lift on the cylinder and plate between the levels, with the recorded values
and with the Featflow reference values [4].

```bash
cd verification
./Allverify                          # IQN-ILS, levels 1-3 (expensive)
./Allverify --coupling robin         # Robin-Neumann coupling
./Allverify --coupling monolithic    # quasi-monolithic Newton coupling
```

The study is separate from `regressionTest.sh`, and it is not run by the
normal tutorial test suites. It needs Gmsh 4.11.1 and OpenFOAM.com with
PETSc, and is meant for a cluster. See the verification README for the mesh
levels, options, acceptance criteria and recorded results.

---

## References

[1]
[Turek, S., Hron, J. (2006). Proposal for Numerical Benchmarking of Fluid-Structure Interaction between an Elastic Object and Laminar Incompressible Flow. In: Bungartz, HJ., Schäfer, M. (eds) Fluid-Structure Interaction. Lecture Notes in Computational Science and Engineering, vol 53. Springer, Berlin, Heidelberg.](https://doi.org/10.1007/3-540-34596-5_15)

[2]
[Tuković, Ž., Jasak, H., Karač, A., Cardiff, P., Ivanković, A. (2018). OpenFOAM finite volume solver for fluid-solid interaction. Transactions of Famena. 2018, 42(3), pp. 1–31.](https://hrcak.srce.hr/206941)

[3]
[Tuković, Ž., Bukač, M., Cardiff, P., Jasak, H., Ivanković, A. (2019). Added mass partitioned fluid-structure interaction solver based on a Robin boundary condition for pressure. In: OpenFOAM: Selected Papers of the 11th Workshop. Springer, pp. 1–22.](https://doi.org/10.1007/978-3-319-60846-4_1)

[4]
[Featflow FSI benchmark: FSI tests.](https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/fsi_benchmark/fsi_tests/fsi_fsi_tests.html)
