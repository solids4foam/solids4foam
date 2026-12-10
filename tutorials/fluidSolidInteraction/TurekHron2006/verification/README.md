# TurekHron2006 verification study

This directory contains the opt-in verification study of the `TurekHron2006`
tutorial: the Turek-Hron FSI3 benchmark on an unstructured,
quadrilateral-dominant fluid mesh family generated with Gmsh, levels L1 to
L3, as in the solids4foam verification paper. It compares the periodic
response, computed with the partitioned Dirichlet-Neumann IQN-ILS or
Robin-Neumann coupling, or with the quasi-monolithic Newton coupling, between
the levels, with the recorded values and with the published reference values
of Turek and Hron (2006). The study is deliberately separate from
`regressionTest.sh`: the regression test checks that the tutorial remains
numerically stable, whereas the study checks convergence towards the
benchmark. Nothing here is run by `tutorials/Alltest` or
`tutorials/Alltest-regression`.

Source OpenFOAM.com, build solids4foam with PETSc, and run from this
directory. Each run is a complete case under `verification/work/`, so the
tutorial itself and its regression test are not modified. Results are
written to `verification/postProcessing/` as CSV files and
`verification_summary.md`. Each run appends its section to
`verification_summary.md`, so that consecutive runs, such as IQN-ILS then
Robin-Neumann, are kept together; delete it to start afresh. Both
directories are ignored by Git and are retained to make a failed run
diagnosable.

## Running the study

```bash
./Allverify                              # IQN-ILS, levels 1-3
./Allverify --levels 1,2                 # cheaper levels only
./Allverify --levels 1 --coupling robin  # Robin-Neumann coupling
./Allverify --coupling monolithic        # quasi-monolithic Newton coupling
./Allverify --quick                      # to t = 2.05 s, coupling checks
./Allverify --prepare-only               # meshes and cases only
./Allverify --reuse                      # run or continue them
```

The study is expensive (see the cost table below), so `--prepare-only`
generates the meshes and prepares and decomposes the cases, and the same
command with `--reuse` instead runs them, e.g. in a batch job. With `--reuse`,
a completed run is analysed again, and an interrupted one continues from its
latest checkpoint: the fields are written every `0.25 s` in binary with
`purgeWrite 3`, and the residual file of each earlier segment is kept as
`fsiResiduals.dat.upto_<time>`. `--cores N` sets the rank count of the cases
it prepares; by default it is that of the recorded runs.

Requirements:

- Gmsh 4.11.1 (`gmsh` on the `PATH`, or the `GMSH` environment variable).
  The unstructured region is recombined with the Blossom algorithm, so other
  versions may give different meshes. The driver compares the md5 of each
  generated `points` file with that of the recorded mesh: on a mismatch it
  warns, runs the case and reports the recorded-value check as skipped;
- OpenFOAM.com, for `gmshToFoam`, `checkMesh` and the
  `solids4foamSolidModel` mesh motion (v2512 was used), with `python3`,
  `blockMesh` and `solids4Foam`;
- solids4foam with PETSc, for the PETSc SNES solution of
  `meshMotionTotalDisplacement` (`solutionAlgorithm PETScSNES`). The driver
  checks for OpenFOAM.com and for this solution in the `libsolids4FoamModels`
  that `solids4Foam` loads before it generates any mesh;
- `numpy`, for the analysis (`scripts/fsi3_gmsh_analysis.py`).

The meshes are written to `work/gmsh_meshes/L<level>` (50, 100 and 220 MB)
and reused by later runs; delete them to regenerate. Regenerated with Gmsh
4.11.1 on macOS, all three `points` files are byte-identical to those of the
recorded runs.

## Meshes and cases

`gmsh/fsi3_gmsh_mesh.py` writes a Gmsh `.geo` file for level L and meshes it,
`gmsh/extrude_msh.py` extrudes the 2-D mesh one cell (`0.015 m`) in `z`, and
`gmshToFoam` converts it. The mesh has structured layer collars, 4 mm thick,
around the cylinder and the flag, with corner blocks at the flag-cylinder
junction and at each flag-tip corner, and structured layer strips along the
channel walls. Elsewhere the cell size grows linearly with the distance from
the cylinder and flag, up to `3.5 mm` in the wake band (`0.10 < y < 0.30 m`,
`x < 1.5 m`) and `8 mm` elsewhere. From one level to the next the size field
is scaled by `1/√2` and the layer counts by `√2`, except the first cell of the
flag-tip corner blocks, which is capped at about `0.3 mm` on every level, so
the family is not geometrically similar there. The patch names and order are
those of the tutorial. The tutorial mesh is a coarser level 0, made with the
size field scaled by `2` instead of `√2` and the level-1 first-cell heights
on the cylinder, flag and channel walls; it is not part of the study.

| Level | Fluid cells | Non-orth. | Flag faces | Solid cells | Δt (s) | Ranks |
|---:|---:|---:|---:|---:|---:|---:|
| L1 | 96 712 | 28.5° | 430 | (62 + 368) × 24 | 2e-4 | 24 |
| L2 | 194 183 | 38.8° | 608 | (88 + 520) × 34 | 1.41421e-4 | 32 |
| L3 | 387 219 | 44.6° | 860 | (124 + 736) × 48 | 1e-4 | 128 |

The solid is the two-block plate with uniform cells of about the fluid
spacing along the flag. The effective refinement ratio, from the fluid cell
counts, is `r = (387219/96712)^(1/4) = 1.415`, and the time step falls by
`√2` per level, so the study is scaled (combined space and time).

The case is `gmsh/case`; the driver copies it, adds the mesh, and sets the time
step, the solid block divisions and the rank count. It differs from the
tutorial in:

- **Protocol:** impulsive parabolic inflow (mean `2 m/s`), flag rigid until
  `t = 2 s` and coupled afterwards, one constant time step from `t = 0` to
  `6.2 s`, BDF2 in fluid and solid.
- **Fluid:** `div(phi,U) Gauss linearUpwind grad(U)` with an unlimited
  least-squares `grad(U)`, `interpolate(U) skewCorrected linear`, PIMPLE with
  three outer, three pressure and one non-orthogonal corrector, and absolute
  solver tolerances of `1e-9`. The flag pressure is `movingWallPressure` with
  the acceleration term only (`viscousTerm no`).
- **Solid:** St Venant-Kirchhoff, total Lagrangian, PETSc SNES with
  `snes_rtol 1e-9` and `snes_stol 1e-12`.
- **Coupling:** IQN-ILS with `relaxationFactor 0.05` and the predictor,
  `outerCorrTolerance 1e-6`, both residual measures required, at most 50
  iterations, and the secant information of the last five steps reused.

The fluid mesh motion is the tutorial's pseudo-solid motion: the
`solids4foamSolidModel` motion solver with `meshMotionTotalDisplacement`, a
pseudo-elastic equation for the total displacement from the initial mesh, so
the mesh is a function of the current interface position; `diffusionElastic`
(`mu 1`, `K 3`), stiffness scaled by `inverseDistance 2(plate cylinder)`,
solved with PETSc SNES. The study therefore needs OpenFOAM.com with PETSc:
the OpenFOAM Laplacian motion solvers fold cells on these meshes at the full
flag amplitude.

The coupling is enabled from the step that reaches `couplingStartTime`, so
on L1 and L3 the step ending at `t = 2 s` is the first coupled one (on L2,
whose time step does not divide `2 s`, the step after it).

`--coupling robin` keeps everything else and first runs the IQN-ILS case to
`t = 2 s`, written at its last step. The driver then switches the fluid plate
conditions in that state to `elasticWallPressure` (acceleration only, with
the default `secant` coefficient) and `elasticWallVelocity`, and the coupling
to `constant/fsiProperties.robin`: unrelaxed fixed-point iterations with the
same tolerance and all-measure test, the Robin pressure and flux criteria at
`1e-5`, no acceptance of stalled steps above the tolerances
(`robinStallToleranceFactor 1`), and at most 300 iterations. Both
couplings therefore continue from the same state, as in the recorded Robin
run.

## Analysis and acceptance

The quantities are those of the benchmark, evaluated over the last five full
`u_y` periods before `t = 6 s` (`4.92` to `5.83 s` on L3): for each period
the mean, `(max + min)/2`, and the amplitude, `(max - min)/2`, of `u_x`,
`u_y`, drag and lift (cylinder and flag, per unit depth), averaged over the
five periods, and the frequency, the number of periods divided by their
duration. The periods are delimited as above. The window is then slid back
period by period, and the largest change of each quantity over the windows
ending up to three periods earlier is reported as the window sensitivity.
`scripts/fsi3_gmsh_analysis.py` can also be run on its own on any FSI3 case.

- Every run must reach `t = 6.2 s`.
- `fsiResiduals.dat`, over all restart segments, must hold every coupled
  step. No coupled step may reach `nOuterCorr`, and each must be accepted
  with the residual it records (the larger of the two measures) at or below
  `outerCorrTolerance`. A Robin-Neumann step must also meet the Robin
  criteria, with its pressure and flux residuals at or below their
  tolerances.
- Every quantity must be finite.
- On each level with recorded values (IQN-ILS L1 to L3, Robin-Neumann L1) and
  the recorded mesh, every quantity of the table below must agree with the
  recorded value to `0.1%`. Tightening the coupling tolerance to `1e-7`
  changed the L1 quantities by at most `0.002%`, halving the time step by at
  most `0.05%`, and the L1-to-L2 changes are `0.04%` to `1.8%`. A full L1
  rerun with the driver (OpenFOAM v2512, 24 ranks on one Intel Xeon Gold
  6252 node of UCD Sonic, `21.2 h`) agrees with the recorded values to
  `0.052%` at most: see the table below.
- On the finest level, each quantity must be within the tolerance of the
  reference file of the Featflow level-4 value.

With all three levels, the summary also gives the successive changes, the
observed orders and provisional GCIs, computed as in the paper: an order only
where the three values are monotone with a decreasing change, and the GCI with
a safety factor of `1.25` and the observed order. `--quick` checks only that
the cases run and that the coupled steps meet the coupling criteria, and
reports the coupling iterations.

## Recorded results

Recorded with OpenFOAM v2512 and GCC: L1 and L2 on one UCD Sonic node
(Intel Xeon Gold 6542Y), L3 on one MeluXina node. The values are in the
`gmsh` entry of the reference JSON file.

| Quantity | L1 | L2 | L3 | L1-L2 | L2-L3 | Order | GCI |
|---|---:|---:|---:|---:|---:|---:|---:|
| `u_x` mean (mm) | -2.8898 | -2.9411 | -2.9470 | -1.77% | -0.20% | 6.2 | 0.03% |
| `u_x` ampl. (mm) | 2.7370 | 2.7821 | 2.7860 | +1.65% | +0.14% | 7.0 | 0.02% |
| `u_y` ampl. (mm) | 34.982 | 35.239 | 35.327 | +0.74% | +0.25% | 3.1 | 0.16% |
| frequency (Hz) | 5.4714 | 5.4737 | 5.4746 | +0.04% | +0.02% | 3.0 | 0.01% |
| drag mean (N/m) | 460.99 | 461.17 | 461.28 | +0.04% | +0.02% | 1.5 | 0.04% |
| drag ampl. (N/m) | 28.427 | 28.285 | 28.335 | -0.50% | +0.18% | - | - |
| lift ampl. (N/m) | 163.69 | 160.90 | 159.09 | -1.70% | -1.13% | 1.2 | 2.64% |

No observed order is close to the formal order of two, so the sequence is not
shown to be in the asymptotic range, no Richardson value is given, and the
GCIs are provisional indicators. The drag amplitude is not monotone.

| Quantity | L3 | Failer & Richter | Difference | Featflow L4 | Difference |
|---|---:|---:|---:|---:|---:|
| `u_x` mean (mm) | -2.9470 | -2.890 | -1.97% | -2.88 | -2.33% |
| `u_x` amplitude (mm) | 2.7860 | 2.729 | +2.09% | 2.72 | +2.43% |
| `u_y` amplitude (mm) | 35.327 | 35.03 | +0.85% | 34.99 | +0.96% |
| frequency (Hz) | 5.4746 | - | - | 5.46 | +0.27% |
| drag mean (N/m) | 461.28 | 460.5 | +0.17% | 460.5 | +0.17% |
| drag amplitude (N/m) | 28.335 | 27.91 | +1.52% | 27.74 | +2.14% |
| lift amplitude (N/m) | 159.09 | 156.6 | +1.59% | 153.91 | +3.37% |

Failer and Richter (2020) give level 6 with `Δt = 0.001 s`, and the Featflow
table is level 4 with `Δt = 0.00025 s`.

L1 rerun with the driver (IQN-ILS, 24 ranks on an Intel Xeon Gold 6252 node
of UCD Sonic, OpenFOAM v2512, `21.2 h`), against the recorded L1 values:

| Quantity | Rerun | Recorded | Difference |
|---|---:|---:|---:|
| `u_x` mean (mm) | -2.8884 | -2.8898 | +0.050% |
| `u_x` amplitude (mm) | 2.7356 | 2.7370 | -0.050% |
| `u_y` amplitude (mm) | 34.973 | 34.982 | -0.025% |
| frequency (Hz) | 5.4715 | 5.4714 | +0.001% |
| drag mean (N/m) | 460.98 | 460.99 | -0.002% |
| drag amplitude (N/m) | 28.412 | 28.427 | -0.051% |
| lift amplitude (N/m) | 163.63 | 163.69 | -0.039% |

The differences, relative to the magnitude of the recorded values, are a
tenth (drag amplitude) to a fortieth of the L1-to-L2 changes. The rerun took
`5.05` coupling iterations per step on average (at most 20), none at the
limit.

- **Window sensitivity:** sliding the window back by up to three periods
  changes the L3 quantities by at most `0.03%` (`u_y` amplitude `0.022%`,
  lift amplitude `0.014%`), on L1 by at most `0.05%`.
- **Coupling:** on L1 to L3, IQN-ILS took `5.05`, `5.44` and `6.01`
  iterations per coupled step on average, at most 20, 21 and 24; no step
  reached the limit, and `residual1` at acceptance had a median of `6e-7`.
- **Iterative and temporal error (L1):** a coupling tolerance of `1e-7`
  changed every quantity by at most `0.002%` (`6.4` instead of `5.1`
  iterations per step), and `Δt = 1e-4 s` changed the drag amplitude by
  `0.05%` and every other quantity by at most `0.008%`.
- **Robin-Neumann (L1):** every quantity agrees with IQN-ILS to `0.002%`.
  All 21 000 coupled steps met every criterion, with `8.85` iterations per
  step on average (at most 18) against `5.05` (at most 20) for IQN-ILS.

| Run | Ranks | Wall time to `t = 6.2 s` |
|---|---:|---:|
| L1, IQN-ILS, Sonic | 24 | 9.7 h |
| L1, Robin-Neumann, Sonic | 24 | 13.6 h (rigid phase 0.4 h) |
| L2, IQN-ILS, Sonic | 32 | 25.4 h |
| L3, IQN-ILS, MeluXina | 128 | about 190 node-hours |

The rigid phase to `t = 2 s` takes about `0.4 h` of the L1 time. L3 took
about `16 s` per step late in the coupled phase, in five restarted jobs.

## Quasi-monolithic coupling

`--coupling monolithic` runs the study with the quasi-monolithic Newton
coupling of the tutorial (`./Allrun monolithic`), as the FSI3 study of the
solids4foam paper on the quasi-monolithic coupling does. The case takes its
coupling, fluid and solid settings from the tutorial's `*.monolithic` files,
and keeps the mesh, the fluid mesh motion and the run control of the
partitioned study. The fluid and solid interface faces do not match, so the
interface data are transferred with AMI. The plate is held fixed until the
coupling starts at `t = 2 s`, with the time step of the level from `t = 0`.
Instead of the FSI residuals, the coupling check requires a converged Newton
solution of the coupled system in every coupled step, and reports its
iterations.

No values are recorded for this coupling yet. A smoke run of the driver on
L1 (`--quick --end-time 0.004`), with the prepared case edited to couple from
`t = 0` with the inflow ramped up over `0.1 s`, took a mean of `2.05` Newton
iterations per step over its 20 time steps, at most 3. A run that ends before
the coupling starts fails the coupling check.

## Earlier results on the block-structured meshes

The results below were computed on block-structured fluid meshes, refined
uniformly by factors of 2 (1x, 2x, 4x), with FSI1, FSI2 and FSI3 mesh studies
and a coupling study. The tutorial does not contain these meshes or studies,
so the results cannot be reproduced with it; they are given for reference
only. They were recorded with OpenFOAM v2412 on an Apple M1 Ultra,
with the `velocityLaplacian` fluid mesh motion. The 1x fluid mesh had 5 336
cells and the 2x mesh 21 344. On these meshes, neighbour cell-size ratios of
2 to 2.8 through the wake persist under refinement and spoil the observed
orders.

FSI3, IQN-ILS, evaluated over the closing `1 s` of a run to `t = 7 s`:

| Quantity | 1x | 2x | Featflow level 4 | Error at 2x |
|---|---:|---:|---:|---:|
| `u_x` mean (mm) | -2.266 | -2.791 | -2.880 | 3.1% |
| `u_x` amplitude (mm) | 2.198 | 2.662 | 2.720 | 2.1% |
| `u_y` amplitude (mm) | 29.94 | 34.17 | 34.99 | 2.3% |
| `u_y` frequency (Hz) | 5.594 | 5.524 | 5.460 | 1.2% |
| drag mean (N/m) | 457.2 | 459.3 | 460.5 | 0.3% |
| drag amplitude (N/m) | 23.43 | 28.06 | 27.74 | 1.2% |
| lift amplitude (N/m) | 229.2 | 174.4 | 153.9 | 13.3% |

FSI3, Robin-Neumann against IQN-ILS, and IQN-ILS from 1x to 2x, from a
coupling study to `t = 2.05 s`:

| Quantity | Robin vs IQN-ILS, 1x | Robin vs IQN-ILS, 2x | IQN-ILS 1x to 2x |
|---|---:|---:|---:|
| `u_x` | 5.08% | 1.92% | 8.51% |
| `u_y` | 1.72% | 1.22% | 26.5% |
| drag | 0.24% | 0.13% | 1.55% |
| lift | 3.53% | 2.76% | 37.0% |

| Mesh | Coupling | Mean FSI iterations per step | Maximum |
|---|---|---:|---:|
| 1x | IQN-ILS | 9.0 | 11 |
| 1x | Robin-Neumann | 151.5 | 180 |
| 2x | IQN-ILS | 9.0 | 13 |
| 2x | Robin-Neumann | 51.7 | 66 |

The worst converged Robin pressure-change and leakage-flux residuals were
`1.0e-5` and `4.7e-7`.

FSI1 steady values, errors relative to Featflow level 7+0:

| Quantity | 1x | Error | 2x | Error | Observed order | Featflow 7+0 |
|---|---:|---:|---:|---:|---:|---:|
| `u_x(A)` (m) | 2.20672e-5 | 2.81% | 2.24843e-5 | 0.97% | 1.5 | 2.270493e-5 |
| `u_y(A)` (m) | 7.04258e-4 | 14.21% | 7.82820e-4 | 4.64% | 1.6 | 8.208773e-4 |
| drag (N/m) | 14.18027 | 0.80% | 14.26063 | 0.24% | 1.7 | 14.29426 |
| lift (N/m) | 0.803445 | 5.20% | 0.775620 | 1.55% | 1.7 | 0.7637460 |

FSI2, errors relative to Featflow level 4, `Δt = 0.0005 s`:

| Quantity | 1x | Error | 2x | Error | Featflow level 4 |
|---|---:|---:|---:|---:|---:|
| `u_x` mean (mm) | -11.643 | 21.6% | -14.396 | 3.1% | -14.85 |
| `u_x` amplitude (mm) | 10.618 | 16.4% | 12.458 | 1.9% | 12.70 |
| `u_x` frequency (Hz) | 4.130 | 7.0% | 3.929 | 1.8% | 3.86 |
| `u_y` mean (mm) | 1.138 | 12.5% | 1.253 | 3.6% | 1.30 |
| `u_y` amplitude (mm) | 71.51 | 12.4% | 80.55 | 1.3% | 81.6 |
| `u_y` frequency (Hz) | 2.063 | 6.9% | 1.965 | 1.8% | 1.93 |
| drag mean (N/m) | 205.19 | 4.6% | 216.04 | 0.5% | 215.06 |
| drag amplitude (N/m) | 67.45 | 13.1% | 79.24 | 2.0% | 77.65 |
| lift mean (N/m) | 0.90 | - | -0.88 | - | 0.61 |
| lift amplitude (N/m) | 256.70 | 7.9% | 256.32 | 7.8% | 237.8 |

## References

S. Turek and J. Hron, Proposal for numerical benchmarking of fluid-structure
interaction between an elastic object and laminar incompressible flow. In:
H.-J. Bungartz and M. Schäfer (eds), *Fluid-Structure Interaction*, Lecture
Notes in Computational Science and Engineering 53, Springer, 2006, 371-385.
Reference data: <https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/fsi_benchmark.html>.

Ž. Tuković, A. Karač, P. Cardiff, H. Jasak, A. Ivanković, OpenFOAM finite
volume solver for fluid-solid interaction, *Transactions of FAMENA*, 42(3),
1-31, 2018.

Ž. Tuković, M. Bukač, P. Cardiff, H. Jasak, A. Ivanković, Added mass
partitioned fluid-structure interaction solver based on a Robin boundary
condition for pressure. In: *OpenFOAM: Selected Papers of the 11th Workshop*,
Springer, 2019, 1-22.

L. Failer and T. Richter, A parallel Newton multigrid framework for monolithic
fluid-structure interactions, *Journal of Scientific Computing*, 82(2), 28,
2020. <https://doi.org/10.1007/s10915-019-01113-y>

C. Geuzaine and J.-F. Remacle, Gmsh: a 3-D finite element mesh generator with
built-in pre- and post-processing facilities, *International Journal for
Numerical Methods in Engineering*, 79(11), 1309-1331, 2009.
<https://gmsh.info>
