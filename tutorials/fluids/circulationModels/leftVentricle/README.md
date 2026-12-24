# Left ventricle coupled to a closed-loop circulation: `leftVentricle`

---

Prepared by David Kelly

---

## Tutorial Aims

- Couple a 3D left ventricle with a moving wall to a closed-loop
  lumped-parameter (0D) circulation, through its mitral and aortic valve
  planes.
- Demonstrate the `movingVentricle` mesh motion solver, which moves the wall
  so that the cavity volume follows a prescribed curve.
- Show the valve law at a coupled patch (`coupledDomain`), and check that
  volume is conserved between the 3D and 0D models.
- Use second-order convection, with the valve planes stabilised against
  backflow by a total-pressure condition, and compare it with first-order
  upwind convection.

---

## Quick Start

`./Allrun` runs a coarse case that shows one filling and one ejection in about
12 minutes. The medium mesh gives the reference results below; it and the fine
mesh are meant for a workstation or a cluster.

| Command | Mesh | Cells | `deltaT` (s) | Cycles | Ranks | Run time |
| --- | --- | --- | --- | --- | --- | --- |
| `./Allrun` | coarse | 10,431 | 2e-4 | 1 | 4 | 12 min, 4 cores |
| `./Allrun medium` | M3 | 86,048 | 1e-4 | 3 | 8 | 10 h, 32 cores |
| `./Allrun fine` | M5 | 192,223 | 1e-4 | 3 | 8 | not run |

`./Allrun fine` is provided as a set-up only: mesh M5 has been run with
first-order upwind convection, in the mesh study below, but not with the default
second-order convection, so its run time and stability there are unknown.

Run `./Allclean` before changing from one to another. See
[Running the Case](#running-the-case) for the other options.

---

## Case Overview

### Geometry and mesh

![Left ventricle mesh: the surface with the mitral (orange) and aortic (blue) valve planes (left), and a cut through the volume mesh (right)](images/mesh.png)

The domain is a left ventricle cavity of about 78 mL with two open valve
planes, `INLET` (mitral) and `OUTLET` (aortic), and a wall `WALL`. The surface
is `constant/geometry/leftVentricle.fms`, and `cartesianMesh` (cfMesh) makes
a hexahedral-dominant mesh with boundary layers growing by 1.08
(`system/meshDict`):

| Mesh | `maxCellSize` (m) | First layer (m) | Layers | Cells | Set by |
| --- | --- | --- | --- | --- | --- |
| coarse | 2.8e-3 | 5.0e-4 | 4 | 10,431 | `./Allrun` |
| M1 | 1.96e-3 | 2.94e-4 | 7 | 39,433 | by hand |
| M2 | 1.656502e-3 | 2.484753e-4 | 7 | 57,872 | by hand |
| M3 | 1.4e-3 | 2.1e-4 | 7 | 86,048 | `./Allrun medium` |
| M4 | 1.183216e-3 | 1.774824e-4 | 7 | 128,585 | by hand |
| M5 | 1.0e-3 | 1.5e-4 | 7 | 192,223 | `./Allrun fine` |

M1 to M5 are the meshes of the mesh study below; the coarse mesh is not part
of it.

### Wall motion

The wall moves so that the cavity volume follows a prescribed curve, after
the volume-driven approach of Lazpita et al. (2024). `constant/timeVsFlow`
gives the wall flux (m3/s against s, five cycles of 1 s); the target volume
of a step is the volume of the undeformed mesh plus the integral of a cubic
spline through these samples (`smoothFlow`). Each wall point moves along its
initial normal by `a max(0, y/ymin)`, where `y` is its initial height and
`ymin` that of the apex, so the apex moves most and the wall above `y = 0`,
around the valve planes, not at all; a Newton loop sets the factor `a` to meet
the target volume to a relative tolerance of 1e-12. The interior points
follow by a Laplacian of the displacement (`movingVentricle` in
`constant/dynamicMeshDict`). The cavity volume varies by 78.2 mL over a
cycle.

The blood is Newtonian, with a kinematic viscosity of 3e-6 m2/s and a density
of 1060 kg/m3, and the flow is laminar.

### Circulation

The valve planes are coupled to the closed-loop circulation of Healy (2024),
after Korakianitis and Shi (2006), in `constant/circulationProperties`:

```text
LV -> SAS -> SAT -> SAR -> SCP -> SVN -> RA -> TV -> RV -> PV
   -> PAS -> PAT -> PAR -> PCP -> PVN -> LA -> LV
```

`LV` is a `coupledDomain`: the 3D ventricle takes the place of the lumped
one, so it has no elastance and no volume state of its own. The right atrium,
right ventricle and left atrium are `elastanceChamber` components, the
tricuspid and pulmonary valves are smooth `orificeValve` components, and the
vessels are `CRL` and `CR` segments and resistors. Every value is the SI
value of the published mmHg/mL parameter.

### Valves at the coupled patches

The mitral and aortic valves sit between the patches and the lumped nodes
(the left atrium `LA` and the aortic sinus `SAS`), as the inverse valve law
of each port. The CFD gives the flow `Q` through a patch, and the circuit
returns the pressure on the ventricular side of the valve:

```text
aortic (OUTLET)   Pav = P_SAS + dP(Qav)
mitral (INLET)    Pmv = P_LA  - dP(Qmv)

dP(Q) =  (Q/CQ)^2                                  Q >= 0
dP(Q) = -x dPmax/(x + dPmax),  x = (Q/(fr CQ))^2    Q <  0
```

A shut valve leaks through an orifice `fr = reverseFraction = 0.005` times
the forward one, and the adverse pressure it is asked to hold is bounded by
`dPmax = reverseDPmax = 2e4 Pa` (150 mmHg). The valve planes use
`circulationPressure` for the pressure and `pressureInletOutletDdtCorrVelocity`
for the velocity, a `pressureInletOutletVelocity` that keeps the `ddtCorr`
flux correction on the patch.

### Backflow at the valve planes

While a valve is shut or its jet decelerates, fluid flows into the ventricle
through part of a valve plane and out through the rest. Upwind convection
damps this, but with second-order convection and a uniform pressure on the
plane the in-and-out circulation grows, up to face velocities of about
10 m/s, until the coupling diverges: at t = 0.38 s on mesh M3, and earlier on
finer meshes. `inflowTotalPressure yes;` on both `circulationPressure`
patches (`0/p`) prevents this. The circuit's pressure `P` becomes the
area-weighted mean over the plane, and each face gets

```text
p = P/rho + c - mean(c),   c = -0.5 min(u_n, 0)^2
u_n = phi/|Sf|   (the face-normal velocity, positive leaving)
```

so that the total pressure `p + 0.5 u_n^2`, not the static pressure, is
uniform over the faces where fluid enters, as at the exit of a reservoir.
This is the normal part of the backflow stabilisation of Esmaily Moghadam et
al. (2011), applied through the pressure. Outflow faces are unaffected, and
the circuit still receives the flow `Q` and returns one pressure per plane.
The condition only removes energy at the plane, never adds it, but it does not
conserve the power exchanged with the circuit: for a given mean pressure, the
fluid delivers slightly more power through the plane than `P Q`.

### Solver settings

- One cardiac cycle from rest with `deltaT 2e-4`; `medium` and `fine` run
  three cycles with `deltaT 1e-4`. The period `Tcycle` is 1 s.
- Implicit coupling of order 4 (`coupling` in
  `constant/circulationProperties`), and the CFD time scheme `BDF 4 1`, the
  BDF scheme of the same order (`system/fvSchemes`).
- The ventricle is solved by `solids4Foam` with the `pimpleFluid` fluid model
  (`constant/physicsProperties`, `constant/fluidProperties`), which follows the
  `pimpleFoam` algorithm and gives the same results as stock `pimpleFoam`.
- The circuit is integrated with `RKDP45` at a relative tolerance of 1e-12.
- PIMPLE iterates to convergence of the velocity (`residualControl` on `U`,
  the `outerTolerance` of `system/fvSolution`: 1e-6, and 1e-8 with `medium`
  and `fine`), with at most 200 outer correctors and no relaxation.
- Convection is second order, `bounded Gauss linearUpwind grad(U)` with a
  limited least-squares gradient (`cellLimited leastSquares 1`), with the
  backflow stabilisation above; the other terms are second order too.

---

## Running the Case

The case needs OpenFOAM.com with cfMesh (`cartesianMesh`), and solids4foam
with the `circulationModels` module: `libs` in `system/controlDict` loads
`libcirculationCoupling` and `libsolids4FoamModels` (the `BDF` scheme), and
`constant/dynamicMeshDict` loads `libcirculationMeshMotion`.

```bash
# the coarse mesh: cartesianMesh, checkMesh, decomposePar, solids4Foam on the
# numberOfSubdomains (4) ranks of system/decomposeParDict, then the
# volume-conservation record and the plots
./Allrun
# the medium mesh (M3) or the fine mesh (M5), three cycles on 8 ranks
./Allrun medium
./Allrun fine
# the medium (or fine) mesh on another number of ranks
NPROCS=32 ./Allrun medium
# the ventricle solved by stock pimpleFoam instead
./Allrun pimpleFoam
# first-order upwind convection, without the backflow stabilisation
./Allrun upwind
# back to a clean case (and to the default set-up)
./Allclean
```

The options combine, e.g. `./Allrun medium pimpleFoam upwind`. They edit the
case files, which keep that set-up until `./Allclean` restores the default:

- `medium` and `fine` set the cell size, first-layer thickness and number of
  layers in `system/meshDict`, `deltaT` and `endTime` in `system/controlDict`,
  `outerTolerance` in `system/fvSolution` and `numberOfSubdomains` in
  `system/decomposeParDict`;
- `upwind` sets `div(phi,U)` in `system/fvSchemes` and `inflowTotalPressure`
  in `0/p`.

Watch a run with `tail -f log.solids4Foam` (or `log.pimpleFoam`).

**Coarse:** 5000 time steps, about 12 min on 4 cores (Apple M1 Ultra). The outer
loop converges at every step, in 4 iterations on average.

**Medium:** 30,000 time steps, about 10 hours on 32 cores (AMD EPYC 7H12), and
about 9 hours with `upwind`. Around peak ejection a few steps per cycle (2, 22
and 97 in the three cycles) reach the limit of 200 outer correctors, with the
velocity residual levelling off at 2-7e-8, just above the 1e-8 tolerance. This
is a convergence floor, not an instability: the waveforms stay smooth, and no
fluid enters through either valve plane there.

**Fine:** also 30,000 time steps, on 2.2 times as many cells as `medium`. It
has been run with `upwind` only, in the mesh study, and not with the default
second-order convection.

Every step is logged in
`postProcessing/circulationCoupling/0/coupling.dat`: the flow and imposed
pressure at each valve plane, then every element's pressure, volume and flow.
`Allrun` then writes `volumeConservation.dat`, the change in the ventricle
volume (the mesh volume the motion solver reaches, `Converged: volume =` in
the log) against the change in the volume stored in the circulation, from the
first step.

If gnuplot is installed, `Allrun` plots the last complete cycle with
`plot.gnuplot`; another cycle is plotted with
`gnuplot -e "cycle=2" plot.gnuplot`. The figures are:

- `interface.png`: what the ventricle and the circulation exchange, the flow
  through each valve plane and the pressure imposed there;
- `volumeConservation.png`: the volume exchanged between the ventricle and the
  circulation over the run.

Variations to try:

- **another coupling**: `scheme explicit;` or `order 1` to `4` in
  `constant/circulationProperties`, with `BDF <order> 1` in
  `system/fvSchemes` (see the stability limits below);
- **another mesh**: `maxCellSize`, `maxFirstLayerThickness` and `nLayers` of
  another mesh from the table, set in `system/meshDict`, with `deltaT 1e-4`;
- **more cycles**: `endTime 3` in `system/controlDict`. The circulation settles
  from its initial pressures over the first cycles.

`./Allrun` without a mesh option keeps these edits, but `./Allclean` puts back
the mesh, `deltaT`, `endTime`, `outerTolerance` and `numberOfSubdomains` of the
default.

---

## Expected Results

### Coarse mesh (the default)

![Coarse mesh: ventricle-circulation interface over the first cycle](images/interfaceCoarse.png)

The coarse case runs the first cycle, from rest. The ventricle fills through
the mitral plane in two waves, rapid filling and atrial contraction, then
ejects through the aortic plane. The coarse and medium meshes compare as
follows; the coarse case was also run for three cycles (`endTime 3`), to compare
the same cycle:

| Quantity | Coarse, cycle 1 (default) | Coarse, cycle 3 | Medium (M3), cycle 3 |
| --- | --- | --- | --- |
| Peak mitral flow (mL/s) | 365 | 368 | 368 |
| Peak aortic flow (mL/s) | 415 | 418 | 419 |
| Stroke volume (mL) | 56.1 | 57.9 | 58.1 |
| Peak pressure, mitral plane (mmHg) | 108.2 | 103.2 | 98.8 |
| Peak pressure, aortic plane (mmHg) | 93.3 | 88.7 | 88.9 |
| Largest volume imbalance (mL) | 1.2e-5 | 1.2e-5 | 7e-7 |

- **Mesh, time step and outer tolerance** (the two cycle 3 columns): the flows,
  the stroke volume and the aortic pressure agree to within 0.4 %, as the
  prescribed wall motion and the circuit largely set them. The peak mitral
  pressure during ejection, which depends on the flow inside the cavity, is
  about 4 mmHg (4 %) too high.
- **Start-up** (the two coarse columns): the first cycle starts from the
  initial pressures of the circuit, so its pressures are about 5 mmHg higher
  and its stroke volume 1.8 mL lower than those of the third.

Use the coarse case to learn the set-up, not for quantitative results.

### Medium mesh (`./Allrun medium`)

![Medium mesh (M3): ventricle-circulation interface over the third cycle](images/interface.png)

On mesh M3, over the third cycle the ventricle fills through the mitral plane
in two waves, rapid filling (peak 368 mL/s) and atrial contraction, then ejects
through the aortic plane (peak 419 mL/s). The stroke volume is 58.1 mL and the
peak pressures are 98.8 mmHg at the mitral plane and 88.9 mmHg at the aortic
plane (100.3 mmHg at the mitral plane with `upwind`; the other values agree to
within 0.2 %). Where the prescribed wall flux is zero (0.3 to 0.5 s of each
cycle) both valves are shut: blood leaks back through both, from the aortic
sinus to the left atrium at about 12 mL/s, and the cavity pressure settles
where the two leaks balance. The circuit parameters are not calibrated to the
prescribed wall motion, so the pressures are not meant to be physiological.

![Medium mesh (M3): volume exchanged between the ventricle and the circulation](images/volumeConservation.png)

The circuit exchanges volume only with the ventricle, through the two valve
planes, so the change in the ventricle volume (the mesh) must be balanced by
the opposite change in the volume the circulation stores (its compliances and
chambers). The two are computed independently and agree to within 7e-7 mL over
three cycles on mesh M3, about 1e-8 of the stroke volume, with either
convection scheme (3.1e-5 mL with the implicit coupling of order 2). Between
short spikes, the difference creeps up by about 3e-8 mL a cycle, 5e-10 of the
stroke volume. It falls at the order of the coupling as the time step is
reduced.

### Fine mesh (`./Allrun fine`)

The fine mesh is M5, the finest of the mesh study. It has not been run with the
default second-order convection, so there are no results to show for
`./Allrun fine`. The M5 results in the spatial convergence below were run with
`upwind`.

---

## Verification and Convergence Study

This study used first-order upwind convection and three cardiac cycles, the
set-up of `./Allrun medium upwind` with the mesh, time step and coupling
varied. On meshes M1 to M5 (39,433 to 192,223 cells), the interface waveforms
of the explicit and implicit couplings of order 2 converge at close to second
order in space (1.96 for the mitral pressure, 2.21 for the aortic pressure,
2.08 for the flows), and M3 is within 0.1 % of the extrapolated stroke volume
and peak aortic flow and pressure, and within 1.04 % of the peak mitral
pressure.

On M3, the observed temporal orders by successive time-step halving (the
root-mean-square difference between the runs at `deltaT` and `deltaT/2` over
the third cycle) are:

| Coupling | `deltaT` (1e-4 s) | Pmv | Pav | Qmv | Qav |
| --- | --- | --- | --- | --- | --- |
| explicit, order 2 | 0.75, 1.0, 1.25, 1.5 | 2.00 | 2.02 | 2.00 | 2.02 |
| implicit, order 2 | 0.75, 1.0, 1.25, 1.5 | 1.92 | 1.96 | 1.89 | 1.88 |
| explicit, order 3 | 0.75, 1.0, 1.25, 1.5 | 2.90 | 2.90 | 2.75 | 2.69 |
| implicit, order 3 | 2.0, 2.5, 3.0, 3.5 | 2.74 | 2.78 | 2.73 | 2.76 |
| implicit, order 4 | 2.0, 2.5, 3.0, 3.5 | 3.57 | 3.59 | 3.54 | 3.50 |

The differences reach a floor of about 0.1 Pa in pressure and 1e-10 m3/s in
flow, set by the PIMPLE tolerance and the decomposition; the third- and
fourth-order implicit couplings reach it below `deltaT = 1.5e-4`, and the
explicit coupling of order 4 is stable only where it is already near the
floor, so its order cannot be measured.

The largest time steps at which each coupling is usable are:

| Order | 1 | 2 | 3 | 4 |
| --- | --- | --- | --- | --- |
| explicit (s) | 3.5e-4 | 2.5e-4 | 1.75e-4 | 1.25e-4 |
| implicit (s) | 2e-4 | 3e-4 | 3.5e-4 | 4e-4 |

Beyond them the explicit couplings develop a step-to-step pressure
oscillation, and the implicit couplings stall at the end of rapid filling
(t = 0.30 to 0.35 s), the outer loop no longer converging. BDF 3 and 4 are
not A-stable, and a warning is printed.

With second-order convection and the backflow stabilisation
(`./Allrun medium`), the implicit coupling of order 4 on M3 at `deltaT 1e-4`
differs from the `upwind` run over the third cycle by 0.04 % (flows), 0.22 %
(aortic pressure) and 0.39 % (mitral pressure) RMS of their ranges. The
largest difference is in the mitral pressure during ejection, up to 1.5 mmHg
lower with second order, behind the shut mitral valve; the stroke volume
differs by 0.05 %. The stabilisation alone, with upwind convection, changes
the waveforms by at most 0.44 % of their ranges.

---

## References

- Esmaily Moghadam, M., Bazilevs, Y., Hsia, T.-Y., Vignon-Clementel, I. E. and
  Marsden, A. L. (2011). A comparison of outlet boundary treatments for
  prevention of backflow divergence with relevance to blood flow simulations.
  *Computational Mechanics*, 48(3), 277-291.
  <https://doi.org/10.1007/s00466-011-0599-0>
- Healy, A. (2024). Developing lumped-parameter models for porcine-to-human
  cardiac xenotransplantation. ME thesis, School of Mechanical and Materials
  Engineering, University College Dublin.
- Korakianitis, T. and Shi, Y. (2006). A concentrated parameter model for the
  human cardiovascular system including heart valve dynamics and
  atrioventricular interaction. *Medical Engineering & Physics*, 28(7),
  613-628. <https://doi.org/10.1016/j.medengphy.2005.10.004>
- Lazpita, E., Mares, A., Quintero, P., Garicano-Mena, J. and Le Clainche, S.
  (2024). Modeling heart flow dynamics using numerical simulations to identify
  the vortex ring: A practical guide. *Results in Engineering*, 24, 103644.
  <https://doi.org/10.1016/j.rineng.2024.103644>
