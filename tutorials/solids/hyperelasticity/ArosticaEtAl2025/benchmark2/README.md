---
sort: 12
---

# Cardiac elastodynamics benchmark, idealised biventricle: `ArosticaEtAl2025/benchmark2`

---

Prepared by Chanikya Valeti and Philip Cardiff (UCD), with Claude Opus 5.5

---

## Tutorial Aims

- Reproduce benchmark 2 (biventricular mechanics) of Aróstica et al. [1].
- Use the same material (`viscousHolzapfelOgden` wrapped by
  `electroMechanicalLaw`) and `solidSpringDashpot` condition as
  `benchmark1`, with two cavity pressures.

## Case Overview

**Geometry and mesh** (Section 4.2, Table 6). The idealised biventricle is the
tetrahedral mesh distributed with the benchmark (cardiac-benchmark-toolkit
[2], `data/biv_mesh_and_fibers_{coarse,fine}_p1`), converted once to OpenFOAM
format. `Allrun` downloads the converted meshes and fibres from the
solids4foam website (`ArosticaEtAl2025-v1.zip`, checked against its SHA-256
sum) into `../data/`, shared with `benchmark1` and kept by `Allclean`, with
`curl` or `wget`, and `unzip`. Without internet access, place
`ArosticaEtAl2025-v1.zip` in `../data/` first. The
archive also holds the converter, `convertBiVMesh.py`, and the provenance of
the toolkit's files. Patches: `base`, `endo_rv`, `endo_lv` and `epi`.

| Mesh | Tetrahedra | Nodes |
| --- | --- | --- |
| `coarse` (default) | 45 304 | 11 444 |
| `fine` | 121 133 | 27 807 |

**Fibres** (Section 4.3). The BT-LDRB fibres (∓60°) of the benchmark, computed
by the participants with life^x and distributed as nodal (P1) vectors. The
converter averages them to cell and face centres and re-orthonormalises
(f0, then s0 by Gram–Schmidt, n0 = f0 × s0), as a P1 interpolation at the
centroid does. On the coarse mesh a tetrahedron can span much of the wall,
across which the fibres rotate by 120°, so the cell vectors of neighbouring
cells occasionally point more than 90° apart (`s0` on 386 of 83 011 internal
faces); the signed average is kept, since it is what the participants' P1
interpolation sees. The toolkit's `sheet` vector is
used as s0, as in the reference implementation.

**Material.** As in benchmark 1 (Tables 1–2), with the active stress of
Table 8 (σ0 = 1.5·10⁵ Pa, t_sys = 0.163 s, t_dias = 0.5 s; τ_max ≈ 120.1 kPa).

**Pressures** (Table 9): p_lv(t) on `endo_lv` (max 16 490 Pa) and p_rv(t) on
`endo_rv` (max 4 163 Pa), both follower pressures, tabulated by `Allrun` in
`constant/pressureLV` and `constant/pressureRV` by the
`makeArosticaTimeSeries` utility, as in `benchmark1`
(`-pressure bivLV|bivRV`).

**Boundary conditions** (Table 7): `base` spring-dashpot α = 10⁶ Pa/m,
β = 5·10³ Pa s/m; `epi` normal spring-dashpot α = 10⁸ Pa/m, β = 5·10³ Pa s/m.

**Output**: displacement at p0 = (0.025, 0.03, 0), p1 = (0, 0.03, 0) and
p2 = (0.025, 0, 0.072) m. The `solidPointDisplacement` function objects
evaluate it at the point itself (`extrapolate yes`), from the nearest cell
centre with the displacement gradient. No mesh node lies there: the nearest one
is up to 1.3 mm away on the coarse mesh and 1.1 mm on the fine one.

**Formulation and solver.** The default is the mixed displacement-pressure
formulation. Both formulations use PETSc SNES and BDF2 with Δt = 1 ms over
t ∈ [0, 1] s. The mixed formulation uses matrix-free FGMRES,
Eisenstat–Walker forcing and a lower Schur split. BoomerAMG preconditions the
displacement block and Jacobi preconditions the diagonal-based pressure
Schur approximation (`selfp`). The momentum Jacobian uses a stabilisation
scale of 25, independently of the residual scale of 100.

## Expected Results

The participants' solutions in [1] spread over 1-6 mm, depending on the
component, over the beat. At t = 0.5 s (end of contraction), their median
displacements are about 8 mm (p0 x), 13 mm (p1 x) and 15 mm (p2 x).
If `gnuplot` is available, `Allrun` plots the displacements of p0, p1 and p2
against all the participants' solutions in `verification/<mesh>.pdf`.

At t = 0.5 s, the default (pressure) formulation gives the following
displacements in mm, with the range of the participants' solutions on the same
mesh in brackets:

| Component | Coarse mesh | Fine mesh |
| --- | --- | --- |
| p0 x | 9.1 (7.2 to 8.9) | 8.7 (7.3 to 8.5) |
| p0 y | -4.2 (-4.3 to -3.9) | -4.2 (-4.3 to -4.0) |
| p0 z | 1.9 (0.3 to 2.1) | 1.6 (0.8 to 1.7) |
| p1 x | 13.7 (10.6 to 13.3) | 13.3 (11.4 to 13.0) |
| p1 y | -1.4 (-1.2 to -0.7) | -1.2 (-1.2 to -0.8) |
| p1 z | 3.0 (1.8 to 4.0) | 3.6 (2.9 to 4.0) |
| p2 x | 14.8 (13.3 to 16.0) | 15.9 (14.8 to 16.9) |
| p2 y | 0.8 (-0.3 to 1.2) | 0.1 (0.0 to 0.7) |
| p2 z | -5.7 (-6.3 to -4.8) | -6.3 (-6.5 to -5.9) |

Three of the nine components are outside the range on the coarse mesh (p0 x,
p1 x and p1 y) and two on the fine mesh (p0 x and p1 x), by at most 0.4 mm.

These values come from runs of the full beat with OpenFOAM v2412 and the
development version of solids4foam between v2.4 and v3.0, at commit `2ac2af911`.
The regression test does not check them: it runs only the first 0.005 s, on the
coarse mesh.

```note
The results depend on the momentum stabilisation (`diffStencilLaplacian`,
`scaleFactor` in `constant/solidProperties.pressure`): with too large a
scale the wall is too stiff at low load, which shows in the filling phase
(t < 0.17 s) and in late relaxation. The displacement formulation, with the
benchmark's κ = 10⁶ Pa in the momentum equation, is stiffer still at the onset
of contraction (volumetric locking), so the pressure formulation is the
default.
```

## Running the Case

```bash
./Allrun                  # coarse mesh, mixed (pressure) formulation
./Allrun coarse displacement
./Allrun fine             # fine mesh, mixed formulation
./Allrun coarse pressure parallel
./Allrun fine pressure parallel
./Allrun coarse displacement parallel
./Allclean
```

A parallel run uses the number of processes given by `numberOfSubdomains` in
`system/decomposeParDict`.

The reference curves in `verification/reference/{coarse,fine}` are the
participants' submitted solutions from the toolkit [2] (MIT licence).

## References

[1] R. Aróstica et al., "A software benchmark for cardiac elastodynamics",
CMAME 435 (2025) 117485. <https://doi.org/10.1016/j.cma.2024.117485>

[2] <https://github.com/Reidmen/cardiac_benchmark_toolkit>
