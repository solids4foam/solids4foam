---
sort: 11
---

# Cardiac elastodynamics benchmark, idealised left ventricle: `ArosticaEtAl2025/benchmark1`

---

Prepared by Chanikya Valeti and Philip Cardiff (UCD), with Claude Opus 5.5

---

## Tutorial Aims

- Reproduce benchmark 1 (monoventricular mechanics) of Aróstica et al. [1]:
  steps 0A, 0B, 1 and the blinded step 2 cases A–C.
- Demonstrate the `viscousHolzapfelOgden` law, an orthotropic
  Holzapfel–Ogden myocardium with a fibre-compression switch and a viscous
  term, wrapped by `electroMechanicalLaw` for the time-dependent active
  stress (`activeTensionSeries`).
- Demonstrate the `solidSpringDashpot` boundary condition (pericardium and
  base Robin conditions) and the `ellipsoid` method of the `setFibreField`
  utility.

```note
Like LandEtAl2015/problem3, this case needs solids4foam built with PETSc and
an OpenFOAM.com version; otherwise Allrun exits without running. It downloads
its mesh from the solids4foam website (`curl` or `wget`, and `unzip`), and
plots its results with `gnuplot`, if available.
```

## Case Overview

**Geometry** (eq. 9–11 of [1]). A truncated ellipsoid with its long axis
along x:

```text
x = ( r_long cos μ, r_short sin μ cos θ, r_short sin μ sin θ )
```

with endocardium r_short = 25 mm, r_long = 90 mm, μ ∈ [−π, −acos(5/17)] and
epicardium r_short = 35 mm, r_long = 97 mm, μ ∈ [−π, −acos(5/20)]. The base
joins the two rims with a straight line in the meridian, so Γ_top is a shallow
cone (x = 26.5 mm on the endocardium, 24.25 mm on the epicardium), exactly as
in the reference gmsh script of the benchmark toolkit.

**Mesh.** An all-hexahedral mesh with an O-grid at the apex, downloaded by
`Allrun` from the solids4foam website (`ArosticaEtAl2025-v1.zip`, checked
against its SHA-256 sum) into `../data/`, which is shared with `benchmark2`
and which `Allclean` does not remove. Endo- and epicardium are exact
ellipsoids; nodes through the wall interpolate linearly between them.
Patches: `endo`, `epi`, `base`. The archive holds levels 1 to 3 and the
script that generates them, `makeOGridMesh.py` (Python 3). Level 4 is not
stored: for `MESH_NUMBER=4`, `Allrun` extracts the script and asks for it to be
run once, from this directory, with

```bash
(cd ../data/ArosticaEtAl2025-v1/ArosticaEtAl2025 &&
    python3 makeOGridMesh.py 4 benchmark1/mesh4)
```

The mesh is kept there, with the archive, for later runs.

| `MESH_NUMBER` | square side × ring × wall | cells |
| --- | --- | --- |
| 1 | 8 × 18 × 3 | 1 920 |
| 2 (default) | 16 × 36 × 5 | 12 800 |
| 3 | 32 × 72 × 10 | 102 400 |
| 4 (generated once, see above) | 64 × 144 × 20 | 819 200 |

An O-grid is used rather than a meridian slice revolved about the long axis
(as in LandEtAl2015/problem3), whose fan of wedge cells on the axis
compresses and inverts at the apex during contraction.

**Fibres** (Section 3.2). `setFibreField`, with `method ellipsoid` in
`system/setFibreFieldDict`, solves Δt̄ = 0 with
t̄ = 0 on `endo`, 1 on `epi`, zero gradient on `base`, then builds the
ellipsoidal basis (e_μ, e_θ) with radii interpolated in t̄ and writes

```text
f0 = sin α e_μ + cos α e_θ,  n0 = e_μ × e_θ,  s0 = f0 × n0,
α(t̄) = −60° + 120° t̄.
```

It is a direct port of the reference implementation's `compute_system()`.

**Material** (Section 2.2, Tables 1–2; `constant/mechanicalProperties`):

```text
S = ∂Ψ_aniso/∂E + η Ė + τ(t) f0⊗f0
Ψ_aniso = a/2b (e^{b(Ī1−3)} − 1)
        + Σ_{i=f,s} a_i/2b_i χ(I4i)(e^{b_i(I4i−1)²} − 1)
        + a_fs/2b_fs (e^{b_fs I8fs²} − 1) + κ/4 (J² − 1 − 2 ln J)
```

with χ(x) = 1/(1 + e^{−k(x−1)}), k = 100 (its derivative is included, as in
the reference codes, which differentiate Ψ automatically), κ = 10⁶ Pa,
η = 100 Pa s, ρ = 1000 kg/m³. Ė is the change of E over the time step.

**Active stress and pressure** (eq. 5–8, Tables 3–4). Both are ODEs in time
only, so `Allrun` calls the `makeArosticaTimeSeries` utility
(`applications/utilities`, built by `Allwmake`), which solves them once (an
exact exponential integrator, h = 10 µs) and tabulates them in
`constant/activeStress` and `constant/timeVsPressure`.
The peaks are τ_max = 118 106 Pa and p_max = 16 074 Pa. The paper quotes
118 817 and 16 118 Pa; a tightly toleranced Radau solve gives the values
used here, so the paper's figures carry the error of a loose ODE tolerance.

**Boundary conditions** (eq. 1, Table 1; `0.orig/D`):

| Patch | Condition | Parameters |
| --- | --- | --- |
| `endo` | `solidTraction`, follower pressure | `constant/timeVsPressure` |
| `epi` | `solidSpringDashpot`, normal only | α = 1e8 Pa/m, β = 5e3 Pa s/m |
| `base` | `solidSpringDashpot`, all directions | α = 1e5 Pa/m, β = 5e3 Pa s/m |

**Formulation.** `./Allrun ... pressure` (default) uses the mixed
displacement-pressure formulation (`solvePressure true`): the law hands its
κ-penalty term dU/dJ back separately and the solver replaces it by a pressure
that obeys the same penalty relation, so the material is unchanged.
`./Allrun ... displacement` keeps κ in the momentum equation. In the
displacement formulation the implicit stiffness that scales the FV
stabilisation is ≈ κ = 10⁶ Pa, four orders above the matrix shear modulus
(a = 59 Pa), which risks an artificially stiff response; LandEtAl2015/problem3
shows a 36 % difference between the two formulations for the same reason.

**Solver.** Total-Lagrangian, cell-centred FV
(`nonLinearGeometryTotalLagrangianTotalDisplacement`), PETSc SNES Newton with
a matrix-free Jacobian and a backtracking line search, BDF2 (`backward`) in
time, Δt = 1 ms, t ∈ [0, 1] s.
The displacement at p0 = (0.025, 0.03, 0) m and p1 = (0, 0.03, 0) m is
written every step by two `solidPointDisplacement` function objects. With
`extrapolate yes`, they evaluate it at the point itself, from the nearest cell
centre with the displacement gradient. No mesh has a node at p0 or p1: the
nearest one is up to 2.1 mm away on mesh 1, and 0.4 mm on mesh 3.

## Benchmark steps

| Argument | Step in [1] | a, a_f, a_s, a_fs [Pa] | σ0 [Pa] | p(t) |
| --- | --- | --- | --- | --- |
| `step0A` | 3.3.1, active only | 59, 18472, 2481, 216 | 1.5·10⁵ | 0 |
| `step0B` | 3.3.2, passive only | 59, 18472, 2481, 216 | — (τ = 0) | Table 4 |
| `step1` (default) | 3.4 | 59, 18472, 2481, 216 | 1.5·10⁵ | Table 4 |
| `step2A` | 3.5, Table 5 | 177, 55416, 7443, 648 | 2·10⁵ | Table 4 |
| `step2B` | 3.5, Table 5 | 295, 92360, 12405, 1080 | 1·10⁵ | Table 4 |
| `step2C` | 3.5, Table 5 | 19, 6157, 827, 72 | 2·10⁵ | Table 4 |

`Allrun` links `constant/benchmarkParameters` to the file of the chosen step,
and generates `constant/activeStress` and `constant/timeVsPressure` from its
`activeStressSigma0` and `pressureTable` entries.

## New code used by this case

- `viscousHolzapfelOgden`
  (`src/solids4FoamModels/mechanicalConstitutiveLaw/mechanicalConstitutiveLaws`):
  the passive material law, wrapped by `electroMechanicalLaw` with its
  `activeTensionSeries` for the active stress τ(t) f0 ⊗ f0 of eq. (4).
- `makeArosticaTimeSeries` (`applications/utilities`): the tables of τ(t)
  and p(t).
- `solidSpringDashpot` (`src/solids4FoamModels/solidModels/fvPatchFields`):
  the spring-dashpot (Robin) condition, nominal traction
  −(K u + C u̇) with separate normal and tangential coefficients. Here
  `kNormal = kTangential = α` and `cNormal = cTangential = β` on `base`,
  and `kTangential = cTangential = 0` on `epi` (normal only).
- `setFibreField` (`applications/utilities`), `method ellipsoid`: t̄, f0, s0
  and n0 for the ellipsoid.

## Running the Case

```bash
./Allrun                              # step 1, mesh 2
./Allrun step0A                       # any step
MESH_NUMBER=3 ./Allrun step2B         # pressure formulation: serial only
./Allrun step1 displacement parallel  # displacement formulation runs in parallel
./Allclean
```

If `gnuplot` is available, `Allrun` finishes by plotting the displacements of
p0 and p1 against all the participants' solutions, in the style of Fig. 8–10
of [1], in `verification/<step>.pdf` (`../plotVsReference.gnuplot`, shared
with `benchmark2`).
The reference curves in `verification/reference/<step>/` are the submitted
solutions distributed with the cardiac-benchmark-toolkit (MIT licence) [2].

## Expected Results

The participants' solutions in [1] agree to within about 0.5 mm. For step 1
the x-displacement of p0 reaches about −35 mm at t ≈ 0.48 s and that of p1
about −27 mm (Fig. 10 of [1]).

The twist of p1 about the long axis is the most sensitive output: it is held
only by the soft base springs, and in step 1 it is the small difference
between the large passive rotation of step 0B (about 16 mm) and the active
counter-rotation.

```note
The results depend on the finite-volume stabilisation: the momentum
stabilisation (`diffStencilLaplacian`, `scaleFactor` in
`constant/solidProperties.pressure`) is scaled by the scalar tangent of the
law, `tangentShearModulus` (default a + (af + as + afs)/6, without the
viscous η/Δt, which would make the wall far too stiff).
```

`regressionTest.sh` runs step 1 on mesh 1 to t = 0.25 s (about 3 minutes),
past the onset of the active stress at t = 0.1645 s, and checks p0 x at
t = 0.05 s (filling, 0.359 mm; participants 0.370 to 0.504 mm) and
t = 0.25 s (contraction, −33.8 mm; participants −28.1 to −30.8 mm) to 2 %.
These are mesh-1 values of this case, not the benchmark answer.

```note
Other differences to expect from the discretisation: a cell-centred
finite-volume method instead of P1/P2 finite elements, BDF2 instead of
generalised-α time stepping (which damps the oscillations after t = 0.55 s
differently), and a first-order Ė in the viscous term.
```

```note
The mixed (pressure) formulation runs in serial only: the pressure-displacement
coupling of its Jacobian is not implemented on processor boundaries
(`foamPetscSnesHelper::InsertFvmDivUIntoPETScMatrix`), and `Allrun` refuses
the combination.
```

## References

[1] R. Aróstica, D. Nolte, A. Brown, et al., "A software benchmark for
cardiac elastodynamics", Computer Methods in Applied Mechanics and
Engineering 435 (2025) 117485. <https://doi.org/10.1016/j.cma.2024.117485>

[2] Cardiac benchmark toolkit, <https://github.com/Reidmen/cardiac_benchmark_toolkit>;
Simula reference implementation, <https://github.com/finsberg/cardiac_benchmark>

The biventricular benchmark is set up in `../benchmark2`.

The case is modelled on `../../LandEtAl2015/problem3`.
