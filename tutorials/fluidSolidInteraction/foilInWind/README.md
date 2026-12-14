---
sort: 13
---

# Flexible foil behind a block in a wind flow: `foilInWind`

Prepared by Philip Cardiff

---

## Tutorial Aims

- Demonstrate a three-dimensional fluid-solid interaction case with a thin,
  compliant structure in an air flow.
- Demonstrate the partitioned (IQN-ILS and Aitken) and quasi-monolithic
  (Newton) coupling approaches on the same case.
- Demonstrate the `decomposeParMonolithic` utility, which decomposes the fluid
  and solid regions together for a parallel quasi-monolithic run.

---

## Case Overview

A thin flexible foil (flag) is clamped to the downstream face of a rigid block
and exposed to a uniform wind flow. The foil is thin and compliant
(rubber-like), and the solid model allows large displacements. The case is
symmetric and is not perturbed, so over the verified start-up window (see
Expected Results) the foil is loaded mainly by drag and its displacements stay
very small; any later flapping has not been verified.

The air domain is $$20 \times 11 \times 11$$ cm ($$x \times y \times z$$). The
rigid block occupies $$5 \le x \le 6$$ cm, $$5 \le y \le 6$$ cm and
$$4 \le z \le 7$$ cm, and the foil occupies $$6 \le x \le 10$$ cm,
$$5.47 \le y \le 5.53$$ cm and $$4 \le z \le 7$$ cm, i.e. it is 4 cm long, 3
cm wide and 0.6 mm thick. The foil is fixed on the face attached to the block
(`fixed` patch) and loaded by the air on its other faces. The fluid and solid
meshes share a common interface (`flag`/`interface` patch pair) across which
displacement and traction are exchanged.

![Figure 1: geometry of the foilInWind case](images/foilInWind-geometry.png)

**Figure 1: Geometry, in a side view through the mid-span of the foil and a
top view.**

Air enters at $$x = 0$$ with a uniform velocity of 1 m/s, the outlet has a zero
pressure, the four lateral walls are slip walls, and the block is a no-slip
wall. The Reynolds number based on the block side is about 650. The flow is
laminar, and the fluid velocity is initialised with a potential flow solution
(`potentialFoam`).

### Physical parameters

| Property | Value |
|----------|-------|
| Fluid kinematic viscosity | 1.542e-5 m²/s |
| Fluid density | 1.18 kg/m³ |
| Solid density | 2000 kg/m³ |
| Young's modulus | 2 MPa |
| Poisson's ratio | 0.35 |
| Material model | St. Venant-Kirchhoff nonlinear elastic |

### Simulation parameters

| Parameter | Value |
|-----------|-------|
| End time | 0.2 s |
| Time step (partitioned) | 0.01 s |
| Time step (quasi-monolithic) | 0.0025 s |
| Total steps | 20 (partitioned), 80 (quasi-monolithic) |

The fluid mesh is created with `blockMesh` and refined once around the foil
with `setSet` and `refineMesh`, so that the fluid `flag` patch conforms to the
solid `interface` patch, giving 176,248 fluid cells. The solid mesh has
$$32 \times 6 \times 24$$ cells. The interface quantities are transferred with
the `directMap` method.

The partitioned approach uses the `pimpleFluid` fluid model, a
`nonLinearGeometryTotalLagrangianTotalDisplacement` solid model solved with
PETSc SNES, and IQN-ILS (default) or Aitken coupling. The quasi-monolithic
approach (`fluidSolidInterface NewtonQuasiMonolithic`) solves the fluid
velocity and pressure (`newtonIcoFluid`) and the solid velocity
(`nonLinearGeometryTotalLagrangianVelocity`, with the same St. Venant-Kirchhoff
law) together with PETSc SNES in every time step, so there are no FSI
sub-iterations.

---

## Running the Case

The tutorial case can be run using the included `Allrun` script:

```bash
./Allrun                      # partitioned IQN-ILS, serial
./Allrun parallel             # partitioned IQN-ILS, parallel
./Allrun aitken               # partitioned Aitken, serial
./Allrun aitken parallel      # partitioned Aitken, parallel
./Allrun monolithic           # quasi-monolithic Newton, serial
./Allrun monolithic parallel  # quasi-monolithic Newton, parallel
```

The default files are the partitioned IQN-ILS setup. The Aitken and
quasi-monolithic files are stored beside them as `*.aitken` and `*.monolithic`
files, which `Allrun` links in and `Allclean` removes again. The case needs
OpenFOAM.com and a solids4foam build with PETSc; with other OpenFOAM variants,
or without PETSc, `Allrun` exits without running. `Allrun` also writes
`deflection.pdf` and `force.pdf` with gnuplot, showing the displacement of the
mid-span point of the foil trailing edge and the force on the foil.

In the partitioned parallel run, the fluid and solid regions are decomposed
independently with the dictionaries in `system/fluid` and `system/solid`. In
the quasi-monolithic parallel run, the
[`decomposeParMonolithic`](../../../applications/utilities/decomposeParMonolithic/README.md)
utility decomposes both regions together as one graph, connected across the
`flag`/`interface` patch pair, using `system/decomposeParDict.monolithic`:

```c++
numberOfSubdomains 4;

method          scotch;

monolithicCoeffs
{
    regions (fluid solid);

    regionWeights
    {
        fluid   4;
        solid   3;
    }

    interfaces
    (
        {
            regionA     fluid;
            patchA      flag;
            regionB     solid;
            patchB      interface;
        }
    );
}
```

The quasi-monolithic setup uses the second-order backward (BDF2) time scheme
in both regions and a fixed time step. It passes the viscous traction to the
solid (`passViscousStress yes`), and `systemScaling forceBalanced` scales the
fluid rows by the fluid density, so that the fluid and solid momentum
residuals both enter the Newton convergence test as forces. The fluid mesh is
moved by a separate linear elastic solid model in the fluid region
(`linearGeometryTotalDisplacement`), solved with PETSc SNES.

The PETSc options of the quasi-monolithic system are in
`system/fvSolution.monolithic`: a Newton method with a backtracking line
search, matrix-free Jacobian-vector products (`snes_mf_operator`) and
`snes_rtol 1e-6`, and an LGMRES linear solver (restart 200, `ksp_rtol 1e-4`)
with a multiplicative fluid/solid field-split preconditioner. The fluid block
uses a Schur complement split of velocity and pressure (`selfp`), with ILU(0)
for the velocity and hypre BoomerAMG for the pressure; every rank gathers the
whole solid block and factorises it serially with LU (`redundant`, with its
default of one copy per rank), which keeps the solid preconditioner exact for
any number of ranks, but its cost and memory do not fall as ranks are added.
The solid block of the preconditioning matrix is the default compact
Jacobian. The coloured finite-difference Jacobian
(`solidJacobian colouredFiniteDifference`) needs about a quarter fewer Krylov
iterations (34 against 46 per Newton iteration over the first three time
steps), but the run time is set by the much larger fluid block and falls by
only about 5%.

The quasi-monolithic setup uses a quarter of the partitioned time step
(`system/controlDict.monolithic`). With $$0.01$$ s, the steps up to
$$t = 0.04$$ s converge in five to eight Newton iterations, but in the step to
$$t = 0.05$$ s the residual stalls at about a fifth of its initial value, the
line search fails and the run stops. With $$0.0025$$ s, the first steps
converge in four to five Newton iterations.

---

## Expected Results

The geometry and the inflow are symmetric about the mid-plane of the foil, so
the foil is only loaded by the drag of the air flowing along it until the wake
of the block becomes unsteady. Over the first $$0.2$$ s, the foil trailing edge
moves less than $$10^{-7}$$ m, and the drag force on the foil decays from about
$$10^{-4}$$ N, during the start-up transient, to the order of $$10^{-6}$$ N.
The two approaches use different time steps ($$0.01$$ s and $$0.0025$$ s), so
they resolve the start-up transient differently: the peak streamwise
trailing-edge displacement, reached in the first $$0.01$$ s, is
$$5.2 \times 10^{-8}$$ m (partitioned) and $$7.7 \times 10^{-8}$$ m
(quasi-monolithic). Between $$0.05$$ and $$0.1$$ s the streamwise displacements
and the drag forces agree within about $$25\%$$; by $$0.2$$ s both are an order
of magnitude smaller and no longer agree. At these tiny loads, the cross-stream
displacement (below $$10^{-8}$$ m) is at the level of the solver tolerances and
differs between the approaches. The flapping of the foil, if it develops later
in the run, has not been verified, so `endTime` is set to the verified
$$0.2$$ s. Longer runs need a larger `endTime`, and probably a perturbation of
the inflow, like the transverse inlet velocity of `blockWithFlexibleTail`, to
break the symmetry.

The run is expensive. On an Apple M1 Ultra, the first $$0.2$$ s takes
about 13 min for the partitioned IQN-ILS setup on 2 processes (5 to 15
coupling iterations per time step). A quasi-monolithic time step takes four
to five Newton iterations and about 50 s in serial, so the first $$0.2$$ s
(80 time steps) takes about an hour.

The regression test (`regressionTest.sh`) runs two time steps of each
approach and checks the streamwise trailing-edge displacement and the
streamwise force on the foil at the end.
