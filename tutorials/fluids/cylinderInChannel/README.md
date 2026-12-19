---
sort: 2
---

# My second tutorial: `cylinderInChannel`

You can find the files for this tutorial under
[`tutorials/fluids/cylinderInChannel`](https://github.com/solids4foam/solids4foam/tree/master/tutorials/fluids/cylinderInChannel).

---

## Tutorial Aims

- Demonstrate how to perform a fluid-only analysis in solids4foam;
- Explain how a solids4foam fluid case differs from a standard OpenFOAM fluid
  case.

## Case Overview

![Diagram of the flow over a cylinder geometry and mesh](images/flu_over_1.PNG)

This is the classic “flow over a cylinder in a channel” test case, as analysed
by, for example, Ferziger and Peric (2002). The problem is modelled as 2-D. The
inlet flow velocity profile is specified (coming in from the left), and the
outlet (right) gauge pressure is zero. The upper wall, lower wall and cylinder
are no-slip walls.

We assume an incompressible Newtonian isothermal laminar fluid, where the
Navier-Stokes governing equations take the form:

$$
\nabla \cdot \boldsymbol{v} = 0
$$

$$
\frac{\partial \boldsymbol{v}}{\partial t}
+ \nabla \cdot (\boldsymbol{v}\boldsymbol{v})
= \nu \nabla^2 \boldsymbol{v}
- \frac{1}{\rho} \nabla p
+ \boldsymbol{f_b}
$$

Two pressure-velocity coupling algorithms are available in this tutorial:

**PIMPLE** (default, `pimpleFluid`): a segregated predictor-corrector loop:

```pseudocode
for all time-steps
    do
        solve momentum equation for U (terms depending on p are calculated explicitly)
        solve pressure equation for p (terms depending on U are calculated explicitly)
    while not converged
end
```

**Newton** (`newtonIcoFluid`): a monolithic Newton–Krylov approach that solves U
and p simultaneously using PETSc SNES:

```pseudocode
for all time-steps
    solve coupled (U, p) system with Newton–Krylov (SNES)
end
```

---

## Expected Results

For Re = 100, the flow is expected to be unsteady, with vortices shedding from
the cylinder.

![Pressure contours (top) and velocity vectors (bottom) from Ferziger and Peric (2002)](images/flu_over_3.PNG)

**Pressure contours (top) and velocity vectors (bottom) from Ferziger and
Peric (2002)**

---

## Running the Case

The tutorial case can be run using the included `Allrun` script. Two fluid
models are available:

```bash
./Allrun                 # default: pimpleFluid (segregated PIMPLE)
./Allrun newtonIcoFluid  # monolithic Newton–Krylov solver (requires PETSc)
./Allrun pimpleFluid     # explicit selection of pimpleFluid
```

The `Allrun` script patches `constant/fluidProperties` to select the requested
fluid model before running; `./Allclean` restores the default (`pimpleFluid`).
The mesh in Fluent format is converted to OpenFOAM format first, and a
`force.pdf` plot is generated afterwards if `gnuplot` is installed.

```tip
Remember that a tutorial case can be cleaned and reset using the included
 `Allclean` script, i.e. `./Allclean`.
```

### Short outlet with backflow

```bash
./Allrun shortOutlet                 # pimpleFluid
./Allrun shortOutlet newtonIcoFluid  # requires PETSc
```

The `shortOutlet` option cuts the channel 4 D behind the cylinder (`setSet`
and `subsetMesh`), so that the starting vortices cross the outlet. About 1 %
of the outflow comes back in at t ≈ 6.4 s (with OpenFOAM; with foam-extend
the wake does not reverse the outlet flow, see issue #733). The outlet
velocity uses the `backflowStabilisedOutletVelocity` condition
(`0/U.shortOutlet`), with the backflow-stabilised traction of Esmaily
Moghadam et al. (2011):

$$
\boldsymbol{\sigma} \cdot \boldsymbol{n}
= \rho \beta \min(\boldsymbol{v} \cdot \boldsymbol{n}, 0) \boldsymbol{v}
$$

with $$\beta = 0.2$$, as in the Hessenthaler et al. (2017) benchmark. On
backflow faces the traction cancels a fraction $$2\beta$$ of the incoming
kinetic energy flux; on outflow faces the condition is zero gradient. With
`pimpleFluid`, the peak kinetic energy influx through the outlet is about
half that of a zero-gradient outlet ($$1.7 \times 10^{-5}$$ of the outflux,
against $$3.3 \times 10^{-5}$$), while the backflow flux itself is about the
same. The condition is smooth as faces change between outflow and backflow, so with
`newtonIcoFluid` it converges in at most three Newton iterations per time
step here. `./Allclean` restores the default `0/U`.

### Short outlet with the backflow stabilised by the pressure

```bash
./Allrun shortOutlet backflowPressure  # pimpleFluid
```

The same short channel, with the backflow stabilised through the outlet
pressure instead of the velocity. The outlet velocity is
`pressureInletOutletVelocity` (`0/U.backflowPressure`), which makes the
velocity normal on backflow faces, and the outlet pressure is
`backflowStabilisedOutletPressure` (`0/p.backflowPressure`):

$$
p = p_0 + c - \overline{c}, \qquad
c = -\beta \min(\boldsymbol{v} \cdot \boldsymbol{n}, 0)^2
$$

where $$\overline{c}$$ is the area-weighted mean of $$c$$ over the outlet, so the
mean outlet pressure stays at $$p_0 = 0$$. With $$\beta = 0.5$$ the total
pressure, not the static pressure, is uniform over the backflow faces, so a
face drawing fluid in faster is pushed less. This is the normal part of the
traction of `backflowStabilisedOutletVelocity`, applied through the pressure,
so it does not depend on the viscosity or the size of the outlet cells.

Against a fixed outlet pressure with the same velocity condition
($$\beta = 0$$), it reduces the peak backflow flux from 0.995 % to 0.944 % of
the outflux, and the peak kinetic energy influx from $$3.7 \times 10^{-5}$$ to
$$3.1 \times 10^{-5}$$ (OpenFOAM v2412); $$\beta = 1$$ gives 0.900 % and
$$2.7 \times 10^{-5}$$. The forces are unchanged. The backflow here is weak and
slow, so the effect is small. The condition matters where backflow jets grow,
e.g. at the openings of a heart model coupled to a circulation network, where
the same correction is the `inflowTotalPressure` option of
`circulationPressure`. `./Allclean` restores the default `0/U` and `0/p`.

Choosing a condition: without the mean $$\overline{c}$$, and with
$$\beta = 0.5$$, the condition is the standard `totalPressure`,
$$p = p_0 - 0.5|\boldsymbol{v}|^2$$ on backflow faces, apart from its use of the
full velocity.

- `totalPressure`: the traction of Esmaily Moghadam et al. with
  $$\beta = 0.5$$. It also stabilises backflow that is uniform over the whole
  outlet, by lowering the outlet pressure, and so its mean, below $$p_0$$.
- `backflowStabilisedOutletPressure`: where the mean outlet pressure must stay
  at $$p_0$$. The correction only redistributes the pressure over the outlet, so
  it gives no stabilisation where the backflow is uniform over the whole
  outlet.
- `circulationPressure` with `inflowTotalPressure`: an opening coupled to a
  circulation network, whose pressure is then the mean.

---

## Analysing the Results

In the ParaView, a [von Kármán vortex street](https://en.wikipedia.org/wiki/Kármán_vortex_street)
is clearly visible by viewing the pressure field `p`:

![Flow over a cylinder pressure field](images/flu_run_1.PNG)
**Pressure field**

---

## Delving Deeper

---

If you would like to learn more about the case, then please continue; if not,
how about you check out another tutorial.

---

### Case Structure

The case follows the typical `pimpleFoam` (or `pimpleDyMFoam`) case structure:

```plaintext
cylinderInChannel
├── 0
│   ├── U
│   └── p
├── Allclean
├── Allrun
├── constant
│   ├── RASProperties
│   ├── dynamicMeshDict
│   ├── fluidProperties
│   ├── physicsProperties
│   ├── polyMesh
│   │   └── …
│   ├── transportProperties
│   └── turbulenceProperties
├── cylinderInChannel.msh
└── system
    ├── changeDictionaryDict
    ├── controlDict
    ├── fvSchemes
    └── fvSolution
```

The only difference with a `pimpleFoam` case is that a
`constant/physicsProperties` dictionary must be present, where the type of
analysis is specified:

```c++
type     fluid;
//type   solid;
//type   fluidSolidInteraction;
```

In addition, as this is a "fluid" analysis, a `constant/fluidProperties`
dictionary must also be present. This tutorial supports two fluid models; both
coefficient sub-dictionaries are included so that either model can be selected
via `Allrun` without editing the file manually:

```c++
fluidModel pimpleFluid;   // switched to newtonIcoFluid by Allrun if requested

pimpleFluidCoeffs
{}

newtonIcoFluidCoeffs
{}
```

```note
`pimpleFluid` requires no settings here — PIMPLE parameters are specified in
`system/fvSolution` as for `pimpleFoam`. `newtonIcoFluid` uses PETSc SNES
options defined in the `Up` solver block of `system/fvSolution`.
```

Apart from specifying the `physicsProperties` and `fluidProperties`
dictionaries, the case is equivalent to a standard `pimpleFOAM` case, e.g. in
terms of `transportProperties`, `RASProperties`, `dynamicMeshDict`, `U`, `p`,
`fvSchemes`, etc.

---

### Code: `fluidModel`

For the `cylinderInChannel` test case, we have selected a “fluid” analysis in
the `physicsProperties` dictionary: this means a `fluidModel` class will be
selected; then, we specify the actual `fluidModel` class to be `pimpleFluid`
(default) or `newtonIcoFluid`.

The code for the pimpleFluid class is located at:

```bash
solids4foam/src/solids4FoamModels/fluidModels/pimpleFluid/pimpleFluid.C
```

and this code directly ports the `pimpleFoam` solver code; in particular, see
the `evolve()` function with `pimpleFluid.C`.

---

## References

- M. Esmaily Moghadam, Y. Bazilevs, T.-Y. Hsia, I. E. Vignon-Clementel, A. L.
  Marsden (2011). A comparison of outlet boundary treatments for prevention of
  backflow divergence with relevance to blood flow simulations. *Comput.
  Mech.* 48:277–291.
- A. Hessenthaler, O. Röhrle, D. Nordsletten (2017). Validation of a
  non-conforming monolithic fluid-structure interaction method using
  phase-contrast MRI. *Int. J. Numer. Meth. Biomed. Engng.* 33:e2845.
