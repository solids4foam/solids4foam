---
sort: 17
---

# Flexible riser in a uniform current: `flexibleRiser`

---

Prepared by Ivan Batistić

---

## Tutorial Aims

- Demonstrate a three-dimensional fluid-solid interaction case with a slender
  structure: the vortex-induced vibration of a tensioned riser, 50 diameters
  long;
- Show how to apply the tension of the riser as a prestress;
- Show how to build fluid and solid meshes that conform at the interface when
  the fluid mesh is refined locally with `refineMesh`;
- Show how to solve only the fluid at first and switch the coupling on once
  the flow has developed.

---

## Case Overview

A tensioned riser in a uniform current vibrates in the wake that it sheds. The
case follows Section 7.4.3 of Jaiman and Joshi [1], but the riser is 50
diameters long instead of 481.5, so the results can be compared with those of
the book in kind only, and not with the experiment that the book uses.

The case is non-dimensional: the riser diameter $$D$$, the current velocity
$$U$$ and the fluid density $$\rho_f$$ are 1, so time is in units of $$D/U$$.
The riser lies along the $$z$$ axis, from $$z = -50$$ to $$z = 0$$, in a fluid
domain that extends $$10D$$ upstream, $$30D$$ downstream and $$10D$$ to each
side of the riser (Figure 1). The inlet velocity ($$\Gamma_{in}$$) is ramped
from zero to $$U$$ over the first 5 time units, the outlet ($$\Gamma_{out}$$)
has a zero pressure, and the `sides`, `top` ($$\Gamma_{top}$$) and `bottom`
($$\Gamma_{bottom}$$) of the domain are slip walls. Both ends of the riser are
fixed. The parameters of the case are given in Table 1.

![Figure 1: Computational domain [1]](./images/flexibleRiser-geometry.png)

Figure 1: Computational domain, which is that of the deformable tube problem
of [1, Fig. 7.14a]

Table 1: Parameters

| Parameter | Value |
| --- | --- |
| Reynolds number, $$Re = UD/\nu_f$$ | 4000 |
| Riser length, $$L$$ | $$50D$$ |
| Mass ratio, $$m^* = \rho_s/\rho_f$$ | 2.23 |
| Bending stiffness, $$EI/(\rho_f U^2 D^4)$$ | 2460.2 |
| Tension, $$T/(\rho_f U^2 D^2)$$ | 550.617 |
| Poisson's ratio, $$\nu_s$$ | 0.3 |
| Time step, $$\Delta t$$ | 1/64 |
| End time | 300 |

The tension and the bending stiffness are those of the book scaled with the
square and the fourth power of the riser length, which leaves the natural
frequencies of the riser unchanged: in vacuum, the first two are 0.195 and
0.401. The other differences from the book are:

- both ends of the riser are fixed, while the book pins them, because
  solids4foam has no boundary condition that pins the end of a solid riser.
  With pinned ends, the first two natural frequencies would be 0.179 and
  0.367;
- the riser is a solid cylinder, not a pipe, and its Poisson's ratio, which
  the book does not give, is assumed to be 0.3;
- the tension is applied as a prestress (`prestress yes;` in
  `constant/solid/mechanicalProperties`, with the stretches in
  `0/solid/Fpre`), so it is not held constant as the riser deflects;
- there is no turbulence model.

The fluid is solved with `pimpleFluid`, using the second-order `backward` time
scheme and the `LUST` convection scheme. The riser is a St. Venant-Kirchhoff
solid, solved with the total Lagrangian
`nonLinearGeometryTotalLagrangianTotalDisplacement` model and PETSc SNES.

The fluid and solid meshes conform at the riser, with 96 faces around it and
100 along it (Figures 2 and 3), and the interface data are transferred with
`directMap`. The fluid mesh has $$884\,800$$ cells and the solid mesh
$$96\,000$$. The first fluid cell at the riser wall is $$0.0032D$$ thick, which
gives a $$y^+$$ of about 1. The fluid mesh is moved with
`displacementLaplacian` and a `quadratic inverseFaceDistance` diffusivity, with
the mesh points fixed on the `top` and `bottom` planes. At $$t = 165$$, with
the riser deflected by $$0.56D$$, its maximum non-orthogonality is 54 degrees,
as for the undeformed mesh. The cells along the riser, $$0.5D$$ long, are
coarse for the bending of the riser next to its fixed ends, so the mesh
degrades there at larger deflections: moving the mesh in one step to riser
shapes deflected by $$0.96D$$ and $$1.28D$$ gives 76 and 81 degrees.

![Figure 2: Fluid and solid meshes on a cross-section of the
riser](./images/flexibleRiser-meshCrossSection.jpeg)

Figure 2: Fluid mesh and solid mesh (red) on a cross-section of the riser,
with the refined O-grid ring around the riser and the refined near wake

![Figure 3: Fluid mesh on the top, inlet and side boundaries of the
domain](./images/flexibleRiser-mesh.jpeg)

Figure 3: Fluid mesh on the `top`, `inlet` and `sides` boundaries of the
domain

Until $$t = 100$$ (`couplingStartTime` in `constant/fsiProperties`) only the
fluid is solved, with the riser held rigid, so that the flow has developed
before it loads the riser. The coupling then switches on with the full fluid
load on the riser. It uses IQN-ILS, reusing the modes of the previous five time
steps. A time step is accepted when both coupling residuals are below
$$10^{-5}$$ (`outerCorrTolerance` with `requireAllResidualMeasures yes;`), or
when the largest distance between the fluid and solid interface points is
below $$2 \times 10^{-6}D$$ (`outerCorrAbsoluteTolerance`). The time step is
fixed, and keeps the Courant number below about 4.

---

## Running the Case

The case can be run using the included `Allrun` script, i.e.
`> ./Allrun parallel`, which compiles the small utility `projectRingPoints`
from the `src` directory of the case, creates the solid mesh using `blockMesh`
(`> blockMesh -region solid`) and the fluid mesh, decomposes both meshes
(`> decomposePar -region fluid` and `> decomposePar -region solid`), runs the
`solids4Foam` solver on 32 processors and reconstructs the fields
(`> reconstructPar -region fluid` and `> reconstructPar -region solid`).
`> ./Allrun` runs the case in serial. The case runs with OpenFOAM.com v2312,
v2412 and v2606 and needs solids4foam built with PETSc; with other OpenFOAM
variants, or without PETSc, `Allrun` exits without running. On 32 processors,
the fluid alone takes about 1.6 h and the coupled part about 17 h. The fields
are written in binary every 5 time units and take about 20 GB, and twice that
after `reconstructPar`. The number of processors is set in
`system/decomposeParDict`, `system/fluid/decomposeParDict` and
`system/solid/decomposeParDict`, which must agree. Run `> ./Allclean` before
running the case again, as `Allrun` skips every step whose log file exists.
The case has no regression test, as a run short enough for one would end
before the coupling starts.

The fluid mesh is created in four steps. `blockMesh`
(`> blockMesh -region fluid`) creates a slab one cell thick below the riser,
and `refineMesh` refines it once in the O-grid ring around the riser and in the
near wake, in the cells selected by `setSet.batch`
(`> setSet -batch setSet.batch -region fluid` and
`> refineMesh -region fluid -overwrite`). `refineMesh` puts the new points at
the middle of the straight mesh edges, so the points that it adds to the ring
lie on the chords between the points of each circle; `projectRingPoints` moves
them radially onto the circles, so that the riser surface conforms with the
solid mesh. Finally, `extrudeMesh` extrudes the slab along the riser. The two
meshes must match at the riser: `nLayers` in `system/fluid/extrudeMeshDict`
must equal `nZ` in `system/solid/blockMeshDict`, and `nCirc` in the solid
`blockMeshDict` must be twice `nCirc` in the fluid one, which `Allrun` also
gives to `projectRingPoints`, together with the radius of the O-grid ring. The
stretches in `0/solid/Fpre` must be recalculated if the tension, Young's
modulus or Poisson's ratio change (see the comment in that file).

To continue a stopped run from the last written time, set
`startFrom latestTime;` in `system/controlDict` and run the solver again;
`restart yes;` in `constant/solid/solidProperties` makes the solid write the
fields that this needs. The solver needs `<time>/uniform/time` in every
processor directory. If the processor directories were removed after
`reconstructPar`, decompose each region again and copy this directory in, as
`decomposePar -region` copies only the `uniform` directory of the region:

```bash
decomposePar -region fluid -time 165
decomposePar -region solid -time 165
for p in processor*; do cp -r 165/uniform $p/165/; done
```

Optionally, if `gnuplot` is installed, `Allrun` finally plots the response of
the riser in the `riserSpectrumRms.png`, `riserEnvelope.png` and
`riserSpaceTime.png` files (see [Expected Results](#expected-results)).

---

## Expected Results

The `riserAxis` function object in `system/controlDict` writes the
displacement of the 101 mesh points on the axis of the riser every 8 time steps
(0.125 time units) to
`postProcessing/<startTime>/solidPointDisplacementAlongLine_riserAxis.dat`:

```c++
riserAxis
{
    type                solidPointDisplacementAlongLine;
    startPoint          (0 0 -50);
    endPoint            (0 0 0);
    writeControl        timeStep;
    writeInterval       8;
}
```

`plotRiserResponse.gnuplot` plots this displacement after Figs. 7.24 to 7.26
of [1]: the power spectrum and the root mean square of the in-line and
cross-flow displacement along the riser (Figure 4), the response envelope
(Figure 5), and the displacement against time and position along the riser
(Figure 6). `Allrun` runs it with the default arguments, and it can also be
run on its own:

```bash
gnuplot -c plotRiserResponse.gnuplot [start [end [span]]]
```

where `start` (130) and `end` (`-`, the last sample) select the samples, and
`span` (30) is the number of time units shown in Figure 6. The samples of a
continued run, in a later `postProcessing/<startTime>` directory, replace
those of the earlier run from their first time on. Figures 4 to 6 use the
samples from $$t = 130$$ to 300, about 31 periods of the cross-flow response.

![Figure 4: Power spectrum and root mean square of the riser
displacement](./images/flexibleRiser-spectrumRms.png)

Figure 4: Power spectrum (a) and root mean square (b) of the in-line and
cross-flow displacement of the riser axis

![Figure 5: Response envelope of the
riser](./images/flexibleRiser-envelope.png)

Figure 5: Response envelope of the riser

![Figure 6: Displacement of the riser against time and position along
it](./images/flexibleRiser-spaceTime.png)

Figure 6: In-line and cross-flow displacement of the riser against time and
position along it

Table 2 compares the response with that of the book, whose riser is 481.5
diameters long and pinned at its ends.

Table 2: Response of the riser compared with Jaiman and Joshi [1]

| | This case | Jaiman and Joshi [1] |
| --- | --- | --- |
| Cross-flow response | first mode, standing wave | first mode, standing wave |
| Cross-flow frequency, $$fD/U$$ | 0.182 | 0.176 |
| Largest cross-flow rms | $$0.37D$$, at $$z/L = 0.53$$ | about $$0.37D$$ |
| In-line response | third mode | second mode |
| In-line frequency, $$fD/U$$ | 0.570 | 0.352 |
| Largest in-line rms | $$0.11D$$, at $$z/L =$$ 0.2, 0.5, 0.8 | about $$0.1D$$ |

The frequency resolution of the spectra is 0.006. The cross-flow response is
close to that of the book. The in-line response is not: its spectrum has a
smaller peak at 0.37, twice the cross-flow frequency, where the book has its
in-line peak, but most of the in-line motion is in the third mode, at about
three times the cross-flow frequency. Its rms is about the same at the three
antinodes from $$t = 130$$ on, so it is not a start-up transient. The ends of
the riser are probably the reason for the different in-line mode: the book
pins them, while here they are fixed, which raises the natural frequencies of
the riser. The response does not settle to a constant amplitude: over windows
of 10 time units, the rms of the cross-flow displacement at mid-span varies
between $$0.30D$$ and $$0.41D$$.

The `forces` function object writes the fluid force on the riser. Over the
samples of Figures 4 to 6, with the riser length as the span, the mean drag
coefficient is 1.48, and the lift coefficient has a mean of $$-0.14$$ and an
rms about this mean of 0.32. The mean in-line deflection at mid-span is
$$0.35D$$.

Figures 7 and 8 show the wake at $$t = 165$$, after Fig. 7.27 of [1]. They were
made in ParaView with the vorticity and the Q-criterion of `U` from its
Gradient filter: Figure 7 shows the Z-vorticity where its size is above 0.5 on
six cross-sections from $$z/L = 0.11$$ to 0.88, next to the riser warped by
`pointD` and coloured by the size of its displacement, and Figure 8 the
iso-surfaces $$Q = 0.1$$ coloured by the Z-vorticity.

![Figure 7: Z-vorticity on cross-sections of the
wake](./images/flexibleRiser-vortexSections.png)

Figure 7: Z-vorticity on cross-sections of the wake at $$t = 165$$

![Figure 8: Iso-surfaces of the Q-criterion, coloured by the
Z-vorticity](./images/flexibleRiser-QCriterion.png)

Figure 8: Iso-surfaces $$Q = 0.1$$, coloured by the Z-vorticity, at
$$t = 165$$

---

### References

[1] [R. K. Jaiman and V. Joshi, Computational Mechanics of Fluid-Structure
Interaction: Computational Methods for Coupled Fluid-Structure Analysis.
Springer, 2021.](https://doi.org/10.1007/978-981-16-5355-1)
