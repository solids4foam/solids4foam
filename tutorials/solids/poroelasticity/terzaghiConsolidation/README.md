---
sort: 4
---

# One-dimensional consolidation: `terzaghiConsolidation`

---

Prepared by Philip Cardiff

---

## Tutorial Aims

- Demonstrate the poroelastic solid model on a problem with an exact solution.
- Show how the errors fall as the mesh and the time step are refined.

---

## Case Overview

A saturated layer of soil rests on a smooth, impermeable base. A uniform
pressure $$q$$ is applied to its surface at once, and water can drain only
through the surface. At first, the water carries most of the load. As it drains,
the load moves to the soil skeleton and the layer settles. This is Terzaghi's
consolidation problem [1].

The case is a column of soil, 1 m deep, with 40 cells over its depth. The sides
are symmetry planes, so the soil deforms and the water flows only in the
vertical direction. The soil skeleton is linear elastic, and gravity is
neglected.

Table 1 - Soil, pore fluid and load

| Parameter | Symbol | Value |
| --- | --- | --- |
| Depth of the layer | $$H$$ | $$1$$ m |
| Load on the surface | $$q$$ | $$1\cdot10^5$$ Pa |
| Young's modulus | $$E$$ | $$2\cdot10^7$$ Pa |
| Poisson's ratio | $$\nu$$ | $$0.3$$ |
| Hydraulic conductivity | $$k$$ | $$0.001$$ m/s |
| Water specific weight | $$\gamma_w$$ | $$1\cdot10^4$$ N/m$$^3$$ |
| Porosity | $$n$$ | $$0.2$$ |
| Degree of saturation | $$S_r$$ | $$0.99$$ |
| Water bulk modulus | $$K_w$$ | $$2\cdot10^9$$ Pa |

Table 2 - Boundary conditions

| Boundary | $$D$$ | `porePressure` |
| --- | --- | --- |
| `top` | `solidTraction` | `fixedValue` |
| `bottom` | `fixedDisplacementZeroShear` | `zeroGradient` |
| `sides` | `symmetry` | `symmetry` |

---

## Exact Solution

The stiffness of the soil when it cannot deform sideways, and the storage of the
pore fluid, are

$$
M = \frac{E(1 - \nu)}{(1 + \nu)(1 - 2\nu)},
\qquad
S = n\left(\frac{S_r}{K_w} + \frac{1 - S_r}{p_a}\right),
$$

where $$p_a = 1\cdot10^5$$ Pa is the atmospheric pressure. The coefficient of
consolidation, the pore pressure just after loading, and the dimensionless time
are

$$
c_v = \frac{k/\gamma_w}{1/M + S},
\qquad
p_0 = \frac{q}{1 + S M},
\qquad
T_v = \frac{c_v t}{H^2}.
$$

With $$z$$ measured upwards from the base and $$m = \frac{\pi}{2}(2i + 1)$$, the
pore pressure and the vertical displacement are

$$
p = p_0 \sum_{i=0}^{\infty} \frac{2}{m}
\sin\left(m\frac{H - z}{H}\right) e^{-m^2 T_v},
$$

$$
D_z = -\frac{1}{M}\left[q z - p_0 H \sum_{i=0}^{\infty} \frac{2}{m^2}
\cos\left(m\frac{H - z}{H}\right) e^{-m^2 T_v}\right].
$$

For the values in Table 1, $$p_0 = 0.65 q$$ and $$c_v = 1.75$$ m$$^2$$/s, and
the case ends at $$T_v = 0.70$$.

---

## Expected Results

Table 3 gives the errors of a refinement study at $$t = 0.2$$ s ($$T_v =
0.35$$), as root mean squares over the cells: of the pore pressure relative to
$$p_0$$, and of the displacement vector relative to the exact one. The time step
is divided by four when the number of cells doubles, and the errors then fall by
a factor of about four. The method is second order in space and first order in
time. With its own time step of 0.002 s, the tutorial gives errors of 1.5e-3 in
both. The displacement at the surface goes from 2.0 mm at $$t = 0.05$$ s to 3.3
mm at $$t = 0.4$$ s.

Table 3 - Errors at $$t = 0.2$$ s

| Cells | Time step (s) | Pore pressure | Displacement |
| --- | --- | --- | --- |
| 10 | 0.025 | 1.8e-2 | 1.9e-2 |
| 20 | 0.00625 | 4.6e-3 | 4.9e-3 |
| 40 | 0.0015625 | 1.2e-3 | 1.2e-3 |
| 80 | 0.000390625 | 2.9e-4 | 3.1e-4 |

---

## Running the Case

The tutorial case is located at
`solids4foam/tutorials/solids/poroelasticity/terzaghiConsolidation`. The case
can be run using the included `Allrun` script, i.e. `> ./Allrun`. It creates the
mesh with `blockMesh` and runs the `solids4Foam` solver, which takes a few
seconds.

The `regressionTest.sh` script runs the case on this mesh and on a mesh of 20
cells, and compares both with the exact solution.

---

## References

[1] K. Terzaghi, _Theoretical Soil Mechanics_, John Wiley and Sons, New York,
1943.
