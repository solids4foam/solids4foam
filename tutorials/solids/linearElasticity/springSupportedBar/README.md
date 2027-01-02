---
sort: 16
---

# Bar on a spring support: `springSupportedBar`

## Aims

- Verify the `solidSpringDashpot` boundary condition against exact
  solutions.
- Show the condition with linear geometry and with a total Lagrangian
  formulation at large strain.
- Verify the dashpot term with a spring-dashpot (Kelvin-Voigt) support.
- Verify the condition with the high-order residual.
- Verify the condition with the solid models that solve for the velocity.

## Case overview

A bar of length L = 10 mm along x has a spring support on its `springEnd`
patch (x = 0) and is loaded on its `loadedEnd` patch (x = L). The material has
E = 100 kPa and ν = 0.3.

### linearGeometry (default)

- `linearGeometryTotalDisplacement`, `linearElastic`.
- Cross-section 0.5 mm × 0.5 mm, 20 × 1 × 1 cells. The `sides` are symmetry
  planes, so the bar is in uniaxial strain, with constrained modulus
  M = E(1 − ν)/((1 + ν)(1 − 2ν)) = 134.6 kPa.
- `springEnd`: normal spring, k = 1e7 Pa/m.
- `loadedEnd`: traction t = 1 kPa along x.

The spring carries the full traction, so the exact displacements are:

$$
D_x(0) = \frac{t}{k} = 1.0 \times 10^{-4}\ \mathrm{m},\qquad
D_x(L) = \frac{t}{k} + \frac{t\,L}{M} = 1.742857 \times 10^{-4}\ \mathrm{m}
$$

### totalLagrangian

- `nonLinearGeometryTotalLagrangianTotalDisplacement`, `neoHookeanElastic`.
- Cross-section 3 mm × 3 mm (A₀ = 9 mm²), 20 × 3 × 3 cells, with
  traction-free `sides`. The bar stretches by about 20 % and contracts
  laterally, so the spring face area changes by about 13 %.
- `springEnd`: kNormal = 1e8 Pa/m, kTangential = 1e3 Pa/m. The coefficients
  act per unit reference area.
- `loadedEnd`: `solidForce`, 0.02 N per face along x, F = 0.18 N in total.

The force balance on the spring face gives the exact mean displacement:

$$
\bar{D}_x(0) = \frac{F}{k_N A_0} = 2.0 \times 10^{-4}\ \mathrm{m}
$$

### dashpot

- The linearGeometry case with a normal dashpot, c = 1e7 Pa·s/m, in parallel
  with the spring, so the support relaxes with time constant c/k = 1 s.
- The load is applied at time 0 and held for 10 time steps of Δt = 0.1 s.
  Inertia is neglected (`d2dt2` is `steadyState`), so the bar transmits the
  traction t to the support at every step, and the time step is still a
  physical time for the dashpot. The condition prints its warning about a
  dashpot in a `steadyState` run, which is expected here.

The dashpot velocity is (D − D.oldTime())/Δt, so the support follows the
backward-Euler recurrence $$k D_n + c (D_n - D_{n-1})/\Delta t = t$$ with
$$D_0 = 0$$, whose exact solution after n steps is

$$
D_x(0) = \frac{t}{k}\left[1 - r^n\right],\qquad
r = \frac{c/\Delta t}{k + c/\Delta t} = \frac{10}{11}
$$

giving $$D_x(0) = 6.144567 \times 10^{-5}\ \mathrm{m}$$ and
$$D_x(L) = D_x(0) + t L/M = 1.357314 \times 10^{-4}\ \mathrm{m}$$ at the end time
of 1 s.

### dashpotTraction

- The dashpot case with an additional traction of 0.5 kPa along x on
  `springEnd`, the `traction` entry of `solidSpringDashpot`, from the start.
- The support carries 1.5 kPa, so its displacement is 1.5 times that of the
  dashpot case: $$1.363636 \times 10^{-5}\ \mathrm{m}$$ after the first step
  and $$9.216851 \times 10^{-5}\ \mathrm{m}$$ at the end time. The bar still
  transmits t, so its extension t L/M is unchanged and
  $$D_x(L) = 1.664542 \times 10^{-4}\ \mathrm{m}$$ at the end time.

### totalLagrangianHighOrder

- The totalLagrangian bar with the high-order residual of the PETSc SNES
  algorithm: `kExactLeastSquares` reconstruction, polynomial order 2.
- `springEnd` also has a dashpot: cNormal = 1e8 Pa·s/m and
  cTangential = 1e2 Pa·s/m, so c/k = 1 s in the normal direction.
- `loadedEnd`: traction 20 kPa along x per unit undeformed area, which is the
  same total force F = 0.18 N, held for 10 time steps of Δt = 0.1 s.

The spring and dashpot act per unit reference area, so the mean displacement
of the spring face follows the recurrence of the dashpot case, at large strain
too:

$$
\bar{D}_x(0) = \frac{F}{k_N A_0}\left[1 - r^n\right],\qquad
r = \frac{10}{11}
$$

giving $$1.818182 \times 10^{-5}\ \mathrm{m}$$ after the first step and
$$1.228913 \times 10^{-4}\ \mathrm{m}$$ at the end time of 1 s.

### totalLagrangianHighOrderNonuniform

The high-order residual where the support moves in all three directions and by
a different amount at every point. The case is constructed from the linear
displacement field $$\mathbf{D} = \mathbf{a} + \mathbf{H}\mathbf{X}$$, with

$$
\mathbf{a} = \begin{pmatrix} 1 \\ 2 \\ -1.5 \end{pmatrix}
\times 10^{-4}\ \mathrm{m},\qquad
\mathbf{H} = \begin{pmatrix}
0.05 & 0.02 & -0.01 \\
0.04 & -0.01 & 0.015 \\
-0.03 & 0.01 & -0.02
\end{pmatrix}
$$

- The first Piola-Kirchhoff stress P of this field is uniform, so it is in
  equilibrium. `loadedEnd` and the four sides (`yMin`, `yMax`, `zMin` and
  `zMax`) carry the traction P N per unit undeformed area.
- `springEnd` has different normal and tangential coefficients:
  kNormal = 1e8 Pa/m, kTangential = 2e7 Pa/m, cNormal = 1e7 Pa·s/m and
  cTangential = 3e6 Pa·s/m. Its additional `traction` t balances the spring,
  the dashpot and the stress on each face, with the displacement at the face
  centre and the current-to-reference area ratio of the face:

$$
\mathbf{t}\,|\mathrm{cof}(\mathbf{F})\,\mathbf{N}| =
\mathbf{P}\mathbf{N}
+ \left(\mathbf{K} + \frac{\mathbf{C}}{\Delta t}\right)\mathbf{D}
$$

- The case takes one time step of 0.1 s from rest.

The displacement varies linearly over each face, so its integral over the face
is exact with the value at the face centre, and the reconstruction reproduces
the linear field.

### velocity and velocityHighOrder

- The totalLagrangianHighOrder bar with
  `nonLinearGeometryTotalLagrangianVelocity`, which solves for the velocity,
  with its second-order and its high-order residual.
- The model is always dynamic, so the density is 0.01 kg/m³, which makes the
  inertia negligible: its relative effect is of the order of 1e-9.

The spring and dashpot act on the displacement at the new time, so the mean
displacement of the spring face follows the same recurrence.

## Running

```bash
./Allrun                    # linearGeometry
./Allrun totalLagrangian
./Allrun dashpot
./Allrun dashpotTraction
# The next four need OpenFOAM.com or OpenFOAM.org, with PETSc
./Allrun totalLagrangianHighOrder
./Allrun totalLagrangianHighOrderNonuniform
./Allrun velocity
./Allrun velocityHighOrder
```

`Allrun` copies the files of the chosen `caseOptions/` entry into the case,
and `Allclean` restores the `linearGeometry` files. Each case runs in about a
second. The patch displacements are written to
`postProcessing/0/solidDisplacementsspringEnd.dat` and
`postProcessing/0/solidDisplacementsloadedEnd.dat`; the average x displacement
is column 8.

## Regression test

`regressionTest.sh` runs the eight cases and compares the mean x displacement of
`springEnd` (all cases) and `loadedEnd` (linearGeometry, dashpot and
dashpotTraction) with the exact values above, with a relative tolerance of
1e-6. It also runs dashpotTraction with the total Lagrangian model. The spring
face does not change its area there, as the sides are symmetry planes, so its
exact displacement is the same.

For totalLagrangianHighOrderNonuniform it compares the minimum, maximum and
mean of all three components on `springEnd`. It also runs the two high-order
cases on 2 processors, which share the spring face.

With the velocity models, it runs

- velocity in serial and on 2 processors;
- velocityHighOrder in serial, and in two parts with a restart at 0.5 s;
- totalLagrangianHighOrderNonuniform with the velocity model, in serial and on
  2 processors;
- dashpotTraction with `linearGeometryVelocity`.

Each has the exact solution of the case that it is made from.

Finally, it runs `Test-solidModelMesh` on the mesh of the linearGeometry case,
which checks that a solid model deletes the mesh it creates, and leaves a
shared mesh alone.
