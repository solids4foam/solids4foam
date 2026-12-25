---
sort: 3
---

# Spherical pressure vessel with heating: `hotSphere`

Prepared by Philip Cardiff

You can find the files for this tutorial under
[`tutorials/solids/thermoelasticity/hotSphere`](https://github.com/solids4foam/solids4foam/tree/master/tutorials/solids/thermoelasticity/hotSphere).

---

## Tutorial Aims

- Demonstrate how to perform a solid-only analysis in solids4foam;
- Describe the structure of a solids4foam solid-only case;
- Demonstrate how to perform a thermo-elastic analysis;

## Case Overview

![Case geometry and mesh](images/sol_overview_1.PNG)
**Case geometry and mesh**

This case analyses the stresses and displacements generated in a spherical
pressure vessel subjected to an increasing internal pressure and temperature.
The problem is 1-D axisymmetric in nature, but for demonstration purposes one
eighth of the vessel is modelled here and symmetry planes are used. The outer
surface of the vessel is stress/traction free and the heat flux is given by
Newton’s law of cooling (a simplified convection boundary condition). The
internal pressure and temperature are a function of time $$t$$:

$$
\begin{align}
    T_{\text{inside}} = 40t + 300 ~\text{K} \\
    p_{\text{inside}} = (1/5)t ~\text{MPa}
\end{align}
$$

We expect the vessel to deform due to the applied pressure and also due to the
thermal gradient. The deformations (strains/rotations) are expected to be
“small”: this means we can use a small strain (linear geometry) approach, where
the displacements are assumed not to affect the material geometry. The governing
equations are given by the conservation equations are linear momentum (linear
geometry form) and energy (heat equation form):

$$
\rho \frac{\partial^2 \boldsymbol{u}}{\partial t^2} = \nabla \cdot
\boldsymbol{\sigma} + \rho \boldsymbol{g}
$$

$$
\rho C \frac{\partial T}{\partial t} = \nabla \cdot (k \nabla T) +
\boldsymbol{\sigma} : \nabla \frac{\partial \boldsymbol{u}}{\partial t}
$$

In this case, the solver employs a segregated solution methodology, where a loop
is performed over the momentum equation (solved for displacement `D`) and the
energy equation (solved for temperature `T`) until convergence is achieved. This
loop is performed within each time-step resulting in an overall method that is
implicit in time.

```pseudocode
for all time-steps
    do
        solve energy equation for T (terms depending on D are calculated
explicitly)
        solve momentum equation for D (terms depending on T are calculated
explicitly)
    while not converged
end
```

---

## Expected Results

At 5 s, the expected temperature distribution across the wall thickness is
expected to be close to linear, where, the von Mises stress distribution is
quite nonlinear with a minimum 4 mm from the inner wall.

![Expected results](images/sol_expres_1.PNG)
**Expected results**

---

## Running the Case

As in all solids4foam tutorials, the tutorial case can be run using the included
`Allrun` script, i.e. `> ./Allrun`. In this case, the `Allrun` script is

```bash
#!/bin/bash

# Source tutorial run functions
. $WM_PROJECT_DIR/bin/tools/RunFunctions

# Source solids4Foam scripts
source solids4FoamScripts.sh

# Check case version is correct
solids4Foam::convertCaseFormat .

# Create the mesh
solids4Foam::runApplication fluentMeshToFoam hotSphere.msh

# Run the solver
solids4Foam::runApplication solids4Foam
```

where the `solids4Foam::convertCaseFormat .` script makes minor changes to the
case to make it compatible with your version of OpenFOAM/foam-extend. As can be
seen, the mesh in the fluent format is converted to the OpenFOAM format before
running the `solids4Foam` solver.

```tip
A tutorial case can be cleaned and reset using the included `Allclean` script,
 i.e. `./Allclean`.
```

---

## Analysing the Results

When viewing the results in ParaView, it can be insightful to warp the geometry
by a scaled displacement field. This can be achieved using the *Warp By Vector*
filter, where the `D` displacement field is selected as the *Vector* and a
*Scale Factor* of 1 shows the true deformation. In this case, using a *Scale
Factor* of 100 allows the deformation to be seen.

![The case in ParaView 1](images/sol_runcase_1.PNG)
![The case in ParaView 2](images/sol_runcase_2.PNG)
**Visualising the case in ParaView**

---

## Delving Deeper

---

If you would like to learn more about the case, then please continue; if not,
how about you check out another tutorial.

---

### Case Structure

The case structure follows the typical OpenFOAM case structure:

```plaintext
hotSphere
├── 0
│   ├── D
│   └── T
├── Allclean
├── Allrun
├── constant
│   ├── dynamicMeshDict
│   ├── g
│   ├── mechanicalProperties
│   ├── physicsProperties
│   ├── polyMesh
│   │   └── …
│   ├── solidProperties
│   ├── thermalProperties
│   ├── timeVsPressure
│   └── timeVsTemperature
├── hotSphere.msh
└── system
    ├── controlDict
    ├── fvSchemes
    └── fvSolution

```

---

### Initial Conditions and Boundary Conditions

In this case, there are two primitive variables:

- displacement (vector)
- temperature (scalar)

```plaintext
├── 0
│   ├── D   displacement vector field
│   └── T   temperature scalar field
```

This initial displacement field is assumed to be zero, and the initial
temperature field is assumed to be 300 K.

#### Displacement Field `D` Boundary Conditions

A zero-traction condition is specified on the outer wall:

```c++
outside
{
    type            solidTraction;
    traction        uniform ( 0 0 0 );
    pressure        uniform 0;
    value           uniform (0 0 0);
}
```

```note
`pressure` here is referring to the normal component of the boundary traction
 vector; in general, this is not the same as the hydrostatic pressure. The total
 applied traction is: `appliedTraction = traction - n*pressure` where `n` is the
 boundary unit normal field.
```

A time-varying traction condition is given on the inner wall:

```c++
inside
{
    type            solidTraction;
    traction        uniform ( 0 0 0 );
    pressureSeries
    {
        "file|fileName" “$FOAM_CASE/constant/timeVsPressure";
        outOfBounds clamp;
    }
    value           uniform (0 0 0);
}
```

where `timeVsPressure` specifies time vs pressure as a XY piecewise linear
series:

```c++
(
    ( 0 0 )
    ( 5 1e6 )
)
```

#### Temperature Field `T` Boundary Conditions

For the temperature field, a convection condition (Newton’s law of cooling) is
specified on the outer wall:

```c++
outside
{
    type            thermalConvection;
    alpha           uniform 90;
    Tinf            300;
    value           uniform 300;
}
```

A time-varying temperature is given on the inside wall:

```c++
inside
{
    type            fixedTemperature;
    temperatureSeries
    {
       fileName "$FOAM_CASE/constant/timeVsTemperature";
       outOfBounds clamp;
    }
    value           uniform 300;
}
```

where `timeVsTemperature` specifies time vs temperature:

```c++
(
    ( 0 300 )
    ( 5 500 )
)
```

---

### Specifying the Type of Solid Analysis

The type of solid analysis, which is called by the `solids4Foam` solver, is
specified in the `constant/solidProperties` dictionary:

```c++
solidModel thermalLinearGeometry;

thermalLinearGeometryCoeffs
{
    nCorrectors     10000;

    rTol            1e-6;

    infoFrequency   100;
}
```

Here, the `thermalLinearGeometry` is a solid mathematical model where the heat
equation is solved (`thermal-`) and a linear geometry (`-LinearGeometry`)
mechanical approach is taken.

```tip
A **linear geometry** approach is also known as a “small strain” or “small
 strain/rotation” approach and means that we assume the cell geometry (volumes,
 face areas, etc.) to be **independent of the displacement field**. This
 assumption is typically OK when the deformation is “small”.
```

- `nCorrectors`: this is the maximum number of outer correctors per time-step.
  If `nCorrectors` is reached, this means the equations have not converged to
  the required tolerance.
- `rTol`: this is the relative tolerance for the outer corrector loop. A field
  has converged when its residual is below `rTol` times its value in the
  first corrector. Further details are given below.
- Iterations will continue until both D and T have converged or the maximum
  number of correctors has been reached.
- `infoFrequency`: this is the frequency that the outer loop residuals are
  printed to the standard output.

---

### The Mechanical Law

A “solid” analysis requires the definition of the mechanical properties via the
`mechanicalProperties` dictionary; in this case the `thermoMechanicalLaw` law is
specified, wrapping the `linearElastic` law (the Duhamel-Neumann form of Hooke’s
law):

$$
\boldsymbol{\sigma} = \mu \nabla \boldsymbol{u} + \mu (\nabla \boldsymbol{u})^T
+ \lambda \mathrm{tr}(\nabla \boldsymbol{u}) \mathbf{I}
- (2\mu + 3\lambda) \alpha (T - T_0) \mathbf{I}
$$

$$
\lambda = \frac{E \nu}{(1 + \nu)(1 - 2\nu)} \qquad
\mu = G = \frac{E}{2(1 + \nu)}
$$

```c++
mechanical
(
    steel
    {
        type            thermoMechanicalLaw;
        rho             rho [1 -3 0 0 0 0 0] 7750;
        alpha           alpha [0 0 0 -1 0 0 0] 9.7e-06;
        T0              T0 [0 0 0 1 0 0 0] 300;
        mechanicalLaw
        {
            type            linearElastic;
            E               E [1 -1 -2 0 0 0 0] 190e+9;
            nu              nu [0 0 0 0 0 0 0] 0.305;
        }
    }
);
```

where, in addition to the density, three mechanical properties must be
specified: Elastic/Young’s modulus `E` and Poisson’s ratio `ν`, given to the
`linearElastic` law inside, and the coefficient of linear thermal expansion
`α`, given to `thermoMechanicalLaw`, which subtracts the thermal stress from
the stress of the law it wraps.

As we are performing a heat analysis, so we also need to specify the thermal
properties via the `thermalProperties` dictionary. In this case the constant law
is specified (Fourier’s conduction law) by specific heat `C` and thermal
conductivity `k`:

$$
    \boldsymbol{q} = -k \boldsymbol{\nabla} T
$$

```c++
thermal
{
    type      constant;
    C         C [0 2 -2 -1 0 0 0] 486;
    k         k [1 1 -3 -1 0 0 0] 20;
}
```

---

### Examining the Solver Output

Let us examine the output from the `solids4Foam` solver for this case:

<!-- markdownlint-disable MD013 -->
```plaintext
Time = 1

Evolving thermal solid solver
Solving coupled energy and displacements equation for T and D
setCellDisplacements: reading cellDisplacements
Initial Residual Norm (T, D) = 1, 1.73205
Initial Solution Norm (T, D) = 29804.7, 3.34127e-05
 Iteration   Residual Norm (T)       Step Norm (T)   Residual Norm (D)       Step Norm (D)
       100         1.57459e-09         5.83022e-06         9.37311e-05         1.33361e-07
       200         1.08366e-09         4.79591e-06         1.47944e-05         1.80629e-08
       300         5.41031e-10                   0         2.87528e-06         3.01442e-09
       335: Converged - T and D tolerances met.
Max T = 340
Min T = 301.121
Max magnitude of heat flux = 321516
Max epsilonEq = 0.00023979
Max sigmaEq (von Mises stress) = 5.23678e+07
ExecutionTime = 4.07 s  ClockTime = 4 s
```
<!-- markdownlint-enable MD013 -->

For each of `T` and `D`, the `solids4Foam` solver writes:

- `Residual Norm`: the initial residual of the field's linear solver;
- `Step Norm`: the L2 norm of the change in the field since the previous
  corrector.

A field has converged when its residual norm is below `rTol` times the initial
residual norm or below `aTol`, or when its step norm is below `sTol` times its
solution norm. `aTol` and `sTol` are not set here, so their
defaults (`1e-50` and `1e-10`) apply. The loop stops when `T` and `D` have both
converged.

---

### `fvSchemes`

Switching between `steadyState` and `transient` analyses requires changing the
*d2dt2* and *ddt* schemes.

The **gradient** schemes should almost always be `leastSquares` as the standard
`Gauss linear` method can produce large errors in the stress field for skewed
cells, e.g. on the `plateHole` case

![Effect of gradient scheme](images/sol_sett_1.PNG)
**Effect of gradient scheme**

---

### `fvSolution`

The `D` and `T` equations are similar to the `p` equation in standard CFD
approaches; as such, the preconditioned conjugate gradient (PCG) or the
algebraic multi-grid (GAMG) linear solvers tend to work best. The `relTol` can
set be 0.1 as outer iterations are performed over the momentum equation until
convergence.

In general, the `D` equation and `D` field do not require under-relaxation;
however, it is beneficial or required in some cases:

- equation relaxation
  - to restrict rigid body motion in contact analysis
- field relaxation
  - complex boundary conditions
  - complex material behaviour, e.g. plasticity
  - large strains
  - poor meshes

Equation relaxation values of 0.99-0.9999 are typical, while field relaxation
factors should typically be greater than 0.1.

---

### Code

#### `solidModel`

For the `hotSphere` test case, we have selected a “solid” analysis in the
`physicsProperties` dictionary: this means a `solidModel` class will be
selected; then, we specify the actual `solidModel` class to be the
`thermoLinGeomSolidModel` class.

The code for the thermoLinGeomSolidModel class is located at:

```plaintext
solids4foam/src/solids4FoamModels/solidModels/thermalLinGeomSolid/thermalLinGeom
Solid.C
```

Let us examine the “evolve” function of this class to see the equations solved:

```c++
bool thermalLinGeomSolid::evolve()
{
    Info<< "Evolving thermal solid solver" << endl;

    int iCorr = 0;
    bool stop = false;
    ...
    const convergenceParameters convParam =
        readConvergenceParameters(solidModelDict());
    ...

    Info<< "Solving coupled energy and displacements equation for T and D"
        << endl;

    // Momentum-energy coupling outer loop
    do
    {
        // Store fields for under-relaxation and residual calculation
        T().storePrevIter();

        // Heat equation
        fvScalarMatrix TEqn
        (
            rhoC_*fvm::ddt(T_)
         == fvm::laplacian(k_, T_, "laplacian(k,T)")
          + (sigma() && fvc::grad(U()))
        );
...
```

$$
\rho \frac{\partial^2 \boldsymbol{u}}{\partial t^2} = K_{\text{imp}}
\nabla^2 \boldsymbol{u}
- K_{\text{imp}} \nabla^2 \boldsymbol{u} + \nabla \cdot \boldsymbol{\sigma}
+ \rho \boldsymbol{g}
+ \text{Rhie-Chow}
$$

```c++
        // Under-relaxation the linear system
        TEqn.relax();

        // Solve the linear system and store the residual
        residualNormT = mag(TEqn.solve().initialResidual());
        ...

        // Under-relax the field
        T_.relax();

        // Update gradient of temperature
        gradT_ = fvc::grad(T_);

        // Update the stress with the new temperature
        correctStress();

        // Store fields for under-relaxation and residual calculation
        D().storePrevIter();

        // Linear momentum equation total displacement form
        fvVectorMatrix DEqn
        (
            rho()*fvm::d2dt2(D())
         == fvm::laplacian(impKf_, D(), "laplacian(DD,D)")
          - fvc::laplacian(impKf_, D(), "laplacian(DD,D)")
          + fvc::div(sigma(), "div(sigma)")
          + rho()*g()
          + impK_*momentumStabilisation().cellVector(nullptr, true)
        );
...
```

$$
\rho \frac{\partial^2 \boldsymbol{u}}{\partial t^2} =
\nabla \cdot \boldsymbol{\sigma} + \rho \boldsymbol{g}
$$

Also, we add an additional diffusion term to quell numerical oscillations (e.g.
checker-boarding) based on Rhie-Chow correction:

$$
\rho \frac{\partial^2 \boldsymbol{u}}{\partial t^2} =
\underbrace{K_{\text{imp}} \nabla^2 \boldsymbol{u}}_{\text{implicit}}
\underbrace{- K_{\text{imp}} \nabla^2 \boldsymbol{u} + \nabla \cdot
\boldsymbol{\sigma} + \rho \boldsymbol{g}}_{\text{explicit}}
$$

$$
\text{Rhie-Chow} = K_{\text{imp}} \nabla^2 \boldsymbol{u}
- \nabla \cdot (K_{\text{imp}} \nabla \boldsymbol{u})
$$

```c++
        // Under-relaxation the linear system
        TEqn.relax();

        // Solve the linear system and store the residual
        residualNormT = mag(TEqn.solve().initialResidual());
        ...

        // Under-relax the field
        T_.relax();

        // Update gradient of temperature
        gradT_ = fvc::grad(T_);

        // Update the stress with the new temperature
        correctStress();

        // Store fields for under-relaxation and residual calculation
        D().storePrevIter();

        // Linear momentum equation total displacement form
        fvVectorMatrix DEqn
        (
            rho()*fvm::d2dt2(D())
         == fvm::laplacian(impKf_, D(), "laplacian(DD,D)")
          - fvc::laplacian(impKf_, D(), "laplacian(DD,D)")
          + fvc::div(sigma(), "div(sigma)")
          + rho()*g()
          + impK_*momentumStabilisation().cellVector(nullptr, true)
        );
...
```

$$
\rho \frac{\partial^2 \boldsymbol{u}}{\partial t^2} = K_{\text{imp}}
\nabla^2 \boldsymbol{u}
- K_{\text{imp}} \nabla^2 \boldsymbol{u} + \nabla \cdot \boldsymbol{\sigma}
+ \rho \boldsymbol{g}
+ \text{Rhie-Chow}
$$

```c++
        // Under-relaxation the linear system
        DEqn.relax();

        // Solve the linear system and store the residual
        residualNormD = mag(DEqn.solve().initialResidual());
        ...

        // Under-relax the field
        relaxField(D(), iCorr);

        // Update increment of displacement
        DD() = D() - D().oldTime();

        // Update velocity
        U() = fvc::ddt(D());

        // Update gradient of displacement
        gradD() = fvc::grad(D());

        // Update gradient of displacement increment
        gradDD() = gradD() - gradD().oldTime();

        // Calculate the stress using run-time selectable mechanical law
        correctStress();
        ...

        ++iCorr;
        ...

        // Check the convergence of T and D, each on its own
        const bool stopT =
            checkConvergence
            (
                residualNormT,
                initialResidualNormT,
                deltaXNormT,
                xNormT,
                iCorr,
                fieldConvParam
            );
        const bool stopD =
            checkConvergence
            (
                residualNormD,
                initialResidualNormD,
                deltaXNormD,
                xNormD,
                iCorr,
                fieldConvParam
            );
        stop = stopT && stopD;
        ...
    }
    while (!stop);

    // Interpolate cell displacements to vertices
    interpolatePointDisplacement(D(), gradD(), pointD());

    // Increment of displacement
    DD() = D() - D().oldTime();

    // Increment of point displacement
    pointDD() = pointD() - pointD().oldTime();

    return true;
}
```

The values of impK can affect convergence, but not the answer, assuming
convergence is achieved.

#### `mechanicalConstitutiveLaw`

The stress is calculated by the laws of the mechanicalConstitutiveLaw
framework, selected in the `mechanicalProperties` dictionary: here
`thermoMechanicalLaw`, wrapping `linearElastic`. `correctStress()` in the solid
model gathers the displacement gradient and the temperature at each integration
point and asks the law for the stress there.

The code for the `thermoMechanicalLaw` law is located at:

```bash
solids4foam/src/solids4FoamModels/mechanicalConstitutiveLaw/
mechanicalConstitutiveLaws/thermoMechanicalLawMechanicalConstitutiveLaw/
thermoMechanicalLawMechanicalConstitutiveLaw.C
```

$$
\boldsymbol{\sigma} = \mu \nabla \boldsymbol{u}
+ \mu (\nabla \boldsymbol{u})^T
+ \lambda \mathrm{tr}(\nabla \boldsymbol{u}) \mathbf{I}
- (2\mu + 3\lambda)\alpha (T - T_0) \mathbf{I}
$$

where $$(2\mu + 3\lambda) = 3K$$.

Let us examine the `evaluate` function of this class to see how the stress is
calculated:

```c++
void Foam::thermoMechanicalLawMechanicalConstitutiveLaw::evaluate
(
    const smallStrainMechanicalConstitutiveLawKinematics& kin,
    const mechanicalConstitutiveLawInputs& inputs,
    mechanicalConstitutiveLawState& state,
    mechanicalConstitutiveLawResponse& response
) const
{
    // The mechanical response, written straight into the caller's storage.
    // The sub-law gets its own child state, so its history is its own, and the
    // response is a view rather than a copy, so there is nothing to write back
    subLawPtr_->evaluate(kin, inputs, state.child(subStateName_), response);

    UIndirectList<symmTensor>& sigma = response.stress();

    const scalarField& T = inputs.getScalar(TName_);

    // The thermal term uses the sub-law's bulk modulus
    const scalar threeKAlpha =
        3.0*subLawPtr_->kappa().value()*alpha_.value();

    const scalar T0 = T0_.value();

    forAll(sigma, i)
    {
        sigma[i] -= (threeKAlpha*(T[i] - T0))*symmTensor(I);
    }
}
```

The stress of the wrapped law comes first, and the thermal stress is then
subtracted from it. For the wrapped **linearElastic law**, the code is located
at:

```bash
solids4foam/src/solids4FoamModels/mechanicalConstitutiveLaw/
mechanicalConstitutiveLaws/linearElasticMechanicalConstitutiveLaw/
linearElasticMechanicalConstitutiveLaw.C
```

and its `evaluate` function computes, integration point by integration point,

```c++
    forAll(sigma, i)
    {
        sigma[i] =
            muVal*twoSymm(gradD[i]) + lambdaVal*tr(gradD[i])*I + sigma0[i];
    }
```

where `sigma0` is an optional initial residual stress field, and the standard
Hooke’s law can be expressed in a number of equivalent forms:

$$
\boldsymbol{\sigma} = \mu \nabla \boldsymbol{u} + \mu (\nabla \boldsymbol{u})^T
+ \lambda \mathrm{tr}(\nabla \boldsymbol{u}) \mathbf{I} \\
= 2\mu \boldsymbol{\epsilon} + \lambda \mathrm{tr}(\boldsymbol{\epsilon})
\mathbf{I} \\
= 2\mu \mathrm{dev}[\boldsymbol{\epsilon}]
+ K \mathrm{tr}(\boldsymbol{\epsilon}) \mathbf{I} \\
= 2\mu \mathrm{dev}[\boldsymbol{\epsilon}] - p \mathbf{I}
$$
