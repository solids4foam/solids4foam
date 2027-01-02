# Mechanical Constitutive Laws in solids4foam

This directory contains the **mechanical constitutive modelling framework**
of solids4foam: every solid model takes its stress, implicit stiffness and
density from it.

The design separates:

- **material behaviour** (constitutive laws),
- **constitutive state** (history variables),
- **kinematics** (deformation measures),
- **topology** (where stresses are evaluated),
- **solver logic** (FV, higher-order, mixed formulations).

The goal is to provide a **general, extensible, and high-performance**
infrastructure that:

- avoids duplicated code,
- avoids copying deformation and stress data,
- supports multiple materials,
- supports both small- and finite-strain formulations,
- supports both low-order (cell-centred) and higher-order
  (multi-integration-point) discretisations,
- supports segregated and mixed (e.g. displacement–pressure) solvers.

---

## High-level overview

```text
mechanicalConstitutiveLawManager
   |
   +-- mechanicalConstitutiveLaw (one per material)
   |
   +-- mechanicalConstitutiveLawState (history, one per material)
   |
   +-- integrationPointTopology
          |
          +-- cellCentredIntegrationPointTopology
          +-- compactCellIntegrationPointTopology
          +-- faceCentredIntegrationPointTopology
          +-- compactFaceIntegrationPointTopology
          +-- pointCentredIntegrationPointTopology
          +-- dualFaceIntegrationPointTopology
```

At runtime, a client of the framework:

1. constructs a `mechanicalConstitutiveLawManager` with the mesh and the
   `mechanicalProperties` dictionary;
2. selects an `integrationPointTopology` appropriate to its storage;
3. owns the kinematic, stress, and any requested tangent storage; and
4. calls a matching manager stress-update function. The manager then:
   - constructs kinematic views,
   - passes them to the constitutive laws,
   - updates stresses and optional tangents in-place.

## Solid-model integration boundary

The manager and constitutive laws are independent of `solidModel`: a solid
model uses the manager only as a constitutive-update service. `solidModel`
constructs one manager, on first use, from `constant/mechanicalProperties`,
and the solid model is responsible for:

- constructing and owning the manager for its mesh and `mechanicalProperties`;
- selecting the integration-point topology that matches its field storage;
- maintaining kinematics, stress, and solver state at the chosen locations;
- calling the appropriate small- or finite-strain update at each solver stage;
- applying boundary conditions, interpolation, assembly, and convergence
  control itself.

The manager is responsible for material selection, constitutive state, and
writing the requested stress response to caller-owned storage. It must not
depend on `solidModel`, create solver fields, select a solution algorithm, or
drive a solver lifecycle. This one-way dependency keeps the material framework
usable by cell-, face-, point-, and higher-order discretisations.

---

## Core classes

### `mechanicalConstitutiveLaw`

Abstract base class representing a **mechanical constitutive law**.

Responsibilities:

- compute stress from supplied kinematics,
- optionally compute approximate scalar tangents,
- provide material properties (e.g. density, bulk modulus).

Key design points:

- Constitutive laws **do not store history**.
- Constitutive laws are **stateless functions** of:
  - kinematics,
  - state,
  - output response.
- Laws operate on generic list views (`UIndirectList`), not fields.

Derived examples:

- `linearElasticMechanicalConstitutiveLaw`
- `neoHookeanElasticMechanicalConstitutiveLaw`

A law is selected by its runtime type, `linearElastic` say, and its class
carries the `MechanicalConstitutiveLaw` suffix. The suffix is not only a
leftover from when the legacy laws of the same names existed: foam-extend
4.1's `solidModels` library has a `Foam::linearElastic` with a
`linearElastic.H`, so the short name would clash in both the namespace and the
include path, and the suffix keeps every law named the same way.

---

### `mechanicalConstitutiveLawState`

Stores **constitutive history variables** for a single material.

Examples:

- plastic strain,
- internal variables,
- hardening parameters,
- deformation gradients (for history-dependent laws).

Key points:

- Owned and managed by `mechanicalConstitutiveLawManager`.
- One state object per material (and per boundary patch if required).
- Sized according to the number of integration points belonging
  to the material.

---

### `mechanicalConstitutiveLawResponse`

Lightweight wrapper providing **write access** to:

- stress values,
- optional scalar tangents.

Key points:

- Does **not allocate memory**.
- Holds views (`UIndirectList`) into solver-owned storage.
- Tangent computation is enabled only when explicitly requested.

Supported tangent modes:

- `none`
- `scalar`
- `scalarDeviatoric`
- `fourthOrder`
- `fourthOrderFiniteDifference`

Fourth-order tangents are only available on integration-point topologies that
report `supportsFourthOrderTangent()`, i.e. those whose integration points are
the locations at which a Jacobian operator evaluates fluxes.

---

### `mechanicalConstitutiveLawKinematics`

Encapsulates deformation measures passed to constitutive laws.

Two main variants:

- `smallStrainMechanicalConstitutiveLawKinematics`
- `finiteStrainMechanicalConstitutiveLawKinematics`

Key points:

- Kinematics are **read-only** views.
- Laws may operate element-by-element (faster) or field-wise.
- Avoids repeated reconstruction of strain measures.

---

### `mechanicalConstitutiveLawManager`

Central orchestrator that:

- owns constitutive laws,
- owns constitutive states,
- manages material-to-integration-point mappings,
- assembles material property fields,
- dispatches stress evaluations.

Responsibilities:

- Read `mechanicalProperties`.
- Construct laws via run-time selection.
- Maintain:
  - cell-based material definitions,
  - integration-point mappings.
- Provide stress update functions for:
  - small strain / finite strain,
  - low-order (`volField`) and
  - higher-order (`CompactListList`) storage,
  - flat `UList` storage at the integration points of any topology.

The flat-list form is the primitive: the `volField` and `CompactListList`
overloads are implemented in terms of it, and it is the only form that works on
storage belonging to a mesh other than the manager's own, such as a dual mesh.
There are also tangent-only updates, `updateTangentSmallStrain` and
`updateTangentFiniteStrain`, plus `updateScalarTangent` for the cell-centred
case, for solid models that take their Jacobian from the manager while their
residual stress still comes from elsewhere.

A tangent query never disturbs constitutive state. Each law is evaluated
against a **shadow** of its state, which aliases the parent's old-time fields -
read-only through it - and owns its own current-time fields. This works because
a law is a pure function of the kinematics and the old-time state: it reads
only `*0` fields, through the `get*` accessors, and writes only current-time
fields. History is never copied, only aliased, so the cost is one set of
current-time fields.

The same mechanism makes the `fourthOrderFiniteDifference` tangent safe: it
evaluates the law once per Voigt strain component at perturbed kinematics, and
those perturbed results must not be left where `endTimeStep()` can read them or
`storeOldTime()` can commit them.

The manager is **discretisation-agnostic**.

---

### `integrationPointTopology`

Abstract base class defining how **cells map to integration points**.

Responsibilities:

- describe how many integration points exist,
- map a cell to its associated integration point IDs,
- state whether integration points are shared between cells, and whether they
  can carry a fourth-order (`mat66`) material tangent.

Current implementations:

- `cellCentredIntegrationPointTopology`
- `compactCellIntegrationPointTopology`
- `faceCentredIntegrationPointTopology`
- `compactFaceIntegrationPointTopology`
- `pointCentredIntegrationPointTopology`
- `dualFaceIntegrationPointTopology`

A topology that can be built from the mesh alone is obtained by type name from
`mechanicalConstitutiveLawManager::topologyFor()`. One that needs more, such as
`dualFaceIntegrationPointTopology` with its dual-face-to-cell map, is
constructed by the caller and handed over with `registerTopology()`, which
takes ownership.

---

## Multiple materials

Materials are always **defined per cell**, via cellZones.

- Each constitutive law corresponds to one material.
- The manager builds:
  - a list of cells per material,
  - a list of integration points per material.
- Constitutive laws are applied only to their assigned integration points.

---

## Scalar inputs from another case directory

A law that reads a scalar field solved by some other equation - the
temperature of `thermoMechanicalLaw`, say - declares it with
`requiredScalarInputs()`, and the manager gathers it on every evaluation. It
looks, in order, for:

1. a field of that name registered by another model, such as the temperature
   a thermal solid model solves for;
2. a case directory named for that input in the law's dictionary;
3. a field of that name in this case's current, or initial, time directory.

The second is for a field computed beforehand, e.g. a temperature history
from a separate thermal run, and works for any input of any law:

```text
steel
{
    type            thermoMechanicalLaw;
    ...
    inputCaseDirectories
    {
        T           "hotCylinderTemperatureField";
    }
}
```

`<input>caseDirectory` means the same, so a `TcaseDirectory` entry works
unchanged. The manager (via
`mechanicalConstitutiveLawCaseInputs`) builds a `Time` and mesh for the
directory, relative to the case, checks that the mesh matches, and reads the
field once per time step at the current time. A step with no such field keeps
the last one read; none at all is fatal. The copy is registered under the
input's name and written. In parallel the directory is looked for inside each
`processorN`.

---

## Implicit-gradient fields

A law that is regularised by a non-local variable, such as the non-local
damage of `linearElasticMisesPlasticLemaitreDamage` or the non-local void
fraction of `linearElasticGTNPlastic`, or that is driven by a phase field,
such as `linearElasticMisesPlasticPhaseFieldFracture`, needs the solution of

```text
c phi - div(l^2 grad(phi)) = source
```

over the mesh, with zero flux on the boundary, where the source, and the
coefficient `c` unless it is 1, are the law's own state variables. A law
sees only its integration points and cannot
solve a field equation, and the manager must not drive a solver, so the
equation belongs to the solid model:

1. the law names the field, the state variable that is its source, the
   length `l` and, optionally, the positive state variable that is `c`
   through `implicitGradientFields()`, and lists the field among its
   `requiredScalarInputs()`;
2. the manager collects the names over every law and the laws they wrap
   (`implicitGradientFieldNames()`), and gives the source, `l^2` and `c` at
   the cells from the current state of each law that reads the field; in
   the cells of the others the source and `l^2` are zero and `c` is 1, so
   the field is zero there (`implicitGradientSource()`);
3. the solid model makes the field when it builds the manager, so that the
   first evaluation finds it registered, and solves the equation after every
   cell-centred stress update (`solidModel::solveImplicitGradientFields()`);
   the face diffusivity is the harmonic mean of the cells' `l^2`, so no flux
   crosses into a material that does not read the field.

The law reads the solution as a scalar input at its next evaluation, lagged
by one outer iteration, which the converged step balances. The gradient and
`l` are those of the mesh: the initial one for the total Lagrangian model,
and the one at the start of the step for the updated Lagrangian model, whose
mesh moves with the material. The field is written and read on a restart. It
is solved by the updated Lagrangian, total Lagrangian and linear geometry
total displacement solid models with the `implicitSegregated` algorithm;
`solidModel::New()` refuses the others.

---

## Small vs finite strain

Two independent stress update pathways exist:

- **Small strain**: engineering strain, displacement gradient based
- **Finite strain**: true (Cauchy) stress, deformation gradient based

Both pathways support:

- multiple materials,
- history-dependent laws,
- optional scalar tangents,
- low- and high-order discretisations.

---

## Tangents and mixed formulations

The framework can return optional approximate scalar or fourth-order tangents
when explicitly requested by a client. The manager does not retain a universal
"current tangent" field and does not define an implicit or stabilisation
coefficient for a solid model. The caller owns the requested tangent storage,
chooses when it is refreshed, and decides how it enters its linearisation.

The division of responsibility is: the solid model owns its implicit stiffness
fields (`impK`, `impKf`, `rImpK`) and obtains their values from this framework
via `tangentRequest::scalar`; the fidelity of the material tangent used in the
Jacobian is a separate, per-solid-model dictionary choice. The stabilisation
model supplies the discrete operator, never the coefficient, so the two are
never additively combined.

The available requests are the `tangentRequest` enumeration:

- `none`: stress only,
- `scalar` and `scalarDeviatoric`: scalar tangents suitable for segregated or
  mixed formulations,
- `fourthOrder` and `fourthOrderFiniteDifference`: full 6x6 Voigt tangents,
  where the selected update interface and topology support them.

A tangent is computed only when it is asked for, and the caller owns the
storage it is written into.

---

## Prestress

With `prestress yes;` in `mechanicalProperties`, the finite-strain laws are
evaluated relative to a stress-free configuration other than the mesh. The
manager reads a prestress deformation gradient `Fpre` (a dimensionless
`volTensorField`) from the start time, which maps the stress-free
configuration onto the mesh, and gives the laws the solver's kinematics
composed with it:

```text
F    = Fstep & Fpre
Finv = inv(Fpre) & FinvStep
J    = Jstep*det(Fpre)
```

with the old-time values composed with the same `Fpre`. The solver keeps its
own mesh-relative `F` and `J`; since the laws return the Cauchy stress, which
belongs to the current configuration, the solver does not need to know about
`Fpre`.

The work is split between two classes in `mechanicalConstitutiveLawPrestress`:

- `mechanicalConstitutiveLawPrestress` owns `Fpre`: it reads and checks it,
  holds `inv(Fpre)` and `det(Fpre)`, interpolates all three to the faces on
  demand, and writes `Fpre` back at full precision.
- `finiteStrainPrestressedFields` holds the composed kinematics as a
  `finiteStrainGeometricFields`, the type the laws already take. The manager
  makes one on the first evaluation and recomposes it with `update()` on every
  later one.

A law declares that it can be prestressed through `admitsPrestress()` (false
by default), which holds for laws whose stress is a function of the total
`F`. The manager refuses to start with prestress on and a law that does not.
Laws with material directions list them through `stressFreeDirections()`, and
the manager warns that they are taken in the stress-free configuration.

With the high-order residual, each quadrature point of a face takes the `Fpre`
of the face: the cell values interpolated linearly to the face, as in the
second-order models, and constant over it. So the displacement is reconstructed
with the chosen order, but `Fpre` is second-order accurate, and so is the
solution where `Fpre` varies in space.

Prestress is not supported, and is refused, for small-strain evaluations,
flat-list evaluations on any topology but the cell-centred one and the rows of
the mesh faces, the high-order residual with more than one material,
fourth-order tangents, `coupledPressureDisplacementSolid`, and topology
changes.

`Fpre` itself is produced outside the solver by the `updatePrestress` utility;
see `applications/utilities/README.md`.

---

## Higher-order discretisations

Higher-order solid models store stress and kinematics as:

```c++
CompactListList<Type>
```

The constitutive framework operates on the **packed storage only**;
topology remains solver-owned.

---

## Testing

`Test-mechanicalConstitutiveLaw` (in `applications/test/`) exercises the
manager on a case mesh and its `constant/mechanicalProperties`. It checks the
closed-form linear elastic stress and tangent, agreement between the flat-list,
`CompactListList` and `GeometricField` paths, the tangent-only update, the
dual-face topology addressing and its fourth-order tangent, and the misuse
guards.

The closed-form checks need every material to be `linearElastic`; the rest
apply to any law. It is run by ten tutorials' `regressionTest.sh`, each on the
laws and mesh of its own case: `layeredPipe` (more than one material),
`perforatedPlate` and `cylinderExpansion` (history-dependent plasticity, where
a tangent query has history to disturb), `viscoTube` (viscoelasticity),
`blockPunch`, `longWall`, `rotatingCylinder`, `ratCarotid`,
`LandEtAl2015/problem2` and `LandEtAl2015/problem3` (hyperelasticity).

`Test-prestress` checks the `prestress` switch on a case mesh with
finite-strain laws: that the prestressed volField, surfaceField, face
quadrature and flat-list stress updates match a manager without prestress given
the composed kinematics, that the order of composition is visible to that
check, that each of the six composed fields, old times included, is the product
with `Fpre`, and that the unsupported evaluations are refused. The scalar
tangent of these laws is a material constant, so whether the scalar tangent
update composes the kinematics is not tested. The test moves the case's own
`Fpre` aside while it runs and puts it back after.
`applications/test/highOrderPrestress` runs it, after checking both total
Lagrangian models with the high-order residual and a prestress against an exact
solution.

Every solid model takes its stress and tangent from this framework, so every
tutorial's regression test is runtime coverage of it as well.

---

## Design philosophy

This framework is designed to:

- minimise code duplication,
- maximise extensibility,
- maintain high performance,
- support future research directions.

---

## Status and future extensions

Planned extensions include:

- additional tangent types,
- a law-defined hydrostatic response for mixed displacement-pressure solvers.
