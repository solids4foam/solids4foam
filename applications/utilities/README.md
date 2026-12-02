---
sort: 2
---

# Utilities

---

Prepared by Ivan Batistić, with additions by Philip Cardiff

---

## Section Aims

- This document describes the `solids4foam` utilities located in
  `applications/utilities`;
- Utilities are executables that provide various pre and post-processing
  functionalities;
- These `solids4foam` utilities provide functionalities not available in the
  standard `OpenFOAM` utilities
  ([OpenFOAM-wiki](https://openfoamwiki.net/index.php/Main_OFUtilities)).

---

## `abaqusMeshToFoam`

- **Utility purpose** Mesh converter: converts
  [Abaqus](https://www.3ds.com/products-services/simulia/products/abaqus/) mesh
  (in `*.inp` format) into the FOAM mesh format.
  Currently, this utility only supports 3-D hexahedral cells/elements.
  Note that each distribution of `OpenFOAM` comes with a set of mesh converters
  (but not for Abaqus), see the available ones in the
  [OpenFOAM User Guide](https://www.openfoam.com/documentation/user-guide/4-mesh-generation-and-conversion/4.5-mesh-conversion).
- **Arguments**

  - `<mesh.inp>` name of the Abaqus mesh file.

- **Options/parameters**

  None

- **Example of usage**

  ```bash
  abaqusMeshToFoam mesh.inp
  ```

  ```note
  - Only the following Abaqus element types are supported: C3D8 and C3D8R.
  - Only the first PART is used and the rest are ignored.
  - Node sets, element sets and surfaces are not converted.
  ```

---

## `addTinyPatch`

- **Utility purpose** For a chosen patch, find the closest face to the specified
  location and separate it into a new patch.
  The utility can be used, for example, to create patches for specifying point
  loads.

- **Arguments**

  - `<currentPatchName>` chosen patch name;
  - `<newTinyPatchName>` name of the one-face patch to be created;
  - `"(x y z)"` location vector.

- **Options/parameters**

  None

- **Example of usage**

  ```bash
  addTinyPatch Top TopNew "(30 30 0)"
  ```

![addTinyPatch: top patch before and after adding one-face patch](./images/addTinyPatch.png)
**`addTinyPatch`: top patch before and after adding one-face patch**

```note
When using `addTinyPatch` the original mesh is overwritten!
```

---

## `foamMeshToAbaqus`

- **Utility purpose** Mesh converter: converts FOAM mesh into
  [Abaqus](https://www.3ds.com/products-services/simulia/products/abaqus/) mesh
  (`*.inp` format). Currently, this utility only supports 3-D hexahedral
  cells/elements.
- **Arguments**

  None

- **Options/parameters**

  None

- **Example of usage**

  ```bash
  foamMeshToAbaqus
  ```

  Converted mesh is written to the`abaqusMesh.inp` file.
  Creates a node set and and element set and a surface for each boundary
  patch.
  Also creates a element set for each material in the materials file (if it is
  exists).

  ```note
  - Only works for hexahedral cells as yet.
  - Created for Abaqus-6.9-2, but should work for new versions too.
  ```

---

## `makeArosticaTimeSeries`

- **Utility purpose**
  Tabulate the time series of the Aróstica et al. (2025) cardiac
  elastodynamics benchmarks as interpolation tables `(time value)`: the
  active stress `tau(t)`, eq. (5)-(6), and the cavity pressures `p(t)`,
  eq. (7)-(8), with the parameters of Table 4 (`benchmark1`) or Table 9
  (`bivLV`, `bivRV`). Each is an ODE in time only, integrated with an exact
  exponential update. The tables cover `t` in `[0, 1]` s. Created by Claude
  Opus 5.5, supervised by Chanikya Valeti, UCD.

- **Arguments**
  None

- **Options/parameters**

  - `-active`: tabulate the active stress, with `-sigma0 <Pa>` and optionally
    `-tSys <s>` and `-tDias <s>`;
  - `-pressure <benchmark1|bivLV|bivRV>`: tabulate a cavity pressure;
  - `-zero`: write an all-zero table;
  - `-dt <s>`: table spacing, default `1e-4`;
  - `-out <file>`: the output file.

- **Example of usage**

  ```bash
  makeArosticaTimeSeries -active -sigma0 1.5e5 -out constant/activeStress
  makeArosticaTimeSeries -pressure benchmark1 -out constant/timeVsPressure
  ```

---

## `perturbMeshPoints`

- **Utility purpose**
   Add a random perturbation to each mesh points. The perturbation of a point is
  calculated as a scale factor times the local minimum edge length.

  By default, boundary points are slide along the patch. Patches which should
  not move can be defined via the fixedPatches entry.

  In OpenFOAM.com, points on feature edges are not moved, where feature edges
  are defined by the minimum cosine angle (minCos). This feature is not
  currently implemented with OpenFOAM.org and foam-extend.

  The inputs are defined in `$FOAM_CASE/system/perturbMeshPointsDict`, and
  consist of a seed (for the random number generator) and a scaling factor to
  scale the perturbations relative to the local minimum edge length. The scaling
  factor is a vector to allow different scalings in different directions; for
  example, for 2-D, the Z component should be set to 0.0.

  If there are negative or small cell volumes after moving the points, the
  local motion is reduced by the factor beta (defaults to 0.8) and the motion
  is performed again. The maximum number of corrections iterations is set with
  maxIter (defaults to 1000). A small volume is defined as the factor
  minCellVol (defaults to 0.1) times the original cel volume.

  This utility is useful for creating distorted grids for testing
  discretisations.

- **Arguments**
  None

- **Options/parameters**

  None

- **Dictionary**
  Inputs are defined in dictionary named `perturbMeshPointsDict` and located in
  `system` directory:

  ```c++
  // Perturn by 30% of the local minimum edge length in the X, Y and Z directions
  scaleFactor (0.3 0.3 0.3);

  // Gaussian or uniform random distribution
  Gaussian    no;

  // Seed for random number generator
  seed        1;

  // Minimum cosine to find feature edges
  // Points on feature edges are not moved
  minCos      0.7;

  // Names of patches which should not be perturbed
  fixedPatches
  (
      // Add patch names here
  );

  // Optional: maximum number of corrections iterations
  // Defaults to 1000
  //maxIter 1000;

  // Optional: local motion rescale factor for applying corrections
  // Defaults to 0.8
  //beta 0.8;

  // Optional: local minimum allow cell volume relative to the initial volume
  // Defaults to 0.1
  //minCellVol 0.1;
  ```

  The `Gaussian` distribution can only be used in combination with
  [OpenFOAM.com](https://www.openfoam.com/).

- **Example of usage**

  ```bash
  perturbMeshPoints
  ```

  The figure below shows mesh before and after using `perturbMeshPoints`
  utility.

![perturbMeshPoints: mesh before and after point perturbation](./images/perturbMeshPoints.png)
**`perturbMeshPoints`: mesh before and after point perturbation**

```note
Perturbed mesh (`polyMesh`) is stored in the `0` directory and needs to be moved
to `constant` before running the simulation!
```

---

## `projectPatchToSphere`

- **Utility purpose**
  Project points of the specified patch onto the surface of a sphere.
  It does not alter internal points.

- **Arguments**

  - `<patchName>` patch to be projected;
  - `(x y z)` origin vector of the sphere.
  - `radius` radius of the sphere.

- **Options/parameters**

  None

- **Example of usage**

  ```bash
  projectPatchToSphere leftPatch (0 0 0) 0.5
  ```

```note
The mesh is overwritten!
```

---

## `setFibreField`

- **Utility purpose**
  Set the fibre field of a cardiac case. The `rossiLassila` and `ellipsoid`
  methods first solve `laplacian(t) = 0` for the transmural coordinate `t`,
  which needs `fixedValue 0` (endocardium) and `fixedValue 1` (epicardium)
  conditions in `0/t`, and `zeroGradient` elsewhere.

  - `rossiLassila` (default): the fibre field `f0` (cell and face values) of
    the Land et al. (2015) ellipsoidal ventricle benchmarks; the longitudinal
    direction is rotated about the transmural direction by an angle varying
    linearly from 90° (endocardium) to -90° (epicardium). The base normal is
    z.
  - `ellipsoid`: the fibre `f0`, sheet `s0` and sheet-normal `n0` fields of a
    truncated ellipsoid with its long axis along x, following the rule-based
    definition of Aróstica et al. (2025), eq. (12)-(16), a port of the
    benchmark's reference implementation. The ellipsoid method was created by
    Claude Opus 5.5, supervised by Chanikya Valeti, UCD.
  - `analyticLand2015`: `t` and the fibre `f0` (cell and face values) of
    problem 3 of Land et al. (2015), evaluated directly from the ellipsoid
    parametrisation of the problem definition, without the Laplace solve.
    `t` is the root of the ellipsoid equation, found by bisection, and is
    exactly 0 and 1 on the two patches. The fibre is
    `sin(alpha) n(dX/du) + cos(alpha) n(dX/dv)`, with the parametrisation `u`
    in `[-pi, 0)` of the problem definition. The log reports the largest
    departures from unit length, from tangency to the ellipsoids and from the
    prescribed angle.

  Only the fibre direction, `f0 f0`, enters the `GuccioneElastic` and
  `electroMechanicalLaw` laws, so the orientation (sign) of `f0` does not
  matter. `rossiLassila` and `analyticLand2015` give different fibre fields:
  on the default mesh of `LandEtAl2015/problem3` they differ by 12 degrees
  (median) and up to 25 degrees, almost entirely through the transmural
  coordinate `t`.

- **Arguments**
  None

- **Options/parameters**
  `-region <name>`

- **Dictionary**
  The optional dictionary `system/setFibreFieldDict` selects the method;
  without it, `rossiLassila` is used:

  ```c++
  method      ellipsoid;      // rossiLassila (default), ellipsoid or
                              // analyticLand2015

  // Non-orthogonal correctors for the Laplace solve of t, default 0
  nCorrectors 3;

  // ellipsoid only: radii in m and fibre angles in degrees
  rShortEndo  0.025;
  rLongEndo   0.09;
  rShortEpi   0.035;
  rLongEpi    0.097;
  alphaEndo   -60;
  alphaEpi    60;

  ```

  `analyticLand2015` takes the same radius and angle entries (required), and
  optionally the patches with `t = 0` and `t = 1` and two tolerances:

  ```c++
  method      analyticLand2015;
  rShortEndo  0.007;            // the values of the benchmark
  rShortEpi   0.010;
  rLongEndo   0.017;
  rLongEpi    0.020;
  alphaEndo   90;
  alphaEpi    -90;

  endocardialPatch            inside;     // default
  epicardialPatch             outside;    // default
  ellipsoidBracketTolerance   1e-10;      // default; not negative
  axisTolerance               1e-12;      // default, in m; not negative
  ```

  The radii must be positive, with the epicardial ones larger than the
  endocardial ones, and the two patches must differ. Points outside the wall
  by no more than `ellipsoidBracketTolerance` (in units of the ellipsoid
  equation) are clamped to the nearer surface; points further out are an
  error. Within `axisTolerance` of the long axis, where the direction is
  singular, the fibre is the sign-aligned average of its neighbours.

- **Example of usage**

  ```bash
  setFibreField
  ```

  See the `LandEtAl2015/problem3` (`rossiLassila`; `analyticLand2015` with
  `./Allrun petscSnesPressure`) and `ArosticaEtAl2025/benchmark1`
  (`ellipsoid`) tutorials.

---

## `splitPatch`

- **Utility purpose** Splits a patch into two patches by putting faces in the
  given bounding box in a new patch.

- **Arguments** None

- **Options/parameters**

  `-overwrite` overwrite the original mesh when storing mesh after patch
  splitting.

- **Dictionary**

  ```c++
  patchToSplitName    Top;

  newPatchName        TopNew;

  boundBoxes
  (
      (0 0 0.01) (1 1 1)
  );
  ```

  - `patchToSplitName` is a name of the patch to be split;
  - `newPatchName`is the name of the splitted patch part;
  - `boundBoxes` is list of bounding boxes; each defined with two vectors:
    `(xmin ymin zmin)` and `(xmax ymax zmax)`. Boundary patch faces inside this
    bounding box will be put in a new patch.
    _Note:_ The face's centre point is tested to see if it is inside the
    bounding boxes!

- **Example of usage**

  ```bash
  splitPatch
  ```

![splitPatch: top patch before and after split](./images/splitPatch.png)
**splitPatch: top patch before and after split**

  ```note
  The mesh with the new patch is stored in a new time-step directory (`1` for
  example) and should be moved to the `constant` before running the simulation.
  Alternatively, the `-overwrite` option can be used to overwrite the original
  mesh.
  ```

---

## `stabilisationFourierCheck`

- **Utility purpose** Verifies the runtime-selected pressure-stabilisation
  models against independent analytical Fourier symbols, with and without
  spectral normalisation (`spectralNormalisation`, `referenceNyquistDirections`).

- **Utility description** On a uniform, axis-aligned periodic Cartesian mesh
  (cyclic and empty patches only), each model in
  `system/stabilisationFourierCheckDict` is applied, through the calls a solid
  model makes, to discrete Fourier modes of the pressure. The measured
  eigenvalues are compared with the analytical symbols of `fourierSymbols.H`;
  equivalent model pairs, constant-gamma linearity and the rejection of
  invalid configurations are also checked. Supported models: `laplacian`,
  `JamesonSchmidtTurkel`, `generalisedEvenOrderLaplacian` with
  m = `laplacianPower` = 0, 1 and 2 (counted from zero),
  `diffStencilLaplacian` and `RhieChow`. Results are written as CSV files to
  `postProcessing/stabilisationFourierCheck`, and the utility exits nonzero if
  a check fails.

- **Options** `-dict <name>` (default `stabilisationFourierCheckDict`),
  `-symbolSweep` (write analytical cuts and 2-D maps), `-writeFields` (also
  write the pressure mode and the stabilisation response of every checked
  mode and model), `-constructOnly` (construct the models and exit, for
  rejection tests) and `-gammaLinearityCheck <scalar>`.

- **Field output** With `-writeFields` and a `fieldOutput` entry, the utility
  writes only the named modes instead of running the checks: each pressure
  mode, `fourierP_<mode>`, and the response S(p) of each model to it,
  `fourierS_<model>_<mode>`, to inspect the spatial action of a model. It
  exits nonzero if a mode is not an eigenmode of a model to `tolerance`:

  ```text
  fieldOutput
  {
      modes
      {
          nyquist         (1 1 0);    // theta/pi
      }
      pressurePrefix      fourierP;   // optional
      stabilisationPrefix fourierS;   // optional
  }
  ```

- **Tutorial** `tutorials/solids/linearElasticity/pressureStabilisationFourier`
  runs the checks, an example of the field output and the parameter
  validation, and is part of `Alltest-regression`.

---

## `updatePrestress`

- **Utility purpose** Performs one pass of the modified updated Lagrangian
  formulation for prestressing a solid model: the load is applied to the
  imaged mesh, `Fpre` is updated and the displacement reset to zero, and this
  is repeated until the imaged mesh is in equilibrium with the load. `Fpre`
  for the next pass is the deformation gradient at the latest time composed
  with the `Fpre` the run used, `FpreNew = F & Fpre`. It is written to the
  start time at full precision, the previous `Fpre` is kept as
  `FprePass<N>`, and every time directory after the start time is removed, so
  the next pass starts from zero displacement. Convergence measures
  (`mag(D)` and `mag(F - I)`), the range of `det(Fpre)` and, for laws with
  fibre or other directions, the angle `Fpre` turns them through are printed
  and appended to `prestressHistory` in the case directory. How the laws use
  `Fpre` is described in the Prestress section of
  `src/solids4FoamModels/mechanicalConstitutiveLaw/README.md`.

  Reference: Gee, M. W., Förster, C., & Wall, W. A. (2010). A computational
  strategy for prestressing patient-specific biomechanical problems under
  finite deformation. International Journal for Numerical Methods in
  Biomedical Engineering, 26(1), 52-72.

- **Arguments** None

- **Options/parameters**

  `-parallel` to update a decomposed case (uncollated only). Only the
  processor directories are updated; run `reconstructPar` before decomposing
  again.

  `-keepPasses` to keep every earlier `Fpre` as `FprePass<N>`, rather than
  only the one from before this update.

- **Example of usage**

  Run the first pass with `prestress no;` in `constant/mechanicalProperties`,
  so `Fpre` is taken to be the identity, and `prestress yes;` for every later
  pass:

  ```bash
  solids4Foam
  updatePrestress
  ```

  Each pass should be a static solve at the target load: `steadyState` for
  `ddt(D)` and `d2dt2(D)`, and `predictor no;`.

```note
Every time directory after the start time is removed. Nothing is removed
until the previous Fpre is backed up and the new one written and read back;
if that fails, the previous Fpre is restored. A case that is not steadyState,
uses a collated fileHandler, uses a law that cannot be prestressed, or whose
start-time Fpre is not the one the run used, is refused before anything is
changed.
```

---
