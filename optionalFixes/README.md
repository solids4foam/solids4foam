---
sort: 1
---

# Optional fixes for the OpenFOAM installation

As described below, there are different optional fixes for OpenFOAM.org and
foam-extend; none are required for OpenFOAM.com. The replacement files are in
the `OpenFOAM-9` and `foam-extend-4.1` directories. Run `./Allcheck` (with
`export S4F_NO_FILE_FIXES=0`) to list the files that differ from your
installation, or `./Allreplace` to copy them into `$FOAM_SRC`, then rebuild the
affected libraries.

The replacement files are copies of OpenFOAM and foam-extend files and keep
their original copyright and licence headers. A "Modified by solids4foam" note
in each header describes the change.

Earlier versions also replaced the `EulerDdtScheme.C` and `backwardDdtScheme.C`
ddt schemes. These are no longer needed: the foam-extend `pimpleFluid` computes
its `ddtCorr` flux correction itself. If you replaced these files, the
foam-extend files should be restored, as the replacement `ddtCorr` does not
suit the foam-extend solvers, such as `pimpleDyMFoam`. solids4foam no longer
calls `fvc::ddtConsistentPhiCorr`, so restoring them only matters for these
foam-extend solvers. `Allcheck` no longer reports these files. For a
foam-extend installation from git, restore and rebuild them with:

```bash
cd $FOAM_SRC/finiteVolume
git checkout -- finiteVolume/ddtSchemes/EulerDdtScheme/EulerDdtScheme.C \
    finiteVolume/ddtSchemes/backwardDdtScheme/backwardDdtScheme.C
wmake libso
```

Otherwise, copy the two files from the foam-extend 4.1 sources.

The backward fix also corrected `meshPhi` for a changing time-step. Without it,
the solids4foam fluid models stop with an error if a moving mesh uses the
backward scheme with a changing time-step, so use a constant time-step or the
Euler scheme there.

## OpenFOAM.com

No fixes are needed. solids4foam v2.4 and older offered a replacement of
`backwardDdtScheme.C`. If you made this change, restore the original file. The
replacement changes the first time steps of the `backward` scheme: solid models
with the `backward` `d2dt2` scheme then give different results in the early time
steps, and the regression test of `benchmark2` in `ArosticaEtAl2025` fails. The
references of the tests are for the original file. The `BDF 2` `d2dt2` scheme
does not depend on this file.

`Allcheck` (with `export S4F_NO_FILE_FIXES=0`) prints a note if it finds the
replacement. You can also look for it with this command, which prints nothing
for the original file:

```bash
cd $FOAM_SRC/finiteVolume/finiteVolume/ddtSchemes/backwardDdtScheme
grep "oldTime().timeIndex()" backwardDdtScheme.C
```

To restore the original file, download it for your version of OpenFOAM, and
rebuild the library. If OpenFOAM is installed from packages, this needs
administrator rights; reinstalling the packages also restores the file and the
library.

```bash
cd $FOAM_SRC/finiteVolume/finiteVolume/ddtSchemes/backwardDdtScheme
URL=https://gitlab.com/openfoam/core/openfoam/-/raw
URL=$URL/OpenFOAM-$WM_PROJECT_VERSION/src/finiteVolume/finiteVolume
curl -fL -o backwardDdtScheme.C \
    $URL/ddtSchemes/backwardDdtScheme/backwardDdtScheme.C
wmake libso $FOAM_SRC/finiteVolume
```

## OpenFOAM.org

- `GeometricField.C`: this fix is required for consistent time discretisation.
  Some FSI cases may crash without this fix.

## foam-extend

The sources of foam-extend-4.1 changed after its release, but not its version
number. The `v4.1` release (October 2019, tag `v4.1`) needs one fix more than
the later builds, i.e. the `master` branch from 20 March 2020 on. `Allcheck` and
`Allreplace` examine the foam-extend source to tell them apart. To see which one
you have, look at the function `polyMesh::clearGeom()` in
`$FOAM_SRC/foam/meshes/polyMesh/polyMeshClear.C`: it calls
`meshObjectBase::allDelete` in the release, but not in later builds. If the
scripts cannot find this function, they say so and leave `meshObjectBase.H`
alone.

- `meshObjectBase.H`, for the `v4.1` release only: without this fix, cases
  with topological mesh changes can stop with a segmentation fault at the first
  change of the mesh. For example, the `crackingBeams` tutorial does. The
  release deletes all mesh objects at every such change, among them the
  `pointMesh`, which the point fields of the solid model still use.
  `pointBoundaryMesh.C` does not prevent this.

  With this fix, as with later builds, the mesh objects stay and update
  themselves after the change. The agglomeration of the `GAMG` linear solver is
  the one known exception: it stays that of the old mesh, and the solver can
  become much slower. In cases with topological mesh changes, set
  `cacheAgglomeration no;` for `GAMG`, or use another linear solver.

  Do not use this file with later builds. They do not need it for correct
  results or for the `solids4Foam` solver, and it hides faults there, as
  foam-extend then deletes no mesh object. solids4foam v2.4 asks for it with
  every build. If a later build has it, restore the foam-extend file and rebuild,
  for a foam-extend installation from git with:

  ```bash
  cd $FOAM_SRC/foam
  git checkout -- meshes/MeshObject/meshObjectBase.H
  wmake libso
  ```

  With later builds, some utilities of foam-extend itself, such as `sample`, end
  with a segmentation fault after they print `End` and write their results. The
  `Allrun` script of a tutorial that uses them then reports an error, for example
  that of `pressurisedCylinder`. If the log of the utility contains `End`, its
  results are complete and the error can be ignored.

- `pointBoundaryMesh.C`: without this fix, cases involving topological mesh
  changes will have a segmentation fault. For example, when using
  `crackerFvMesh`.

- `GeometricField.C`: this fix is required for consistent time discretisation.
  Some FSI cases may crash without this fix.
