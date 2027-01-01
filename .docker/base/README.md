# Base Docker images

The solids4foam CI workflows and release images (`.docker/Dockerfile.*`) are
built on base images that hold OpenFOAM and, optionally, PETSc and Gmsh. This
folder holds the Dockerfiles of these base images.

## Images built by the workflow

The OpenFOAM images are on Ubuntu 24.04, and the foam-extend image is on Ubuntu
20.04.

- `Dockerfile.openfoamv2612-ubuntu24.04`: OpenFOAM-v2612 on Ubuntu 24.04,
  published as `philippic/openfoam-v2612:ubuntu-24.04`. It compiles OpenFOAM
  from the release source, as there are no v2612 Debian packages, with the
  layout, options and system libraries of the packages.
- `Dockerfile.openfoamv2606-ubuntu24.04`: OpenFOAM-v2606 on Ubuntu 24.04,
  published as `philippic/openfoam-v2606:ubuntu-24.04`. It compiles OpenFOAM
  from the release source in the same way, as the v2606 Debian packages hold
  a release candidate, not the release.
- `Dockerfile.openfoamv2512-ubuntu24.04`: OpenFOAM-v2512 on Ubuntu 24.04,
  installed from the OpenCFD packages, published as
  `philippic/openfoam-v2512:ubuntu-24.04`.
- `Dockerfile.foamextend41-upstream-ubuntu20.04`: a later commit of the
  foam-extend-4.1 repository, `70b064d0f`, published as
  `philippic/foam-extend-4.1-upstream:ubuntu-20.04`. See
  [below](#the-two-foam-extend-images).
- `Dockerfile.petsc`: adds PETSc with MUMPS and HYPRE, without OpenMP and with
  the system OpenBLAS, published with the tag suffix
  `-petsc-no-openmp-system-blas`.
- `Dockerfile.gmsh`: adds Gmsh, for the regression tests, and `unzip`, for the
  tutorials that download their meshes, published with the tag suffix
  `-petsc-no-openmp-system-blas-gmsh`.

Each layer is built on the previous one, given as the `BASE` build argument,
here for v2512:

```bash
cd .docker/base
docker build -t philippic/openfoam-v2512:ubuntu-24.04 \
    -f Dockerfile.openfoamv2512-ubuntu24.04 .
docker build --build-arg BASE=philippic/openfoam-v2512:ubuntu-24.04 \
    -t philippic/openfoam-v2512:ubuntu-24.04-petsc-no-openmp-system-blas \
    -f Dockerfile.petsc .
BASE=philippic/openfoam-v2512:ubuntu-24.04-petsc-no-openmp-system-blas
docker build --build-arg BASE="${BASE}" \
    -t "${BASE}-gmsh" \
    -f Dockerfile.gmsh .
```

The Dockerfiles also build on arm64, for local use. There, Gmsh is the one of
the distribution, as its website has Linux binaries for amd64 only.

The `docker-base-images.yml` workflow does the same. It runs on pull requests
that change this folder, to check that the images still build, and pushes them
to Docker Hub when it is run manually with `push` ticked. The v2612 and v2606
images take about 3.5 hours each to compile, and the foam-extend image takes
hours too, so they are built by manual runs only: check a change to their
Dockerfiles, or to the layers on top of them, with a manual run on the branch.

The workflow also adds the Gmsh layer to the published PETSc images of v2412 and
v2312, whose other layers it does not build (see
[below](#images-of-the-older-openfoam-versions)). With `gmsh_only` ticked, it
does the same for the version that is selected, which takes minutes, e.g. after a
change of `Dockerfile.gmsh`:

```bash
gh workflow run docker-base-images.yml --ref development \
    -f version=v2606 -f gmsh_only=true -f push=true
```

This replaces the published image with Gmsh, whose system libraries can then be
newer: run the regression tests with it afterwards.

The CI tests these versions as follows; `buildAndTest.yml` and
`buildAndRegressionTest.yml` list the jobs:

| Version | PRs into `development` | PRs into `master`, manual runs |
|---|---|---|
| v2612 | yes | yes |
| v2606 | with the label `test-openfoamv2606` | yes |
| v2512 | with the label `test-openfoamv2512` | yes |

The regression tests run on pull requests with v2612, OpenFOAM-9 and
foam-extend-4.1. To run them with every supported version, before a release:

```bash
gh workflow run buildAndRegressionTest.yml --ref development \
    -f versions="all supported versions"
```

### The two foam-extend images

The tests on every pull request use the image of the `v4.1` release of October
2019, with changes to its source (see below). One of them, in
`meshObjectBase.H`, keeps foam-extend from deleting its mesh objects, so tests
with this image cannot show a fault in their deletion.

The `foam-extend-4.1-upstream` image has the source that a user gets with
`git clone`: the head of the `master` branch, which has not changed since July
2021. Only the two files that `optionalFixes` asks such a user to replace are
changed, by `patches/foam-extend-4.1-upstream.patch`. If these files change in
`optionalFixes`, change the patch and rebuild the image. The system, the
compiler and the ThirdParty packages are those of the other image.

Its regression job is started by hand only, before a release or to check a
change that depends on the foam-extend source:

```bash
gh workflow run buildAndRegressionTest.yml --ref development \
    -f versions=foam-extend-4.1-upstream
```

The job fails if a test fails, and also if a program ends with a non-zero exit
code in a test that passes. The expected failures, with their reason, are listed
in `.github/scripts/checkFoamExtendUpstream.sh`, which warns if one of them
passes.

## Images of the older OpenFOAM versions

The base images of the older versions are on Ubuntu 22.04 or 20.04. Their
Dockerfiles are kept here so that it is clear what the images hold, and so that
they can be rebuilt. No workflow builds or publishes them, except the Gmsh layer
of v2412 and v2312, which `docker-base-images.yml` builds.

- `Dockerfile.openfoamv2412-ubuntu22.04`: OpenFOAM-v2412, published as
  `philippic/openfoam-v2412:ubuntu-22.04`.
- `Dockerfile.openfoam9-ubuntu20.04`: OpenFOAM-9, published as
  `philippic/openfoam-9-ubuntu20.04:latest`.
- `Dockerfile.foamextend41-ubuntu20.04`: foam-extend-4.1, published as
  `philippic/foam-extend-4.1-ubuntu20.04:latest`.
- `Dockerfile.foamextend41-systemopenmpi`: rebuilds foam-extend-4.1 with the
  OpenMPI of Ubuntu, which PETSc also uses. It is only needed below the PETSc
  layer.

OpenFOAM-v2312 has no Dockerfile of its own: its PETSc image is built on
`opencfd/openfoam-dev:2312`.

`Dockerfile.petsc` adds PETSc to each of them. The published images are:

- `philippic/openfoam-v2412:ubuntu-22.04-petsc-no-openmp-system-blas`
- `philippic/openfoam-v2312:ubuntu-22.04-petsc-no-openmp-system-blas`
- `philippic/openfoam-9:ubuntu20.04-petsc-no-openmp-system-blas`
- `philippic/foam-extend-4.1:ubuntu20.04-petsc-no-openmp-system-blas`

They are also published with Gmsh, with `-gmsh` added to the tag. The
foam-extend images run as `dockeruser`, which the PETSc and Gmsh layers need
to know:

```bash
cd .docker/base
TAG=philippic/foam-extend-4.1:ubuntu20.04-petsc-no-openmp-system-blas
docker build -t philippic/foam-extend-4.1-ubuntu20.04:latest \
    -f Dockerfile.foamextend41-ubuntu20.04 .
docker build -t foam-extend-4.1-systemopenmpi \
    -f Dockerfile.foamextend41-systemopenmpi .
docker build --build-arg BASE=foam-extend-4.1-systemopenmpi \
    --build-arg FINAL_USER=dockeruser -t "${TAG}" -f Dockerfile.petsc .
docker build --build-arg BASE="${TAG}" \
    --build-arg FINAL_USER=dockeruser -t "${TAG}-gmsh" -f Dockerfile.gmsh .
```

The OpenFOAM-9 and foam-extend-4.1 images change the OpenFOAM source with the
files in `patches`. These hold the fixes in `optionalFixes`, and two changes
that solids4foam does not need: `backwardDdtScheme.C` for OpenFOAM-9 and
`EulerDdtScheme.C` for foam-extend-4.1. They are kept because the published
images, with which the regression tests run, contain them.

The foam-extend-4.1 images hold the `v4.1` release (October 2019), which needs
the `meshObjectBase.H` fix. With this fix, no mesh object is deleted, so tests
with these images do not show faults in the deletion of mesh objects, which can
occur with later foam-extend-4.1 builds.

A rebuilt image can give slightly different results, for example with newer
system packages. Run the regression tests with it before publishing it under
an existing tag.
