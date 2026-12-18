# Base Docker images

The solids4foam CI workflows and release images (`.docker/Dockerfile.*`) are
built on base images that hold OpenFOAM and, optionally, PETSc and Gmsh. This
folder holds the Dockerfiles of the base images that are built on Ubuntu 24.04.

- `Dockerfile.openfoamv2612-ubuntu24.04`: OpenFOAM-v2612 on Ubuntu 24.04,
  published as `philippic/openfoam-v2612:ubuntu-24.04`. It compiles OpenFOAM
  from the release source, as there are no v2612 Debian packages, with the
  layout, options and system libraries of the packages.
- `Dockerfile.openfoamv2512-ubuntu24.04`: OpenFOAM-v2512 on Ubuntu 24.04,
  installed from the OpenCFD packages, published as
  `philippic/openfoam-v2512:ubuntu-24.04`.
- `Dockerfile.petsc`: adds PETSc with MUMPS and HYPRE, without OpenMP and with
  the system OpenBLAS, published with the tag suffix
  `-petsc-no-openmp-system-blas`.
- `Dockerfile.gmsh`: adds Gmsh, for the regression tests, published with the
  tag suffix `-petsc-no-openmp-system-blas-gmsh`.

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
to Docker Hub when it is run manually with `push` ticked. The v2612 image takes
about 3.5 hours to compile, so it is built by manual runs only: check a change
to its Dockerfile, or to the layers on top of it, with a manual run on the
branch.

The base images of the older OpenFOAM versions (v2412, v2312, OpenFOAM-9 and
foam-extend-4.1) are still on Ubuntu 22.04 or 20.04 and are not yet built from
this folder.
