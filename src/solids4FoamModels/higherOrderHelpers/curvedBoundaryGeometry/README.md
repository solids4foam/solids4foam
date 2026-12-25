# Curved boundary geometry

The faces of a mesh patch are flat, so on a curved boundary the face
quadrature points of the higher-order schemes lie off the true boundary, at a
distance that is second order in the face size. The classes in this directory
describe the true geometry of the curved patches, so that the schemes can use
the true boundary. No solver uses them yet.

## The dictionary

The geometry is given in the optional dictionary `constant/curvedBoundaryDict`
(`constant/<region>/curvedBoundaryDict` for a mesh region), with one entry for
each curved patch:

```c++
inner
{
    type        cylinder;
    origin      (0 0 0);
    axis        (0 0 1);
    radius      0.5;
}
```

A patch that is not listed is flat, so a case without the dictionary is
unchanged. An entry that is not a patch of the mesh is an error, so that a
misspelt patch name does not leave the patch flat.

The `type` selects the geometry of the patch:

- `cylinder`: a circular cylinder in closed form, with a point `origin` on its
  axis, the direction `axis` and the `radius`.
- `analytic`: an OpenFOAM `searchableSurface`, with its type as `surface`
  (e.g. `searchableCylinder` or `searchableSphere`) followed by the entries
  of that surface. The surface must extend beyond the patch. The end caps of
  a `searchableCylinder` are part of the surface, so its end points must lie
  well outside the patch.
- `flat`: the flat faces of the patch, as for a patch that is not listed.

## What a geometry returns

A geometry (`curvedPatchGeometry`) projects a point of a flat boundary face
onto the true boundary, and returns

- the matching point of the true boundary, which is the closest one for the
  geometries above,
- the unit normal of the true boundary there, out of the domain,
- the area scale, which is the area of the true boundary for a unit area of
  the face at that point.

For a cylinder of radius $$R$$ and a face point at the distance $$\rho$$ from
the axis, the area scale is $$\cos\theta \, R/\rho$$, where $$\theta$$ is the
angle between the normal of the face and the radius. A `searchableSurface`
gives no area scale, so the `analytic` geometry differentiates the projection
in the plane of the face, with a step of one thousandth of the shortest edge
of the whole patch. The round-off error of J is about the machine precision
times the size of the coordinates over the step, so J loses accuracy on a
patch with edges that are many orders shorter than the domain.

## How it is used

- `curvedBoundaryGeometry` is the mesh object that reads the dictionary. Its
  `patchGeometries()` holds the geometry of each listed patch.
- `fvMeshQuadrature` gives the true boundary for the quadrature points of the
  boundary faces: `curvedBoundaryQuadPoints()`, `curvedBoundaryQuadNormals()`
  and `curvedBoundaryQuadWeights()`. The weights are those of the flat faces
  times the area scale. They have one row for each boundary face, and on a
  patch that is not listed they are the points and weights of the flat faces
  and the face normal.

## Mesh motion

The `cylinder` and `analytic` geometries are fixed in space, so they describe
a patch only where it was when the geometry was read. It is an error if the
points of such a patch move. The other patches of the mesh can move.

The geometry is read when it is first needed, and again after a change of the
mesh topology. A motion of the patch before either of these is not detected.

## Tests

`Test-curvedPatchGeometry` and `Test-curvedBoundaryGeometry`, in
`applications/test`, run in a case with a `constant/curvedBoundaryDict` whose
`cylinder` patches are full circular cylinders.
`applications/test/curvedBoundaryGeometry/case/regressionTest.sh` runs both on
the mesh of an annulus.
