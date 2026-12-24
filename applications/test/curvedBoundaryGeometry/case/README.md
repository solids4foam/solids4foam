# Curved boundary geometry

`Test-curvedPatchGeometry` and `Test-curvedBoundaryGeometry` check the curved
boundary geometry of
`src/solids4FoamModels/higherOrderHelpers/curvedBoundaryGeometry` on the mesh
of the annulus `0.5 < r < 1`, with 80 flat faces on each wall.
`constant/curvedBoundaryDict` gives the inner wall as a `cylinder` and the
outer wall as an `analytic` surface, a `searchableCylinder`.

`Test-curvedPatchGeometry` checks the geometry of a patch at every face
quadrature point of the two walls:

1. The `flat` geometry returns the point itself, the normal of the face and
   an area scale of one.
2. The `cylinder` geometry returns a point on the cylinder, on the radius
   through the face point, with a unit normal along that radius and out of
   the domain.
3. The sum of weight times area scale is the area of the cylinder, with an
   error of at most 5% of that of the flat faces, and the sum of weight times
   area scale times normal is zero.
4. The `analytic` geometry of the same cylinder returns the same points and
   normals to round-off, and the same area scale to `1e-6`.
5. The `analytic` geometry of a sphere agrees with the closed form in the
   same way, at points inside and outside the sphere.

`Test-curvedBoundaryGeometry` checks the mesh object and the accessors of
`fvMeshQuadrature`:

1. The listed patches, and no others, have a geometry of the listed type.
2. The curved boundary quadrature has a row for every boundary face. It is
   that of the flat faces on the patches without a geometry and the
   projection by the geometry on the others, also after
   `fvMeshQuadrature::clear()`.
3. Moving the points of a patch whose geometry is fixed in space stops with
   an error. Moving the other points does not.
4. An entry that is not a patch of the mesh stops with an error, and so does
   a patch entry that is not a dictionary.

Run it with:

```bash
./regressionTest.sh
```

It runs both applications in a copy of the case under `regressionTests` and
fails if a check fails or is skipped. `./Allclean` removes the copy.
