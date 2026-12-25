# highOrderPatchRemap checks

`Test-highOrderPatchRemap` checks the high-order conservative face remap of
`src/solids4FoamModels/numerics/highOrderPatchRemap`, which the
`highOrderAMI` interface transfer method uses, on generated non-matching
patches. No mesh is needed: `regressionTest.sh` runs the application in an
empty directory.

The following are checked:

1. A 2-D interface (faces extruded along z), a sine-perturbed source to a
   uniform target: polynomials of degree up to the requested order (0 to 3)
   are transferred exactly, and the integral is conserved.
2. On the 2-D interface, the convergence order of the transferred face
   averages of smooth fields is at least the order plus 0.7 between the two
   finest meshes. Order 0 is the face-area weighted transfer and is first
   order.
3. A planar 3-D interface whose source faces are triangles and
   quadrilaterals on perturbed nodes: exact polynomial transfer,
   conservation and convergence order, as on the 2-D interface.
4. Invalid interfaces are reported: target faces that are only partly
   covered, and source and target faces whose normals differ.
5. A small normal offset between the two patches is tolerated.
6. On an L-shaped interface, no stencil contains faces of both legs.

The remap is built for OpenFOAM.com only, so the check is skipped on the
other forks.
