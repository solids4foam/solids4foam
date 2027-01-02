---
sort: 18
---

# linGeomVelocitySolid

The velocity-based linear-geometry solid model. The runtime type is:

```text
linearGeometryVelocity
```

It is `nonLinearGeometryTotalLagrangianVelocity` with the small-strain stress
applied on the undeformed faces. Its time integration, options, required
schemes, fields, boundary conditions and restart are described in
[nonLinGeomTotalLagVelocitySolid](../nonLinGeomTotalLagVelocitySolid/README.md),
with two differences:

- `highOrderResidual` is not available, and stops the run if set;
- `tractionPatchSurfaceGradient` has no effect.

Minimal `constant/solidProperties`:

```text
solidModel     linearGeometryVelocity;

linearGeometryVelocityCoeffs
{
    solutionAlgorithm   PETScSNES;
}
```
