---
sort: 1
---

# Stabilisation Models

This directory contains runtime-selectable stabilisation models used by
`solids4foam` to add artificial dissipation for suppressing grid-scale
oscillations in scalar and vector fields.

## Design Overview

The common base class is
[`stabilisationModel`](https://github.com/solids4foam/solids4foam/blob/development/src/solids4FoamModels/numerics/stabilisationModels/stabilisationModel/stabilisationModel.H).

Each concrete stabilisation model is responsible for:

- reading its configuration from a dictionary,
- computing a face-based stabilisation contribution,
- optionally providing an approximate Jacobian for implicit use.

The classes are intentionally lightweight. The current interface is based on
an explicit update step followed by read access to cached results. This lets a
solid model control when the stabilisation is recalculated and re-use the
result more than once without repeating the work.

## Runtime Selection

Models are selected from dictionary input using the standard OpenFOAM runtime
selection mechanism:

```text
stabilisation
{
    momentum
    {
        type        diffStencilLaplacian;
        scaleFactor 0.1;
    }

    pressure
    {
        type        diffStencilLaplacian;
        scaleFactor 0.1;
    }
}
```

The currently available model types in this directory are:

- `alpha`
- `diffStencilLaplacian`
- `generalisedEvenOrderLaplacian`
- `JamesonSchmidtTurkel`
- `laplacian`
- `multiple` — composite model combining two or more models (see below)
- `RhieChow` — Rhie-Chow-type stabilisation, implemented in
  [`diffStencilLaplacianStab/RhieChowStab`](https://github.com/solids4foam/solids4foam/blob/development/src/solids4FoamModels/numerics/stabilisationModels/diffStencilLaplacianStab/RhieChowStab)

## Keeping the Contributions of Earlier Time Steps

[`accumulatedStabilisation`](https://github.com/solids4foam/solids4foam/blob/development/src/solids4FoamModels/numerics/stabilisationModels/accumulatedStabilisation/accumulatedStabilisation.H)
is not one of the selectable models, and is not derived from
`stabilisationModel`. It keeps and relaxes the traction that one of them gives
for the displacement increment of each time step. The updated Lagrangian solid
model uses it if `accumulateStabilisation` is on.

## Fourier Symbols

On a uniform, orthogonal, periodic Cartesian mesh of spacing h, the Fourier
modes are eigenmodes of the Laplacian-family operators. With
`a_q = 4*sin^2(theta_q/2)` for the mode angle `theta_q` in direction q and
`A = sum_q a_q`, the eigenvalue of each operator applied to a pressure mode,
before the face weight `rAUf`, is:

<!-- markdownlint-disable MD013 -->

| Model | m | Eigenvalue | At the mode that is Nyquist in r directions |
| --- | ---: | --- | --- |
| `laplacian` | 0 | `-scaleFactor*A` | `-4*r*scaleFactor` |
| `generalisedEvenOrderLaplacian`, m >= 1 | `laplacianPower` | `-scaleFactor*A^(m+1)/h^2` | `-(4*r)^(m+1)*scaleFactor/h^2` |
| `JamesonSchmidtTurkel` | 1 | `-scaleFactor*A^2/h^2` | `-(4*r)^2*scaleFactor/h^2` |
| `diffStencilLaplacian`, `RhieChow` | — | `-scaleFactor*sum_q a_q^2/(4*h^2)` | `-4*r*scaleFactor/h^2` |

<!-- markdownlint-enable MD013 -->

The order is m = `laplacianPower`, counted from zero: m = 0 is the Laplacian,
m = 1 the bi-Laplacian and m = 2 the sixth-order operator, with m + 1
repeated Laplacian factors. `generalisedEvenOrderLaplacian` with m = 0 is the
`laplacian` model and with m = 1 the `JamesonSchmidtTurkel` model. The
`diffStencilLaplacian`/`RhieChow` symbol holds with a centred cell gradient
and linear interpolation; its shape is that of a directionally split
bi-Laplacian. `Test-stabilisationFourierCheck` and its case in
`applications/test/stabilisationFourierCheck` verify these symbols against
the implemented operators.

The table gives the operator, not the magnitude of the complete
stabilisation term in a solver residual, which is further weighted by
`rAUf`. In the mixed solid models `|rAUf|` is about `h^2/(2*nD*impK)` on a
uniform mesh in nD dimensions with implicit stiffness `impK` and no inertia.
With inertia it is smaller and depends on the time step, unless
`timeStepIndependentPressureStabilisation` is set in the solid model.
The damping of the grid-scale modes is then independent of h for every model
except m = 0, for which it is `O(h^2)` and vanishes under refinement. The
last column shows how the same `scaleFactor` gives different strengths in
different models: 4r for `diffStencilLaplacian`, 16r^2 for m = 1 and 64r^3
for m = 2, in units of `scaleFactor/h^2`.

## Usage Pattern

The intended solver-side usage is:

1. Construct the model through `stabilisationModel::New(...)`.
2. Call `updateScalar(...)` or `updateVector(...)` when the stabilisation
   needs to be refreshed.
3. Read the cached result using `faceScalar()` or `faceVector()`.
4. Optionally derive a cached cell field using `cellScalar(...)` or
   `cellVector(...)`.
5. If supported by the model, use `scalarJacobian(...)` or
   `vectorJacobian(...)` to obtain an approximate implicit contribution.

For example, in
[`linGeomTotalDispSolid.C`](https://github.com/solids4foam/solids4foam/blob/development/src/solids4FoamModels/solidModels/linGeomTotalDispSolid/linGeomTotalDispSolid.C),
the momentum stabilisation is updated before its face contribution is added to
the traction.

If `faceScalar()` or `faceVector()` is accessed before the corresponding
`update...()` call, the code intentionally aborts with a clear fatal error.
This is by design and is used to keep the interface simple.

The `cellScalar(...)` and `cellVector(...)` accessors follow the same pattern.
They build and cache a cell-centred divergence of the current face
stabilisation. If the corresponding face field has not been initialised yet,
they also abort with a clear fatal error.

The cell-field interface accepts:

```text
cellScalar(gammaPtr, rebuild)
cellVector(gammaPtr, rebuild)
```

The optional `gammaPtr` lets a solver include a face diffusivity inside the
divergence, for example `div(gamma*faceScalar*magSf)`. The optional `rebuild`
flag defaults to `false` and forces the cached cell field to be recalculated
from the current cached face field when set to `true`.

## Gradient Arguments

The `updateScalar(...)` and `updateVector(...)` functions optionally accept a
pointer to the gradient of the primary field.

This is intentionally a minimal interface. Some models need the gradient to
build the stabilisation efficiently or accurately, while others can reconstruct
what they need internally and therefore ignore the pointer.

Current expectation:

- gradient-based stencil/jump models may require `gradPtr`,
- Laplacian-like models may ignore `gradPtr`,
- callers should pass the available gradient when they already have it.

This avoids forcing more specialised interfaces for each stabilisation family.

## High-Order Residual

Models that support the high-order residual (`supportsHighOrderResidual()`
returns `true`, currently only `alpha`) also implement:

```text
updateScalarHighOrder(field, reconstruction)
updateVectorHighOrder(field, reconstruction)
```

where `reconstruction` is the `leastSquaresScheme` of the field. The caller
owns the scheme, so these work in any model, e.g. a fluid model, without a
solid model.

`updateScalar(...)` and `updateVector(...)` always compute the second-order
stabilisation from `gradPtr`; the stabilisation models do not look up the solid
model. The solid models choose between the two through
`solidModel::updateMomentumStabilisation(D, gradD)` and
`solidModel::updatePressureStabilisation(p, gradp)`, which call the high-order
version with the displacement or pressure least-squares scheme when
`highOrderResidual` is on and the model supports it, and the second-order
version otherwise.

## Jacobian Caching

Some models provide an approximate Jacobian through `scalarJacobian(...)` or
`vectorJacobian(...)`. These matrices are cached internally after first
construction.

The Jacobian interface also accepts an optional `rebuild` flag:

```text
scalarJacobian(field, gammaPtr, rebuild)
vectorJacobian(field, gammaPtr, rebuild)
```

The optional `scaleFactorJacobian` entry defaults to `1.0`, not to the
explicit stabilisation `scaleFactor`. This lets the approximate Jacobian act
as an independently tuned implicit contribution when needed.

The default is `false`, which preserves the existing behaviour and reuses the
cached matrix. If a solver needs the approximate Jacobian to be reconstructed
because the relevant coefficients or matrix structure have changed, it can pass
`true`.

For the current development work, the solid-model call sites are left on the
default behaviour, so no existing solver logic changes.

## Combining Multiple Models

The `multiple` type combines two or more stabilisation models at run time. Their
face contributions are summed and an optional outer `scaleFactor` (defaults to
`1.0`) is applied to the total. The Jacobian is delegated to a single
user-nominated sub-model.

```text
stabilisation
{
    momentum
    {
        type            multiple;
        // scaleFactor 1.0;  // optional outer scale; defaults to 1.0
        models          ( stab1  stab2 );
        jacobianModel   stab1;

        stab1
        {
            type        laplacian;
            scaleFactor 0.1;
        }

        stab2
        {
            type        diffStencilLaplacian;
            scaleFactor 0.05;
        }
    }
}
```

Each entry in `models` must correspond to a named sub-dictionary in the same
dictionary. The `jacobianModel` entry names whichever sub-model provides the
Jacobian (it must be one of the entries in `models`).

The `highOrderResidual` option is allowed with `multiple` only if every
sub-model returns `true` from `supportsHighOrderResidual()`. Currently only the
`alpha` model satisfies this requirement. The high-order updates of `multiple` call
the high-order updates of every sub-model.

## Notes For Extension

When adding a new stabilisation model:

- derive from `stabilisationModel`,
- add `TypeName("...")` in the header,
- register with `addToRunTimeSelectionTable(...)` in the source,
- add the source to the relevant build lists,
- keep the interface consistent with the existing `update...()` and cached
  accessor pattern unless there is a strong reason to change the framework,
- if the new model is compatible with `highOrderResidual` calculation, override
  `supportsHighOrderResidual()` to return `true` and implement
  `updateScalarHighOrder(...)` and `updateVectorHighOrder(...)`.

The current framework is being validated first with
`linGeomTotalDispSolid`. Wider adoption across the other solid models can
follow once the design settles.
