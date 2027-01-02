# `pointLeastSquares`

Point-value least-squares reconstruction with one polynomial per cell,
selected with `type pointLeastSquares;` in the `displacement` (or `pressure`)
sub-dictionary of `highOrderCoeffs`. It is unrelated to the OpenFOAM
`leastSquares` gradient scheme.

## What is stored and what is reconstructed

The stored cell unknown $$u_P$$ is the field value at the cell centre. For every
cell one polynomial of order $$p$$ (1, 2 or 3), centred at the cell centre and
with its constant fixed to $$u_P$$, is fitted by weighted least squares to the
point values of the stencil cells:

$$
u_P^R(\boldsymbol{x})=u_P
+\sum_{1\le|\alpha|\le p}\frac{\partial^{\alpha}u_P}{\alpha!}
\,\boldsymbol{r}^{\alpha},
\qquad
\boldsymbol{r}=\boldsymbol{x}-\boldsymbol{x}_P,
$$

so that $$u_P^R(\boldsymbol{x}_P)=u_P$$. Each stencil cell $$N$$ supplies one
equation $$u_N-u_P=\sum_\alpha \boldsymbol{d}_{PN}^{\alpha}/\alpha!\;
\partial^\alpha u_P$$. The cell polynomial is then reused for values and
derivatives at the cell centre, the face centres, the face quadrature points
and arbitrary points.

This differs from

- `movingLeastSquares`, which fits a new polynomial at every evaluation point
  and does not fix the constant to the cell value, and
- `kExactLeastSquares`, whose stored values are cell averages and whose basis
  monomials are volume-averaged and corrected with the cell moments.

## Relation to `kExactLeastSquares`

`pointLeastSquares` is the k-exact formulation with every positive-order central
cell moment set to zero: the averaged monomial of a neighbour reduces to the
point monomial $$\boldsymbol{d}_{PN}^{\alpha}$$, the owner-cell averages of the
non-constant terms vanish, the mirrored observations on symmetry patches
become monomials of the mirrored offset, the prescribed-value boundary
observation $$u_b(\boldsymbol{x}_q)-u_P$$ loses its moment term, and the value
coefficients at a point lose the derivative-moment contractions. No cell
moments are computed or exchanged. Everything else, from the stencils and
weights to the face-gradient coefficients, the boundary treatment and the
processor communication, is the shared implementation in `cellLeastSquares`,
documented function by function in
[`../kExactLeastSquares/README.md`](../kExactLeastSquares/README.md).

## Dictionary entries

The entries are those of `kExactLeastSquares`:

```text
displacement
{
    type                  pointLeastSquares;
    polynomialOrder       3;
    cellStencilExtraCells 15;   // faceStencilExtraCells is accepted as well
    weightFunctionCoeffs
    {
        type radiallySymmetricExponential;
        k    6;
    }
    calcConditionNumber   false;
}
```

`haloDepthScale` (default `2.5*polynomialOrder`) controls the parallel halo
depth of the stencil, as for the other schemes. It sets only how far out the
first candidates are exchanged: the stencil itself is the serial one, walked
through cell neighbours across processor faces, and the candidates are
exchanged further out when a walk needs them.

Two more optional entries, common to all the schemes, control the choice of
the stencil cells. They apply to every stencil, including both sides of a
material interface:

- `stencilOverSampleFactor` (default `1.5`, at least `1`): the layers of cell
  neighbours around a face are collected until there are this many times the
  stencil size of candidates, and the nearest of these are kept.
- `stencilDistanceTolerance` (default `1e-8`, greater than zero): relative
  tolerance on the squared distance within which cells count as equally
  distant. A stencil is enlarged by the cells as distant as its last one,
  which keeps it symmetric on regular meshes.

The optional `adaptiveStencilCoeffs` dictionary, also common to all the
schemes, enlarges only the stencils with a poor condition number estimate.
See [`../adaptiveStencil/README.md`](../adaptiveStencil/README.md).

## Representation query

Code outside the reconstruction classes asks
`leastSquaresScheme::cellAverageUnknowns()` whether a scheme stores cell
averages; `pointLeastSquares` and `movingLeastSquares` return `false`,
`kExactLeastSquares` returns `true`. The tutorial analytical-solution function
objects and `Test-highOrderGrad` use this to compare against point values or
cell averages of the exact solution.

## Transient terms

The momentum balance of a cell holds cell averages. In the solid models'
high-order residual, the inertia and damping terms are therefore the cell
averages of the reconstructed acceleration and velocity,
`leastSquaresScheme::cellAverageValues()` of the `d2dt2Schemes` and
`ddtSchemes` derivatives of the cell values. Both the time scheme and the cell
average are weighted sums with constant weights, so on a fixed mesh this
equals the time scheme applied to the cell averages of the displacement, for
any scheme. The derivatives at the cell centres would limit the transient
terms to second order in space. For `kExactLeastSquares`, whose unknowns are
cell averages, the derivatives are used as they are.

The approximate Jacobian (the preconditioner) holds the averaging weights
only with `highOrderJacobian true`, in the `linearGeometryTotalDisplacement`
and `nonLinearGeometryTotalLagrangianTotalDisplacement` models: the weights
extend over the reconstruction stencil, which that matrix already covers.
With `highOrderJacobian false`, and in the
`nonLinearGeometryUpdatedLagrangian` model, it keeps the diagonal mass
matrix, which slows the Krylov convergence at small time steps but does not
change the converged solution.
