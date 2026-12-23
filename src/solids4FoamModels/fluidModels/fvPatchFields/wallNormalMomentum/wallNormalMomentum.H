/*---------------------------------------------------------------------------*\
License
    This file is part of solids4foam.

    solids4foam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.

    solids4foam is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with solids4foam.  If not, see <http://www.gnu.org/licenses/>.

Namespace
    Foam::wallNormalMomentum

Description
    The viscous and source terms of the wall-normal momentum equation,
    shared by the wall pressure conditions movingWallPressure and
    elasticWallPressure and by the wall pressure gradient of newtonIcoFluid
    (momentumBalanceWallPressure).

    At a no-slip wall the convective term vanishes, so the normal momentum
    equation gives

        n & grad(p) = n & (viscous term + source - a)

    with the viscous term of the incompressible momentum equation

        div(nuEff*(grad(U) + T(grad(U))))
      = -nuEff*curl(curl(U)) + 2*symm(grad(U)) & grad(nuEff)

    for a divergence-free velocity. The viscous term is evaluated at the wall
    faces, not in the cells next to the wall: the finite volume Laplacian of
    a wall cell uses the one-sided wall snGrad, so its normal component has
    an O(1) truncation error (and on a non-orthogonal moving wall an
    O(1/h) one), which makes the wall pressure p_P + g/deltaCoeffs at best
    first-order accurate. At the wall face, by Stokes' theorem,

        n & curl(omega) = (1/|Sf|) * (circulation of omega round the face)

    with omega = curl(U) the vorticity, which needs only the derivatives of
    omega along the wall. The face vorticity comes from the velocity
    gradient at the face: the surface gradient grad_s(U_w) of the wall
    velocity, and the normal derivative

        (U_w - U_P - (k & grad_s(U_w)))/(n & d)

    with d the vector from the cell centre to the face centre and
    k = d - (n & d)*n. Only wall values and the wall-cell velocity are used,
    so the evaluation does not depend on the gradient scheme.

    The values of U_w and omega at the patch points are those of the
    least-squares linear fit to the faces that share the point, synchronised
    across processor and cyclic boundaries. At the points on the edge of the
    patch, where it meets another patch (other than a processor, cyclic,
    empty or wedge patch: e.g. a cyclicAMI or GGI patch, across which the
    point values are not synchronised, is an edge), they are the average
    over the adjacent faces of the face value and the value of the face
    mirrored through the point, from a quadratic fit to the faces within two
    rings, which keeps the error of the point values smooth up to the edge.
    The edge points are found on any decomposition, also where the faces of
    the two patches at a point are on different processors. Wall faces
    whose normals are more than 45 degrees apart (the criterion of the
    newtonIcoFluid wall fits) are not fitted together:
    the quadratic fits leave out such faces, and at a point on a sharp edge
    of the patch (e.g. a corner of the Turek-Hron flag) each face takes the
    value from the quadratic fits of the faces on its own side of the edge,
    so that the point has one value per side. Mixing the two sides would
    give an O(1/h) error on the faces next to the edge. Where the faces
    do not determine a quadratic fit, e.g. across a strip that is two faces
    wide between two sharp edges, its coefficients would depend on the
    distortion of the faces only, and make the term arbitrarily sensitive to
    the velocity. The fit is therefore filtered by the sum of the magnitudes
    of the coefficients of its estimates: it is used as it is up to a sum of
    16, that at a corner from which the faces halve in size in both
    directions (7 for faces of one size), and is replaced smoothly, up to a
    sum of 32, by the fit with damped second derivatives, which is still
    exact for a linear field, or, where the faces do not determine a linear
    field either, by a fit along the strip. The term does not depend on the
    order of the points of the faces, and for given stencils it varies
    continuously as the wall moves, but the stencils and the sharp edges
    change when the angle between two faces passes 45 degrees. The debug
    switch wallNormalMomentumFitGeometry prints the number of filtered fits
    and the largest coefficient sums each time the wall moves. On faces with
    filtered fits the term is not first-order accurate.

    On axisymmetric (wedge) meshes the point values on a wedge plane are
    rotated to that plane, and those on the axis keep their axial component
    only. The surface gradient of a face is that of the Gauss theorem with the
    point values.

    On a patch with faces on more than one processor and with edge or
    sharp-edge points, the quadratic fits and the values on each side of a
    sharp edge use the faces of the whole patch, gathered on every processor
    (globalPolyPatch, as the newtonIcoFluid wall fits), so that the term
    does not depend on the decomposition, apart from round-off. The global
    patch is gathered when the topology of the patch changes, with the points
    of the processors merged by their coordinates, which must therefore agree
    exactly.

    The geometry of the fits (edge and sharp-edge points, linear-fit
    matrices, the quadratic fits of the faces that each processor uses and
    the global patch) is stored on the mesh and recalculated only when the
    points of the patch move or its topology changes on any processor, so
    that repeated evaluations on a fixed mesh (e.g. the pressure correctors,
    or the residual evaluations of newtonIcoFluid) only apply the fits to the
    new values. When the points move, the points of the processors are
    merged again: if the number of global points or their addressing
    changes, the patch is gathered again, and otherwise only its points are
    updated.

    On any decomposition, the quadratic-fit stencils and the values on each
    side of a sharp edge do not cross cyclic boundaries; the means at the
    edge points are synchronised across them.

    On smooth meshes, also with curved and non-orthogonal walls, and at
    convex sharp edges, the prescribed gradient is then first-order accurate
    up to the edges of the patch, and the pressure increment g/deltaCoeffs
    across the wall cell second order. The wall pressure itself also depends
    on the treatment of the tangential offset k of the wall-cell centre
    (k & grad(p)), which the conditions do not include, so on
    non-orthogonal meshes it is not second-order accurate. At a re-entrant
    corner the exact pressure gradient is singular and no evaluation
    converges there pointwise.

    For a uniform viscosity the term is -nuEff*n & curl(omega). nuEff is the
    wall value of the fluid's turbulence (momentum transport) model; its
    gradient, if it is not uniform, is the Gauss linear gradient in the wall
    cells. nuEff gives the stress of laminar flow and of linear
    eddy-viscosity models; for other models, e.g. Reynolds-stress or
    nonlinear eddy-viscosity models, the term is an approximation. So it is
    with wall functions, whose wall nut is set to give the wall shear
    stress, not the viscosity at the wall: both the wall nuEff and the
    gradient of nuEff in the wall cells then come from it.

    On OpenFOAM.com the source term is the momentum source of the fvOptions
    (e.g. a body force) in the cells next to the wall. The fvModels of
    OpenFOAM.org are not included, nor are momentum sources that the solver
    adds itself, e.g. the Boussinesq buoyancy of pimpleFluid with the energy
    equation.

    With a registered rho field (variable density, e.g. interFluid) the
    viscous term is that of rho*nuEff, divided by rho, and the fvOptions,
    which these solvers do not apply to the momentum equation, are not
    included. On OpenFOAM.org and foam-extend, whose interFluid does not add
    the corresponding interface flux, the terms are omitted (zero) for
    variable density.

    The evaluation communicates across processor boundaries: all processors
    must call it together, for the same patch.

SourceFiles
    wallNormalMomentum.C

\*---------------------------------------------------------------------------*/

#ifndef wallNormalMomentum_H
#define wallNormalMomentum_H

#include "volFields.H"
#include "fvPatch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace wallNormalMomentum
{

//- Return the normal component of the viscous and source terms of the
//  momentum equation of the velocity field UName at the faces of the
//  no-slip patch, per unit mass (acceleration)
tmp<scalarField> patchNormal
(
    const fvPatch& patch,
    const word& UName
);

//- Return n & div(mu*(grad(U) + T(grad(U)))) at the faces of a patch where
//  U is the velocity of a no-slip wall, evaluated at the faces; mu is the
//  (kinematic or dynamic) viscosity
tmp<scalarField> faceViscousNormal
(
    const fvPatch& patch,
    const volVectorField& U,
    const volScalarField& mu
);

} // End namespace wallNormalMomentum

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
