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

\*---------------------------------------------------------------------------*/

#include "hofvc.H"
#include "lookupSolidModel.H"
#include "leastSquaresScheme.H"
#include "compatibilityFunctions.H"
#include "fvcDdt.H"
#ifdef OPENFOAM_ORG
    #include "fvSchemes.H"
#endif


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

using namespace Foam;

void hofvc::fGrad
(
    const leastSquaresScheme& ls,
    const volVectorField& vf,
    CompactListList<tensor>& gradQuad
)
{
    ls.fGrad(vf, gradQuad);
}


void hofvc::fGrad
(
    const volVectorField& D,
    CompactListList<tensor>& gradDQuad
 )
{
    const solidModel& solMod = lookupSolidModel(D.mesh());

    fGrad(solMod.displacementLeastSquares(), D, gradDQuad);
}


tmp<surfaceVectorField> hofvc::surfaceIntegrate
(
    const leastSquaresScheme& ls,
    const CompactListList<symmTensor>& quadSigma,
    const fvMesh& mesh,
    const dimensionSet& dims
)
{
    tmp<surfaceVectorField> tsf
    (
        new surfaceVectorField
        (
            IOobject
            (
                "surfaceIntegrate(sigma)",
                 mesh.time().timeName(),
                 mesh,
                 IOobject::NO_READ,
                 IOobject::NO_WRITE
            ),
            mesh,
            dimensionedVector("0", dims, vector::zero)
        )
    );

    surfaceVectorField& tf = tmpRef(tsf);

    const vectorField normal(mesh.faceAreas()/mag(mesh.faceAreas()));
    const surfaceScalarField& magSf = mesh.magSf();
    // Reference to integration weights
    auto& quadW = compactListListCRef(ls.quadrature().faceQuadWeights());
    auto& quadSigmaRef = compactListListCRef(quadSigma);

    forAll(tf, faceI)
    {
        // Sigma at the quadrature points on the face
        const UList<symmTensor>& faceQuadStress = quadSigmaRef[faceI];

        const vector& faceNormal = normal[faceI];

        forAll(faceQuadStress, pI)
        {
            // Add traction contribution of this quadrature point
            tf[faceI] += faceNormal & (faceQuadStress[pI] * quadW[faceI][pI]);
        }
        // We use physical weights so we need to divide with area to get
        // traction
        tf[faceI] *= (1.0/magSf[faceI]);
    }

    forAll(tf.boundaryField(), patchI)
    {
        vectorField& tfPatch = boundaryFieldRef(tf)[patchI];
        forAll(tfPatch, faceI)
        {
            const label globalFaceID =
                mesh.boundaryMesh()[patchI].start() + faceI;

            // Sigma at the Gauss quadrature points on the face
            const UList<symmTensor>& faceQuadStress =
                quadSigmaRef[globalFaceID];

            const vector& faceNormal =  normal[globalFaceID];

            forAll(faceQuadStress, pI)
            {
                // Add traction contribution of this quadrature point
                tfPatch[faceI] +=
                    faceNormal & (faceQuadStress[pI] * quadW[globalFaceID][pI]);
            }

            tfPatch[faceI] *= (1.0/magSf.boundaryField()[patchI][faceI]);
        }
    }

    return tsf;
};


tmp<surfaceVectorField> hofvc::surfaceIntegrate
(
    const CompactListList<symmTensor>& quadSigma,
    const fvMesh& mesh
)
{
    const solidModel& solMod = lookupSolidModel(mesh);

    return surfaceIntegrate(solMod.displacementLeastSquares(), quadSigma, mesh);
}


tmp<surfaceVectorField> hofvc::surfaceIntegrate
(
    const leastSquaresScheme& ls,
    const CompactListList<symmTensor>& quadSigma,
    const CompactListList<tensor>& quadGradD,
    const fvMesh& mesh
)
{
    tmp<surfaceVectorField> tsf
    (
        new surfaceVectorField
        (
            IOobject
            (
                "surfaceIntegrate(P)",
                 mesh.time().timeName(),
                 mesh,
                 IOobject::NO_READ,
                 IOobject::NO_WRITE
            ),
            mesh,
            dimensionedVector("0", dimPressure, vector::zero)
        )
    );

    surfaceVectorField& tf = tmpRef(tsf);

    const vectorField normal(mesh.faceAreas()/mag(mesh.faceAreas()));
    const surfaceScalarField& magSf = mesh.magSf();
    // Reference to integration weights
    auto& quadW = compactListListCRef(ls.quadrature().faceQuadWeights());
    auto& quadSigmaRef = compactListListCRef(quadSigma);
    auto& quadGradDRef = compactListListCRef(quadGradD);

    // The transpose of the first Piola-Kirchhoff stress is
    // P^T = J*(Finv & sigma), such that the nominal traction is (n0 & P^T),
    // where n0 is the undeformed face unit normal

    forAll(tf, faceI)
    {
        // Sigma and gradD at the quadrature points on the face
        const UList<symmTensor>& faceQuadStress = quadSigmaRef[faceI];
        const UList<tensor>& faceQuadGradD = quadGradDRef[faceI];

        const vector& faceNormal = normal[faceI];

        forAll(faceQuadStress, pI)
        {
            const tensor F(I + faceQuadGradD[pI].T());
            const tensor PT(det(F)*(inv(F) & faceQuadStress[pI]));

            // Add nominal traction contribution of this quadrature point
            tf[faceI] += (faceNormal & PT)*quadW[faceI][pI];
        }
        // We use physical weights so we need to divide with area to get
        // traction
        tf[faceI] *= (1.0/magSf[faceI]);
    }

    forAll(tf.boundaryField(), patchI)
    {
        vectorField& tfPatch = boundaryFieldRef(tf)[patchI];
        forAll(tfPatch, faceI)
        {
            const label globalFaceID =
                mesh.boundaryMesh()[patchI].start() + faceI;

            // Sigma and gradD at the Gauss quadrature points on the face
            const UList<symmTensor>& faceQuadStress =
                quadSigmaRef[globalFaceID];
            const UList<tensor>& faceQuadGradD = quadGradDRef[globalFaceID];

            const vector& faceNormal = normal[globalFaceID];

            forAll(faceQuadStress, pI)
            {
                const tensor F(I + faceQuadGradD[pI].T());
                const tensor PT(det(F)*(inv(F) & faceQuadStress[pI]));

                // Add nominal traction contribution of this quadrature point
                tfPatch[faceI] +=
                    (faceNormal & PT)*quadW[globalFaceID][pI];
            }

            tfPatch[faceI] *= (1.0/magSf.boundaryField()[patchI][faceI]);
        }
    }

    return tsf;
};


tmp<surfaceVectorField> hofvc::surfaceIntegrate
(
    const CompactListList<symmTensor>& quadSigma,
    const CompactListList<tensor>& quadGradD,
    const fvMesh& mesh
)
{
    const solidModel& solMod = lookupSolidModel(mesh);

    return surfaceIntegrate
    (
        solMod.displacementLeastSquares(), quadSigma, quadGradD, mesh
    );
}


namespace
{
    // Cell averages of a time derivative. A zero field, e.g. from a
    // steadyState scheme, is returned as it is, so that a steady run does
    // not build the averaging weights
    tmp<volVectorField> cellAverageTimeDerivative
    (
        const leastSquaresScheme& ls,
        const tmp<volVectorField>& tdDdt
    )
    {
        if (gMax(mag(Foam::primitiveField(tdDdt()))()) < VSMALL)
        {
            return tdDdt;
        }

        return ls.cellAverageValues(tdDdt());
    }
}


tmp<volVectorField> hofvc::d2dt2
(
    const leastSquaresScheme& ls,
    const volVectorField& D
)
{
    return cellAverageTimeDerivative(ls, fvcD2dt2Compat(D));
}


tmp<volVectorField> hofvc::d2dt2
(
    const volVectorField& D
)
{
    const solidModel& solMod = lookupSolidModel(D.mesh());

    if (!solMod.highOrderTimeTerms())
    {
        // The acceleration at the cell centres (second order in space for
        // point-value reconstructions)
        return fvcD2dt2Compat(D);
    }

    return d2dt2(solMod.displacementLeastSquares(), D);
}


tmp<volVectorField> hofvc::ddt
(
    const leastSquaresScheme& ls,
    const volVectorField& D
)
{
    return cellAverageTimeDerivative(ls, fvc::ddt(D));
}


tmp<volVectorField> hofvc::ddt
(
    const volVectorField& D
)
{
    const solidModel& solMod = lookupSolidModel(D.mesh());

    if (!solMod.highOrderTimeTerms())
    {
        // The velocity at the cell centres
        return fvc::ddt(D);
    }

    return ddt(solMod.displacementLeastSquares(), D);
}

// ************************************************************************* //
