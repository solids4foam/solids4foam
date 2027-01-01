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

Based on
    FluidSolidInteraction/src/fluidSolidInteraction/fluidSolvers/
        fvPatchFields/elasticSlipWallVelocity/
        elasticSlipWallVelocityFvPatchVectorField.C
    of the FluidSolidInteraction toolbox, whose header says:
        For copyright notice see file Copyright
    It is distributed under the GNU General Public License, version 3 or
    (at your option) any later version.
    It was modified for solids4foam.

\*---------------------------------------------------------------------------*/

#include "elasticSlipWallVelocityFvPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "fvcMeshPhi.H"
#include "backwardDdtScheme.H"
#include "bdfFsiCheck.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

elasticSlipWallVelocityFvPatchVectorField::
elasticSlipWallVelocityFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    solidDirectionMixedFvPatchVectorField(p, iF),
#ifdef OPENFOAM_NOT_EXTEND
    myTimeIndex_(internalField().mesh().time().timeIndex()),
#else
    myTimeIndex_(dimensionedInternalField().mesh().time().timeIndex()),
#endif
    Fc_(p.patch().size(),vector::zero),
    oldFc_(p.patch().size(),vector::zero),
    oldoldFc_(p.patch().size(),vector::zero),
    movingWallVelocity_(p.patch().size(),vector::zero)
{}


elasticSlipWallVelocityFvPatchVectorField::
elasticSlipWallVelocityFvPatchVectorField
(
    const elasticSlipWallVelocityFvPatchVectorField& ptf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    solidDirectionMixedFvPatchVectorField(ptf, p, iF, mapper),
    myTimeIndex_(ptf.myTimeIndex_),
    Fc_(p.patch().size(),vector::zero),
    oldFc_(p.patch().size(),vector::zero),
    oldoldFc_(p.patch().size(),vector::zero),
    movingWallVelocity_(p.patch().size(),vector::zero)
{}


elasticSlipWallVelocityFvPatchVectorField::
elasticSlipWallVelocityFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    solidDirectionMixedFvPatchVectorField(p, iF),
#ifdef OPENFOAM_NOT_EXTEND
    myTimeIndex_(internalField().mesh().time().timeIndex()),
#else
    myTimeIndex_(dimensionedInternalField().mesh().time().timeIndex()),
#endif
    Fc_(p.patch().size(),vector::zero),
    oldFc_(p.patch().size(),vector::zero),
    oldoldFc_(p.patch().size(),vector::zero),
    movingWallVelocity_(p.patch().size(),vector::zero)
{
//     fvPatchVectorField::operator=(vectorField("value", dict, p.size()));

#ifdef OPENFOAM_NOT_EXTEND
    const fvMesh& mesh = internalField().mesh();
    const pointField& points = mesh.points();
#else
    const fvMesh& mesh = dimensionedInternalField().mesh();
    const pointField& points = mesh.allPoints();
#endif

    forAll(Fc_, i)
    {
        Fc_[i] = patch().patch()[i].centre(points);
    }

    oldFc_ = Fc_;
    oldoldFc_ = Fc_;

    if (dict.found("oldFaceCentres") && dict.found("oldOldFaceCentres"))
    {
        // Restore the face-centre histories written by write(). myTimeIndex_
        // is already the current time index, so the histories are not shifted
        // again for this time
        oldFc_ = vectorField("oldFaceCentres", dict, p.size());
        oldoldFc_ = vectorField("oldOldFaceCentres", dict, p.size());
    }
    else if (dict.found("oldFaceCentres") || dict.found("oldOldFaceCentres"))
    {
        WarningInFunction
            << "Only one of oldFaceCentres and oldOldFaceCentres is given"
            << " for patch " << p.name() << " of field "
#ifdef OPENFOAM_NOT_EXTEND
            << internalField().name()
#else
            << dimensionedInternalField().name()
#endif
            << ": both entries are required to restore the face-centre"
            << " history" << nl
            << "    The current face centres will be used instead" << endl;
    }

    //
    if (dict.found("refValue"))
    {
        refValue() = vectorField("refValue", dict, p.size());
    }
    else
    {
        refValue() = vector::zero;
    }

    if (dict.found("refGradient"))
    {
        refGrad() = vectorField("refGradient", dict, p.size());
    }
    else
    {
        refGrad() = vector::zero;
    }

    // Patch normal
    vectorField n(patch().nf());

    valueFraction() = sqr(n);

    if (dict.found("value"))
    {
        Field<vector>::operator=(vectorField("value", dict, p.size()));
    }
    else
    {
        const Field<vector> normalValue(transform(valueFraction(), refValue()));

        const Field<vector> gradValue
        (
            patchInternalField() + refGrad()/patch().deltaCoeffs()
        );

        const Field<vector> transformGradValue
        (
            transform(I - valueFraction(), gradValue)
        );

        Field<vector>::operator=(normalValue + transformGradValue);
    }
}

#if !defined(OPENFOAM_ORG) && (OPENFOAM < 2606)
elasticSlipWallVelocityFvPatchVectorField::
elasticSlipWallVelocityFvPatchVectorField
(
    const elasticSlipWallVelocityFvPatchVectorField& pivpvf
)
:
    solidDirectionMixedFvPatchVectorField(pivpvf),
    myTimeIndex_(pivpvf.myTimeIndex_),
    Fc_(pivpvf.Fc_),
    oldFc_(pivpvf.oldFc_),
    oldoldFc_(pivpvf.oldoldFc_),
    movingWallVelocity_(pivpvf.movingWallVelocity_)
{}
#endif


elasticSlipWallVelocityFvPatchVectorField::
elasticSlipWallVelocityFvPatchVectorField
(
    const elasticSlipWallVelocityFvPatchVectorField& pivpvf,
    const DimensionedField<vector, volMesh>& iF
)
:
    solidDirectionMixedFvPatchVectorField(pivpvf, iF),
    myTimeIndex_(pivpvf.myTimeIndex_),
    Fc_(pivpvf.oldFc_),
    oldFc_(pivpvf.oldFc_),
    oldoldFc_(pivpvf.oldoldFc_),
    movingWallVelocity_(pivpvf.movingWallVelocity_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void elasticSlipWallVelocityFvPatchVectorField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    Info<< "elasticSlipWallVelocityFvPatchVectorField::updateCoeffs" << endl;

#ifdef OPENFOAM_NOT_EXTEND
    const fvMesh& mesh = internalField().mesh();
    const pointField& points = mesh.points();
#else
    const fvMesh& mesh = dimensionedInternalField().mesh();
    const pointField& points = mesh.allPoints();
#endif
    const fvPatch& p = patch();
    const polyPatch& pp = p.patch();

    vectorField Up(p.size(), vector::zero);

    //const pointField& oldPoints = mesh.oldPoints();
    const volVectorField& U =
        mesh.lookupObject<volVectorField>
        (
#ifdef OPENFOAM_NOT_EXTEND
            internalField().name()
#else
            dimensionedInternalField().name()
#endif
        );

    const word ddtScheme
    (
#ifdef OPENFOAM_NOT_EXTEND
        mesh.ddtScheme("ddt(" + U.name() +')')
#else
        mesh.schemesDict().ddtScheme("ddt(" + U.name() +')')
#endif
    );

    bdfFsiCheck
    (
        mesh,
        U.name(),
        "elasticSlipWallVelocityFvPatchVectorField::updateCoeffs"
    );

    if (ddtScheme == fv::backwardDdtScheme<vector>::typeName)
    {
        if (myTimeIndex_ < mesh.time().timeIndex())
        {
            oldoldFc_ = oldFc_;
            oldFc_ = Fc_;

            forAll(Fc_, i)
            {
                Fc_[i] = pp[i].centre(points);
            }

            myTimeIndex_ = mesh.time().timeIndex();
        }

        const scalar deltaT = mesh.time().deltaT().value();
        scalar deltaT0 = mesh.time().deltaT0().value();

        if
        (
            U.oldTime().timeIndex() == U.oldTime().oldTime().timeIndex()
         || U.oldTime().oldTime().timeIndex() < 0
        )
        {
            deltaT0 = GREAT;
        }

        //Set coefficients based on deltaT and deltaT0
        const scalar coefft   = 1 + deltaT/(deltaT + deltaT0);
        const scalar coefft00 = deltaT*deltaT/(deltaT0*(deltaT + deltaT0));

        Up = coefft*(Fc_ - oldFc_)/deltaT
           - coefft00*(oldFc_ - oldoldFc_)/deltaT;
    }
    else // Euler
    {
        if (myTimeIndex_ < mesh.time().timeIndex())
        {
            oldFc_ = Fc_;

            forAll(Fc_, i)
            {
                Fc_[i] = pp[i].centre(points);
            }

            myTimeIndex_ = mesh.time().timeIndex();
        }

        Up = (Fc_ - oldFc_)/mesh.time().deltaT().value();
    }

    const scalarField phip
    (
        p.patchField<surfaceScalarField, scalar>(fvc::meshPhi(U))
    );

    const vectorField n(p.nf());
    const scalarField& magSf = p.magSf();
    scalarField Un(phip/(magSf + VSMALL));

    Up += n*(Un - (n & Up));

    movingWallVelocity_ = Up;

    valueFraction() = sqr(n);

    if (mesh.foundObject<surfaceScalarField>("phi"))
    {
        const surfaceScalarField& phi =
            mesh.lookupObject<surfaceScalarField>("phi");

        const scalarField phip(phi.boundaryField()[patch().index()]);

        Un = phip/(magSf + VSMALL);
    }
    else
    {
        const volScalarField& pressure =
            mesh.lookupObject<volScalarField>("p");
        const scalarField nGradP
        (
            pressure.boundaryField()[patch().index()].snGrad()
        );

        const IOdictionary transportProperties
        (
            IOobject
            (
                "transportProperties",
                mesh.time().constant(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false  // Do not register
            )
        );

        const dimensionedScalar rho
        (
            transportProperties.lookup("rho")
        );

        const vectorField UOld
        (
            U.oldTime().boundaryField()[patch().index()]
        );

        Un = (n & UOld) - nGradP*mesh.time().deltaT().value()/rho.value();
    }

    refValue() = n*Un;

    solidDirectionMixedFvPatchVectorField::updateCoeffs();
}

void elasticSlipWallVelocityFvPatchVectorField::write(Ostream& os) const
{
    fvPatchVectorField::write(os);
#ifdef OPENFOAM_ORG
    writeEntry(os, "value", *this);
    writeEntry(os, "oldFaceCentres", oldFc_);
    writeEntry(os, "oldOldFaceCentres", oldoldFc_);
#else
    writeEntry("value", os);
    oldFc_.writeEntry("oldFaceCentres", os);
    oldoldFc_.writeEntry("oldOldFaceCentres", os);
#endif
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchVectorField,
    elasticSlipWallVelocityFvPatchVectorField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
