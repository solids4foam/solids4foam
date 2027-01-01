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
        fvPatchFields/movingWallVelocity/movingWallVelocityFvPatchVectorField.C
    of the FluidSolidInteraction toolbox, whose header says:
        For copyright notice see file Copyright
    It is distributed under the GNU General Public License, version 3 or
    (at your option) any later version.
    It was modified for solids4foam.

\*---------------------------------------------------------------------------*/

#include "newMovingWallVelocityFvPatchVectorField.H"
#include "patchCorrectionVectors.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "fvcMeshPhi.H"
#include "fvcGrad.H"
#include "backwardDdtScheme.H"
#ifdef OPENFOAM_COM
    #include "bdfDdtScheme.H"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

const vectorField& newMovingWallVelocityFvPatchVectorField::oldFaceCentres
(
    const label k
) const
{
    if (k == 1)
    {
        return oldFc_;
    }
    else if (k == 2)
    {
        return oldoldFc_;
    }

    return olderFc_[k - 3];
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

newMovingWallVelocityFvPatchVectorField::newMovingWallVelocityFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(p, iF),
#ifdef OPENFOAM_NOT_EXTEND
    myTimeIndex_(internalField().mesh().time().timeIndex()),
#else
    myTimeIndex_(dimensionedInternalField().mesh().time().timeIndex()),
#endif
    Fc_(p.patch().size(), vector::zero),
    oldFc_(p.patch().size(), vector::zero),
    oldoldFc_(p.patch().size(), vector::zero),
    acceleration_(p.patch().size(), vector::zero),
    continuityNormalGradient_(true)
{}


newMovingWallVelocityFvPatchVectorField::newMovingWallVelocityFvPatchVectorField
(
    const newMovingWallVelocityFvPatchVectorField& ptf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchVectorField(ptf, p, iF, mapper),
    myTimeIndex_(ptf.myTimeIndex_),
    Fc_(p.patch().size(), vector::zero),
    oldFc_(p.patch().size(), vector::zero),
    oldoldFc_(p.patch().size(), vector::zero),
    acceleration_(p.patch().size(), vector::zero),
    continuityNormalGradient_(ptf.continuityNormalGradient_)
{}


newMovingWallVelocityFvPatchVectorField::newMovingWallVelocityFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchVectorField(p, iF),
#ifdef OPENFOAM_NOT_EXTEND
    myTimeIndex_(internalField().mesh().time().timeIndex()),
#else
    myTimeIndex_(dimensionedInternalField().mesh().time().timeIndex()),
#endif
    Fc_(p.patch().size(), vector::zero),
    oldFc_(p.patch().size(), vector::zero),
    oldoldFc_(p.patch().size(), vector::zero),
    acceleration_(p.patch().size(), vector::zero),
    continuityNormalGradient_
    (
        dict.lookupOrDefault<Switch>("continuityNormalGradient", true)
    )
{
    fvPatchVectorField::operator=(vectorField("value", dict, p.size()));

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
}


#ifndef OPENFOAM_ORG
newMovingWallVelocityFvPatchVectorField::newMovingWallVelocityFvPatchVectorField
(
    const newMovingWallVelocityFvPatchVectorField& pivpvf
)
:
    fixedValueFvPatchVectorField(pivpvf),
    myTimeIndex_(pivpvf.myTimeIndex_),
    Fc_(pivpvf.Fc_),
    oldFc_(pivpvf.oldFc_),
    oldoldFc_(pivpvf.oldoldFc_),
    olderFc_(pivpvf.olderFc_),
    acceleration_(pivpvf.acceleration_),
    continuityNormalGradient_(pivpvf.continuityNormalGradient_)
{}
#endif


newMovingWallVelocityFvPatchVectorField::newMovingWallVelocityFvPatchVectorField
(
    const newMovingWallVelocityFvPatchVectorField& pivpvf,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(pivpvf, iF),
    myTimeIndex_(pivpvf.myTimeIndex_),
    Fc_(pivpvf.oldFc_),
    oldFc_(pivpvf.oldFc_),
    oldoldFc_(pivpvf.oldoldFc_),
    olderFc_(pivpvf.olderFc_),
    acceleration_(pivpvf.acceleration_),
    continuityNormalGradient_(pivpvf.continuityNormalGradient_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void newMovingWallVelocityFvPatchVectorField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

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

    const volVectorField& U =
        mesh.lookupObject<volVectorField>
        (
#ifdef OPENFOAM_NOT_EXTEND
            internalField().name()
#else
            dimensionedInternalField().name()
#endif
        );

    word ddtScheme
    (
#ifdef OPENFOAM_NOT_EXTEND
        mesh.ddtScheme("ddt(" + U.name() +')')
#else
        mesh.schemesDict().ddtScheme("ddt(" + U.name() +')')
#endif
    );

    // The weights a_0..a_q that a BDF ddt scheme applies to U on this step,
    // with the order q ramping up at the start of a run, and the old
    // face-centre levels its full order needs beyond oldoldFc_. The weights
    // are empty for the Euler and backward schemes
    scalarList bdfWeights;
    label nOlderFc = 0;

#ifdef OPENFOAM_COM
    // The formula is chosen from ddt(U), but interFluid solves with
    // ddt(rho,U). Stop if only ddt(rho,U) is BDF, as the wall would then
    // silently use a lower order than the momentum equation
    {
        const word& bdfName = fv::bdfDdtScheme<vector>::typeName;
        const word rhoUName("ddt(rho," + U.name() + ')');
        const dictionary& ddtDict = mesh.schemesDict().subDict("ddtSchemes");

        if
        (
            ddtScheme != bdfName
         && ddtDict.found(rhoUName)
         && word(ddtDict.lookup(rhoUName)) == bdfName
        )
        {
            FatalErrorInFunction
                << "The ddt scheme of " << rhoUName << " is BDF, but that of"
                << " ddt(" << U.name() << ") is " << ddtScheme << "." << nl
                << "    newMovingWallVelocity takes its formula from ddt("
                << U.name() << "), so the wall velocity would not be"
                << " consistent with the momentum equation." << nl
                << "    Give ddt(" << U.name() << ") the same BDF scheme."
                << exit(FatalError);
        }
    }

    if (ddtScheme == fv::bdfDdtScheme<vector>::typeName)
    {
        const tmp<fv::ddtScheme<vector>> tddtU
        (
            fv::ddtScheme<vector>::New
            (
                mesh,
                mesh.ddtScheme("ddt(" + U.name() + ')')
            )
        );

        const fv::bdfDdtScheme<vector>& bdfDdtU =
            refCast<const fv::bdfDdtScheme<vector>>(tddtU());

        bdfWeights = bdfDdtU.fieldWeights(U);
        nOlderFc = max(bdfDdtU.maxOrder() - 2, 0);
    }
#endif

    // Levels added here start as the oldest level held, as the whole
    // history does at the start of a run. They are added before the first
    // new time step too, as a restart on a static mesh resumes at full order
    if (olderFc_.size() < nOlderFc)
    {
        const vectorField oldest
        (
            olderFc_.empty() ? oldoldFc_ : olderFc_.last()
        );

        olderFc_.setSize(nOlderFc, oldest);
    }

    if (myTimeIndex_ < mesh.time().timeIndex())
    {
        forAllReverse(olderFc_, i)
        {
            olderFc_[i] = i > 0 ? olderFc_[i - 1] : oldoldFc_;
        }

        oldoldFc_ = oldFc_;
        oldFc_ = Fc_;

        myTimeIndex_ = mesh.time().timeIndex();
    }

    forAll(Fc_, i)
    {
        Fc_[i] = pp[i].centre(points);
    }

    if (bdfWeights.size())
    {
        // The weights sum to zero, so the old levels are taken relative to
        // Fc_: this avoids the round-off of weighting absolute coordinates
        Up = vector::zero;

        for (label k = 1; k < bdfWeights.size(); ++k)
        {
            Up += bdfWeights[k]*(oldFaceCentres(k) - Fc_);
        }

        Up /= mesh.time().deltaT().value();
    }
    else if (ddtScheme == fv::backwardDdtScheme<vector>::typeName)
    {
        scalar deltaT = mesh.time().deltaT().value();
        scalar deltaT0 = mesh.time().deltaT0().value();

        if
        (
            U.oldTime().timeIndex() == U.oldTime().oldTime().timeIndex()
         || U.oldTime().oldTime().timeIndex() < 0
        )
        {
            deltaT0 = GREAT;
        }

        // Set coefficients based on deltaT and deltaT0
        scalar coefft   = 1 + deltaT/(deltaT + deltaT0);
        scalar coefft00 = deltaT*deltaT/(deltaT0*(deltaT + deltaT0));

        Up = coefft*(Fc_ - oldFc_)/deltaT
          - coefft00*(oldFc_ - oldoldFc_)/deltaT;
    }
    else // Euler
    {
        Up = (Fc_ - oldFc_)/mesh.time().deltaT().value();
    }

    scalarField phip(p.size(), 0);
    if (mesh.moving())
    {
        phip = p.patchField<surfaceScalarField, scalar>(fvc::meshPhi(U));
    }

    const vectorField n(p.nf());
    const scalarField& magSf = p.magSf();
    const scalarField Un(phip/(magSf + VSMALL));

    Up += n*(Un - (n & Up));

    vectorField::operator=(Up);

    // Update acceleration
    if (bdfWeights.size())
    {
        // The same weights, applied to the wall velocity and to the old wall
        // velocities held by U
        acceleration_ = bdfWeights[0]*Up;

        const volVectorField* Uk = &U;

        for (label k = 1; k < bdfWeights.size(); ++k)
        {
            Uk = &Uk->oldTime();

            acceleration_ +=
                bdfWeights[k]*Uk->boundaryField()[this->patch().index()];
        }

        acceleration_ /= mesh.time().deltaT().value();
    }
    else if
    (
        (ddtScheme == fv::backwardDdtScheme<vector>::typeName)
     && (myTimeIndex_ > 1)
    )
    {
        scalar deltaT = mesh.time().deltaT().value();
        scalar deltaT0 = mesh.time().deltaT0().value();

        scalar coefft   = 1 + deltaT/(deltaT + deltaT0);
        scalar coefft00 = deltaT*deltaT/(deltaT0*(deltaT + deltaT0));
        scalar coefft0  = coefft + coefft00;

        acceleration_ =
            (
                coefft*Up
              - coefft0
               *U.oldTime().boundaryField()[this->patch().index()]
              + coefft00
               *U.oldTime().oldTime().boundaryField()[this->patch().index()]
            )
           /mesh.time().deltaT().value();
    }
    else
    {
        acceleration_ =
            (Up - U.oldTime().boundaryField()[this->patch().index()])/
            mesh.time().deltaT().value();
    }

    fixedValueFvPatchVectorField::updateCoeffs();
}


Foam::tmp<Foam::Field<vector> > newMovingWallVelocityFvPatchVectorField::
snGrad() const
{
    bool secondOrder_ = false;

#ifdef OPENFOAM_NOT_EXTEND
    word UName = internalField().name();
#else
    word UName = dimensionedInternalField().name();
#endif

    if (db().foundObject<volTensorField>("grad(" + UName + ")"))
    {
        tmp<Field<vector> > tnGradU
        (
            new vectorField(this->patch().size(), vector::zero)
        );
        const fvPatchField<tensor>& gradU =
            patch().lookupPatchField<volTensorField, tensor>
            (
                "grad(" + UName + ")"
            );

        const vectorField n(patch().nf());
        const vectorField k(patchCorrectionVectors(patch()));

        const vectorField dUP(k & gradU.patchInternalField());

        if (secondOrder_)
        {
            const vectorField nGradUP(n & gradU.patchInternalField());

            tmp<Field<vector> > tnGradU
            (
                new vectorField(this->patch().size(), vector::zero)
            );

    #ifdef OPENFOAM_NOT_EXTEND
            tnGradU.ref() =
                2
               *(
                    *this
                  - (patchInternalField() + dUP)
                )*this->patch().deltaCoeffs()
              - nGradUP;

            tnGradU.ref() -= n*(n&tnGradU());

            if (continuityNormalGradient_)
            {
                tnGradU.ref() += n*continuityNormalGradient(gradU);
            }
    #else
            tnGradU() =
                2
               *(
                    *this
                  - (patchInternalField() + dUP)
                )*this->patch().deltaCoeffs()
              - nGradUP;

            tnGradU() -= n*(n&tnGradU());

            if (continuityNormalGradient_)
            {
                tnGradU() += n*continuityNormalGradient(gradU);
            }
    #endif

            return tnGradU;

        //         return
        //             2
        //            *(
        //                 *this
        //               - (patchInternalField() + dUP)
        //             )*this->patch().deltaCoeffs()
        //           - nGradUP;
        }

    // First order
    // vectorField dUP = (k&gradU.patchInternalField());

    #ifdef OPENFOAM_NOT_EXTEND
        tnGradU.ref() =
            (
                *this
              - (patchInternalField() + dUP)
            )*this->patch().deltaCoeffs();

        tnGradU.ref() -= n*(n&tnGradU());
        if (continuityNormalGradient_)
        {
            tnGradU.ref() += n*continuityNormalGradient(gradU);
        }
    #else
        tnGradU() =
            (
                *this
              - (patchInternalField() + dUP)
            )*this->patch().deltaCoeffs();

        tnGradU() -= n*(n&tnGradU());
        if (continuityNormalGradient_)
        {
            tnGradU() += n*continuityNormalGradient(gradU);
        }
    #endif

        return tnGradU;
    }
    else
    {
        WarningInFunction
            << "Did not find grad(" + UName + ")!" << endl;
    }

    // Named operands: see pimpleFluid::patchViscousForce
    const symmTensorField Pn(I - sqr(patch().nf()));
    const vectorField dU
    (
        (*this - patchInternalField())*this->patch().deltaCoeffs()
    );

    return Pn & dU;
}


tmp<scalarField> newMovingWallVelocityFvPatchVectorField::
continuityNormalGradient(const fvPatchField<tensor>& gradU) const
{
    // Continuity, tr(grad U) = 0, at the wall gives
    // n.(grad U).n = -tr((I - nn) & grad U), the tangential divergence of the
    // velocity, which the wall velocity determines
    const vectorField n(patch().nf());
    const tensorField gradUP(gradU.patchInternalField());

    return -tr((I - sqr(n)) & gradUP);
}


tmp<Field<vector> > newMovingWallVelocityFvPatchVectorField::
gradientBoundaryCoeffs() const
{
    bool secondOrder_ = false;

#ifdef OPENFOAM_NOT_EXTEND
    word UName = internalField().name();
#else
    word UName = dimensionedInternalField().name();
#endif

    // The solids4foam fluid models register grad(U); a solver that does not,
    // e.g. pimpleFoam on a moving mesh (OpenFOAM.com does not cache gradients
    // on a changing mesh), gets it calculated here
    const word gradUName("grad(" + UName + ")");
    const bool registeredGradU = db().foundObject<volTensorField>(gradUName);

    tmp<volTensorField> tgradU;

    if (!registeredGradU)
    {
        tgradU = fvc::grad(db().lookupObject<volVectorField>(UName));
    }

    const fvPatchField<tensor>& gradU =
        registeredGradU
      ? patch().lookupPatchField<volTensorField, tensor>(gradUName)
      : tgradU().boundaryField()[patch().index()];

    const vectorField n(patch().nf());
    const vectorField k(patchCorrectionVectors(patch()));

    const vectorField dUP(k & gradU.patchInternalField());

    if (secondOrder_)
    {
        const vectorField nGradUP(n & gradU.patchInternalField());

        const vectorField nGradU
        (
            2
           *(
                *this
              - (patchInternalField() + dUP)
            )*this->patch().deltaCoeffs()
          - nGradUP
        );

        const vectorField nGradUn(sqr(n) & nGradU);

        return
            this->patch().deltaCoeffs()
           *(
                2*(*this - dUP)
              - patchInternalField()
            )
          - nGradUP
          - nGradUn;

//         return
//             this->patch().deltaCoeffs()
//            *(
//                 2*(*this - dUP)
//               - patchInternalField()
//             )
//           - nGradUP;
    }


    // First order
//     vectorField dUP = (k&gradU.patchInternalField());

    const vectorField nGradU
    (
        (
            *this
          - (patchInternalField() + dUP)
        )*this->patch().deltaCoeffs()
    );

    vectorField nGradUn(sqr(n) & nGradU);

    if (continuityNormalGradient_)
    {
        nGradUn -= n*continuityNormalGradient(gradU);
    }

    return
        this->patch().deltaCoeffs()
       *(
           *this - dUP
        )
      - nGradUn;

//     return this->patch().deltaCoeffs()
//        *(*this - (k&gradU.patchInternalField()));
}



void newMovingWallVelocityFvPatchVectorField::write(Ostream& os) const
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
    if (!continuityNormalGradient_)
    {
        os.writeKeyword("continuityNormalGradient")
            << continuityNormalGradient_ << token::END_STATEMENT << nl;
    }
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchVectorField,
    newMovingWallVelocityFvPatchVectorField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
