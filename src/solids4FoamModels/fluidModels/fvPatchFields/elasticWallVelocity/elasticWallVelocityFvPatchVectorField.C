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

Partly based on
    FluidSolidInteraction/src/fluidSolidInteraction/fluidSolvers/
        fvPatchFields/elasticWallVelocity/
        elasticWallVelocityFvPatchVectorField.C
    of the FluidSolidInteraction toolbox, whose header says:
        For copyright notice see file Copyright
    It is distributed under the GNU General Public License, version 3 or
    (at your option) any later version.

\*---------------------------------------------------------------------------*/

#include "elasticWallVelocityFvPatchVectorField.H"
#include "patchCorrectionVectors.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "fvcMeshPhi.H"
#include "backwardDdtScheme.H"
#include "bdfFsiCheck.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void elasticWallVelocityFvPatchVectorField::setCurrentFaceCentres()
{
#ifdef OPENFOAM_NOT_EXTEND
    const pointField& points = internalField().mesh().points();
#else
    const pointField& points = dimensionedInternalField().mesh().allPoints();
#endif

    forAll(Fc_, i)
    {
        Fc_[i] = patch().patch()[i].centre(points);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

elasticWallVelocityFvPatchVectorField::elasticWallVelocityFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(p, iF),
#ifdef OPENFOAM_NOT_EXTEND
    timeIndex_(internalField().mesh().time().timeIndex()),
#else
    timeIndex_(dimensionedInternalField().mesh().time().timeIndex()),
#endif
    Fc_(p.patch().size(),vector::zero),
    oldFc_(p.patch().size(),vector::zero),
    oldOldFc_(p.patch().size(),vector::zero),
    continuityNormalGradient_(true)
{
    // The face-centre histories are written by write(): initialise them from
    // the current patch geometry so that a zero history is never written
    setCurrentFaceCentres();
    oldFc_ = Fc_;
    oldOldFc_ = Fc_;
}


elasticWallVelocityFvPatchVectorField::elasticWallVelocityFvPatchVectorField
(
    const elasticWallVelocityFvPatchVectorField& ptf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchVectorField(ptf, p, iF, mapper),
    timeIndex_(ptf.timeIndex_),
    Fc_(p.patch().size(),vector::zero),
    oldFc_(p.patch().size(),vector::zero),
    oldOldFc_(p.patch().size(),vector::zero),
    continuityNormalGradient_(ptf.continuityNormalGradient_)
{
    // Initialise the histories from the current patch geometry: this is the
    // fallback used when the source histories cannot be mapped
    setCurrentFaceCentres();
    oldFc_ = Fc_;
    oldOldFc_ = Fc_;

    // Map the face-centre histories from the source patch when every face has a
    // source face, as is the case for decomposePar and reconstructPar;
    // otherwise the fallback above is retained. Note: the histories are written
    // by write(), so they must not be left as zero, as this would give a
    // spurious wall velocity of the order of the face-centre position divided
    // by the time-step
#ifdef OPENFOAM_ORG
    if (!mapper.hasUnmapped())
    {
        mapper(oldFc_, ptf.oldFc_);
        mapper(oldOldFc_, ptf.oldOldFc_);
    }
#else
    if (mapper.direct())
    {
        const auto& addr = mapper.directAddressing();
        const label nSourceFaces = ptf.oldFc_.size();

        if (addr.size() == Fc_.size() && ptf.oldOldFc_.size() == nSourceFaces)
        {
            forAll(addr, i)
            {
                const label sourceFaceI = addr[i];

                // Unmapped faces are flagged with a negative index and keep the
                // fallback set above
                if (sourceFaceI >= 0 && sourceFaceI < nSourceFaces)
                {
                    oldFc_[i] = ptf.oldFc_[sourceFaceI];
                    oldOldFc_[i] = ptf.oldOldFc_[sourceFaceI];
                }
            }
        }
    }
#endif
}


elasticWallVelocityFvPatchVectorField::elasticWallVelocityFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchVectorField(p, iF),
    timeIndex_(-1),
    //timeIndex_(dimensionedInternalField().mesh().time().timeIndex()),
    Fc_(p.patch().size(),vector::zero),
    oldFc_(p.patch().size(),vector::zero),
    oldOldFc_(p.patch().size(),vector::zero),
    continuityNormalGradient_
    (
        dict.lookupOrDefault<Switch>("continuityNormalGradient", true)
    )
{
    fvPatchVectorField::operator=(vectorField("value", dict, p.size()));

#ifdef OPENFOAM_NOT_EXTEND
    const fvMesh& mesh = internalField().mesh();
#else
    const fvMesh& mesh = dimensionedInternalField().mesh();
#endif

    setCurrentFaceCentres();

    if (dict.found("oldFaceCentres") && dict.found("oldOldFaceCentres"))
    {
        // Restore the face-centre histories written by write(): the current
        // time index is also restored, as the histories have already been
        // shifted for the current time
        oldFc_ = vectorField("oldFaceCentres", dict, p.size());
        oldOldFc_ = vectorField("oldOldFaceCentres", dict, p.size());
        timeIndex_ = mesh.time().timeIndex();
    }
    else
    {
        if (dict.found("oldFaceCentres") || dict.found("oldOldFaceCentres"))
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

        // Fields written before the histories were stored, or written by a
        // utility that cannot map them: assume a stationary interface
        oldFc_ = Fc_;
        oldOldFc_ = Fc_;
    }
}


#ifndef OPENFOAM_ORG
elasticWallVelocityFvPatchVectorField::elasticWallVelocityFvPatchVectorField
(
    const elasticWallVelocityFvPatchVectorField& pivpvf
)
:
    fixedValueFvPatchVectorField(pivpvf),
    timeIndex_(pivpvf.timeIndex_),
    Fc_(pivpvf.Fc_),
    oldFc_(pivpvf.oldFc_),
    oldOldFc_(pivpvf.oldOldFc_),
    continuityNormalGradient_(pivpvf.continuityNormalGradient_)
{}
#endif


elasticWallVelocityFvPatchVectorField::elasticWallVelocityFvPatchVectorField
(
    const elasticWallVelocityFvPatchVectorField& pivpvf,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(pivpvf, iF),
    timeIndex_(pivpvf.timeIndex_),
    Fc_(pivpvf.oldFc_),
    oldFc_(pivpvf.oldFc_),
    oldOldFc_(pivpvf.oldOldFc_),
    continuityNormalGradient_(pivpvf.continuityNormalGradient_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void elasticWallVelocityFvPatchVectorField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

#ifdef OPENFOAM_NOT_EXTEND
    const fvMesh& mesh = internalField().mesh();
#else
    const fvMesh& mesh = dimensionedInternalField().mesh();
#endif

    const pointField& points = mesh.points();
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

    word ddtScheme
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
        "elasticWallVelocityFvPatchVectorField::updateCoeffs"
    );

    // Compute velocity vector
    if (ddtScheme == fv::backwardDdtScheme<vector>::typeName)
    {
        if (timeIndex_ < mesh.time().timeIndex())
        {
            oldOldFc_ = oldFc_;
            oldFc_ = Fc_;
            //Fc_ = pp.faceCentres();

            timeIndex_ = mesh.time().timeIndex();
        }

        forAll(Fc_, i)
        {
            Fc_[i] = pp[i].centre(points);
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
        const scalar coefft = 1 + deltaT/(deltaT + deltaT0);
        const scalar coefft00 = deltaT*deltaT/(deltaT0*(deltaT + deltaT0));

        Up = coefft*(Fc_ - oldFc_)/deltaT
             - coefft00*(oldFc_ - oldOldFc_)/deltaT;
    }
    else // Assume Euler
    {
        if (timeIndex_ < mesh.time().timeIndex())
        {
            oldOldFc_ = oldFc_;
            oldFc_ = Fc_;

            timeIndex_ = mesh.time().timeIndex();
        }

        forAll(Fc_, i)
        {
            Fc_[i] = pp[i].centre(points);
        }

        Up = (Fc_ - oldFc_)/mesh.time().deltaT().value();
    }

    // Compute normal velocity component from mesh flux
    const scalarField phip
    (
        p.patchField<surfaceScalarField, scalar>(fvc::meshPhi(U))
    );

    const vectorField n(p.nf());
    const scalarField& magSf = p.magSf();
    scalarField Un(phip/(magSf + VSMALL));

    // if (mesh.foundObject<surfaceScalarField>("phi"))
    // {
    //     const surfaceScalarField& phi =
    //         mesh.lookupObject<surfaceScalarField>("phi");

    //     const scalarField phipNew
    //     (
    //         phi.boundaryField()[this->patch().index()]
    //     );

    //     Un = phipNew/(magSf + VSMALL);
    // }
    // else
    // {
    //     const volScalarField& pressure =
    //         mesh.lookupObject<volScalarField>("p");

    //     const scalarField nGradP
    //     (
    //         pressure.boundaryField()[patch().index()].snGrad()
    //     );

    //     const IOdictionary transportProperties
    //     (
    //         IOobject
    //         (
    //             "transportProperties",
    //             mesh.time().constant(),
    //             mesh,
    //             IOobject::MUST_READ,
    //             IOobject::NO_WRITE
    //         )
    //     );

    //     const dimensionedScalar rho
    //     (
    //         transportProperties.lookup("rho")
    //     );

    //     const vectorField UOld(U.oldTime().boundaryField()[patch().index()]);

    //     Un = (n & UOld) - nGradP*mesh.time().deltaT().value();
    //     //Un = (n & UOld) - nGradP*mesh.time().deltaT().value()/rho.value();
    // }

    // Compute tangential + normal components (from flux)
    Up += n*(Un - (n & Up));

    vectorField::operator=(Up);

    fixedValueFvPatchVectorField::updateCoeffs();
}


Foam::tmp<Foam::Field<vector> > elasticWallVelocityFvPatchVectorField::
snGrad() const
{
    bool secondOrder_ = false;

#ifdef OPENFOAM_NOT_EXTEND
    const word UName = internalField().name();
#else
    const word UName = dimensionedInternalField().name();
#endif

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
            )*patch().deltaCoeffs()
          - nGradUP;

        tnGradU.ref() -= (sqr(n) & tnGradU());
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
            )*patch().deltaCoeffs()
          - nGradUP;

        tnGradU() -= (sqr(n) & tnGradU());
    if (continuityNormalGradient_)
    {
        tnGradU() += n*continuityNormalGradient(gradU);
    }
#endif

        return tnGradU;

        //return
        //    2
        //   *(
        //        *this
        //      - (patchInternalField() + dUP)
        //    )*this->patch().deltaCoeffs()
        //  - nGradUP;
    }


    // First order
    //vectorField dUP = (k&gradU.patchInternalField());

    tmp<Field<vector> > tnGradU
    (
        new vectorField(this->patch().size(), vector::zero)
    );

#ifdef OPENFOAM_NOT_EXTEND
    tnGradU.ref() =
        (
            *this
          - (patchInternalField() + dUP)
        )*patch().deltaCoeffs();

    tnGradU.ref() -= (sqr(n) & tnGradU());
    if (continuityNormalGradient_)
    {
        tnGradU.ref() += n*continuityNormalGradient(gradU);
    }
#else
    tnGradU() =
        (
            *this
          - (patchInternalField() + dUP)
        )*patch().deltaCoeffs();

    tnGradU() -= (sqr(n) & tnGradU());
    if (continuityNormalGradient_)
    {
        tnGradU() += n*continuityNormalGradient(gradU);
    }
#endif

    return tnGradU;

    //return
    //(
    //    *this
    //  - (patchInternalField() + (k&gradU.patchInternalField()))
    //)*this->patch().deltaCoeffs();
}


tmp<scalarField> elasticWallVelocityFvPatchVectorField::
continuityNormalGradient(const fvPatchField<tensor>& gradU) const
{
    // Continuity, tr(grad U) = 0, at the wall gives
    // n.(grad U).n = -tr((I - nn) & grad U), the tangential divergence of the
    // velocity, which the wall velocity determines
    const vectorField n(patch().nf());
    const tensorField gradUP(gradU.patchInternalField());

    return -tr((I - sqr(n)) & gradUP);
}


tmp<Field<vector> > elasticWallVelocityFvPatchVectorField::
gradientBoundaryCoeffs() const
{
    bool secondOrder_ = false;

#ifdef OPENFOAM_NOT_EXTEND
    const word UName = internalField().name();
#else
    const word UName = dimensionedInternalField().name();
#endif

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
    }


    // First order
    //const vectorField dUP(k & gradU.patchInternalField());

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
}



void elasticWallVelocityFvPatchVectorField::write(Ostream& os) const
{
    fvPatchVectorField::write(os);
#ifdef OPENFOAM_ORG
    writeEntry(os, "value", *this);
    writeEntry(os, "oldFaceCentres", oldFc_);
    writeEntry(os, "oldOldFaceCentres", oldOldFc_);
#else
    writeEntry("value", os);
    oldFc_.writeEntry("oldFaceCentres", os);
    oldOldFc_.writeEntry("oldOldFaceCentres", os);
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
    elasticWallVelocityFvPatchVectorField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
