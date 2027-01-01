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
    src/solidModels/fvPatchFields/fixedDisplacementFixedRotation/
        fixedDisplacementFixedRotationFvPatchVectorField.C
    of foam-extend-3.1, whose header says:
        For copyright notice see file Copyright
    It is distributed under the GNU General Public License, version 3 or
    (at your option) any later version.

\*---------------------------------------------------------------------------*/

#include "normalDisplacementFvPatchVectorField.H"
#include "patchCorrectionVectors.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "fvcMeshPhi.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

normalDisplacementFvPatchVectorField::normalDisplacementFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(p, iF),
    normalDisp_(p.size(), 0.0),
    dispSeries_()
{}


normalDisplacementFvPatchVectorField::normalDisplacementFvPatchVectorField
(
    const normalDisplacementFvPatchVectorField& ptf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchVectorField(ptf, p, iF, mapper),
#ifdef OPENFOAM_ORG
    normalDisp_(mapper(ptf.normalDisp_)),
#else
    normalDisp_(ptf.normalDisp_, mapper),
#endif
    dispSeries_(ptf.dispSeries_)
{}


normalDisplacementFvPatchVectorField::normalDisplacementFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchVectorField(p, iF, dict),
    normalDisp_(p.size(), 0.0),
    dispSeries_()
{
    // Check if displacement is time-varying
    if (dict.found("displacementSeries"))
    {
        Info<< "    normal displacement is time-varying" << endl;
        dispSeries_ =
            interpolationTable<scalar>(dict.subDict("displacementSeries"));

        fvPatchField<vector>::operator==
        (
            patch().nf()*dispSeries_(this->db().time().timeOutputValue())
        );
    }
    else
    {
        normalDisp_ = scalarField("normalDisplacement", dict, p.size());

        fvPatchField<vector>::operator==
        (
            patch().nf()*normalDisp_
        );
    }
}

#ifndef OPENFOAM_ORG
normalDisplacementFvPatchVectorField::normalDisplacementFvPatchVectorField
(
    const normalDisplacementFvPatchVectorField& pivpvf
)
:
    fixedValueFvPatchVectorField(pivpvf),
    normalDisp_(pivpvf.normalDisp_),
    dispSeries_(pivpvf.dispSeries_)
{}
#endif

normalDisplacementFvPatchVectorField::normalDisplacementFvPatchVectorField
(
    const normalDisplacementFvPatchVectorField& pivpvf,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(pivpvf, iF),
    normalDisp_(pivpvf.normalDisp_),
    dispSeries_(pivpvf.dispSeries_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

// Map from self
void normalDisplacementFvPatchVectorField::autoMap
(
    const fvPatchFieldMapper& m
)
{
    fixedValueFvPatchVectorField::autoMap(m);

#ifdef OPENFOAM_ORG
    m(normalDisp_, normalDisp_);
#else
    normalDisp_.autoMap(m);
#endif
}


// Reverse-map the given fvPatchField onto this fvPatchField
void normalDisplacementFvPatchVectorField::rmap
(
    const fvPatchField<vector>& ptf,
    const labelList& addr
)
{
    fixedValueFvPatchVectorField::rmap(ptf, addr);

    const normalDisplacementFvPatchVectorField& dmptf =
        refCast<const normalDisplacementFvPatchVectorField>(ptf);

    normalDisp_.rmap(dmptf.normalDisp_, addr);
}


void normalDisplacementFvPatchVectorField::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    scalarField nDisp = normalDisp_;

    if (dispSeries_.size())
    {
        nDisp = dispSeries_(this->db().time().timeOutputValue());
    }

    vectorField disp(nDisp*patch().nf());

#ifdef OPENFOAM_NOT_EXTEND
    if (internalField().name() == "DD")
#else
    if (dimensionedInternalField().name() == "DD")
#endif
    {
        // Incremental approach, so we wil set the increment of displacement
        // Lookup the old displacement field and subtract it from the total
        // displacement
        const volVectorField& Dold =
            db().lookupObject<volVectorField>("D").oldTime();

        disp -= Dold.boundaryField()[patch().index()];
    }

    fvPatchField<vector>::operator==(disp);

    fixedValueFvPatchVectorField::updateCoeffs();
}


Foam::tmp<Foam::Field<vector> >
normalDisplacementFvPatchVectorField::snGrad() const
{
    //- fixedValue snGrad with no correction
    //  return (*this - patchInternalField())*this->patch().deltaCoeffs();

    const fvPatchField<tensor>& gradField =
        patch().lookupPatchField<volTensorField, tensor>
        (
#ifdef OPENFOAM_NOT_EXTEND
            "grad(" + internalField().name() + ")"
#else
            "grad(" + dimensionedInternalField().name() + ")"
#endif
        );

    // Correction vectors
    const vectorField k(patchCorrectionVectors(patch()));

    return
    (
        *this
        - (patchInternalField() + (k & gradField.patchInternalField()))
    )*patch().deltaCoeffs();
}

tmp<Field<vector> >
normalDisplacementFvPatchVectorField::gradientBoundaryCoeffs() const
{
    const fvPatchField<tensor>& gradField =
        patch().lookupPatchField<volTensorField, tensor>
        (
#ifdef OPENFOAM_NOT_EXTEND
            "grad(" + internalField().name() + ")"
#else
            "grad(" + dimensionedInternalField().name() + ")"
#endif
        );

    // Correction vectors
    const vectorField k(patchCorrectionVectors(patch()));

    return
    (
        this->patch().deltaCoeffs()
       *(*this - (k & gradField.patchInternalField()))
    );
}


void normalDisplacementFvPatchVectorField::write(Ostream& os) const
{
    if (dispSeries_.size())
    {
        os.writeKeyword("displacementSeries") << nl;
        os << token::BEGIN_BLOCK << nl;
        dispSeries_.write(os);
        os << token::END_BLOCK << nl;
    }
    else
    {
        // The same keyword it is read with. It was written as 'normalDisp',
        // which nothing reads, so a case using this condition wrote a time
        // directory it could not start again from: the field came back and the
        // condition it carried did not
#ifdef OPENFOAM_ORG
        writeEntry(os, "normalDisplacement", normalDisp_);
#else
        normalDisp_.writeEntry("normalDisplacement", os);
#endif
    }

    fixedValueFvPatchVectorField::write(os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchVectorField,
    normalDisplacementFvPatchVectorField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
