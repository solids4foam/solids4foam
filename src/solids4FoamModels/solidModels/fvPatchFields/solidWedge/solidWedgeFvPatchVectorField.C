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
    FluidSolidInteraction/src/fluidSolidInteraction/solidSolvers/solidModels/
        fvPatchFields/solidWedge/solidWedgeFvPatchVectorField.C
    of the FluidSolidInteraction toolbox, whose header says:
        For copyright notice see file Copyright
    It is distributed under the GNU General Public License, version 3 or
    (at your option) any later version.
    It was modified for solids4foam.

\*---------------------------------------------------------------------------*/

#include "solidWedgeFvPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "compatibilityFunctions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

solidWedgeFvPatchVectorField::solidWedgeFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    wedgeFvPatchField<vector>(p, iF)
{}


solidWedgeFvPatchVectorField::solidWedgeFvPatchVectorField
(
    const solidWedgeFvPatchVectorField& ptf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    wedgeFvPatchField<vector>(ptf, p, iF, mapper)
{
    if (!isType<wedgeFvPatch>(this->patch()))
    {
        FatalErrorIn
        (
            "solidWedgeFvPatchVectorField::solidWedgeFvPatchVectorField\n"
            "(\n"
            "    const solidWedgeFvPatchVectorField& ptf,\n"
            "    const fvPatch& p,\n"
            "    const DimensionedField<vector, volMesh>& iF,\n"
            "    const fvPatchFieldMapper& mapper\n"
            ")\n"
        )   << "\n    patch type '" << p.type()
            << "' not constraint type '" << typeName << "'"
            << "\n    for patch " << p.name()
#ifdef OPENFOAM_NOT_EXTEND
            << " of field " << internalField().name()
            << " in file " << internalField().objectPath()
#else
            << " of field " << dimensionedInternalField().name()
            << " in file " << dimensionedInternalField().objectPath()
#endif
            << exit(FatalIOError);
    }
}


solidWedgeFvPatchVectorField::solidWedgeFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    wedgeFvPatchField<vector>(p, iF, dict)
{
    if (!isType<wedgeFvPatch>(p))
    {
        FatalIOErrorIn
        (
            "solidWedgeFvPatchVectorField::solidWedgeFvPatchVectorField\n"
            "(\n"
            "    const fvPatch& p,\n"
            "    const Field<vector>& field,\n"
            "    dictionary& dict\n"
            ")\n",
            dict
        )   << "\n    patch type '" << p.type()
            << "' not constraint type '" << typeName << "'"
            << "\n    for patch " << p.name()
#ifdef OPENFOAM_NOT_EXTEND
            << " of field " << internalField().name()
            << " in file " << internalField().objectPath()
#else
            << " of field " << dimensionedInternalField().name()
            << " in file " << dimensionedInternalField().objectPath()
#endif
            << exit(FatalIOError);
    }

    //evaluate();

    // to initialise, we evaluate without non-orthogonal correction
    // this is because the explicit gradient is need for the correction
    // and obviously cannot be created until the field is created
    fvPatchField<vector>::operator==
    (
        transform
        (
            refCast<const wedgeFvPatch>(this->patch()).faceT(),
            this->patchInternalField()
        )
    );
}

#ifndef OPENFOAM_ORG
solidWedgeFvPatchVectorField::solidWedgeFvPatchVectorField
(
    const solidWedgeFvPatchVectorField& ptf
)
:
    wedgeFvPatchField<vector>(ptf)
{}
#endif

solidWedgeFvPatchVectorField::solidWedgeFvPatchVectorField
(
    const solidWedgeFvPatchVectorField& ptf,
    const DimensionedField<vector, volMesh>& iF
)
:
    wedgeFvPatchField<vector>(ptf, iF)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

tmp<Field<vector> > solidWedgeFvPatchVectorField::snGrad() const
{
    //Info<< "solidWedgeFvPatchVectorField::snGrad()" << endl;
    // Method:
    // We project the patch normal back to the wedge centrePlane and find the
    // intersection point. We then extrapolate U from the Cn to this
    // intersection point (projC) using gradU looked up from the solver.
    // We can then calculate snGrad by getting the difference between projU and
    // transformed projU (i.e. across the wedge), and then dividing by the
    // magnitude of the distance between them.

    const wedgePolyPatch& wedgePatch =
        refCast<const wedgePolyPatch>(patch().patch());

    const vectorField patchC(patch().patch().faceCentres());
    const vectorField n(patch().nf());
    const vector& centreN = wedgePatch.centreNormal();
    const scalarField d(((patch().Cn() - patchC) & centreN)/(n & centreN));
    const vectorField projC(d*n + patchC);

    Field<vector> pif(this->patchInternalField());

    // Field and gradient field names
#ifdef OPENFOAM_NOT_EXTEND
    const word fieldName(internalField().name());
#else
    const word fieldName(dimensionedInternalField().name());
#endif
    const word gradName("grad(" + fieldName + ")");

    // Do not apply corrections on old-time or previous fields as the gradients
    // do not exist
    bool applyCorrection = true;
    if (endsWith(fieldName, "_0") || endsWith(fieldName, "PrevIter"))
    {
        applyCorrection = false;
    }

    if (applyCorrection)
    {
        // Calculate correction vector which connects actual cell centre to the
        // transformed cell centre
        const vectorField k(projC - patch().Cn());

        const fvPatchField<tensor>& gradU =
            patch().lookupPatchField<volTensorField, tensor>(gradName);

        const Field<vector> projU
        (
            this->patchInternalField() + (k & gradU.patchInternalField())
        );

        // Calculate delta coeffs from proj position on centre plane to
        // transformed projected position
        const scalarField projDeltaCoeff
        (
            1.0/mag(transform(wedgePatch.cellT(), projC) - projC)
        );

        return
        (
            transform(wedgePatch.cellT(), projU) - projU
        )*projDeltaCoeff;
    }
    else
    {
        // No correction
        return
        (
            transform
            (
                refCast<const wedgeFvPatch>(this->patch()).cellT(),
                pif
            ) - pif
        )*(0.5*this->patch().deltaCoeffs());
    }
}


void solidWedgeFvPatchVectorField::evaluate(const Pstream::commsTypes)
{
    if (!this->updated())
    {
        this->updateCoeffs();
    }

    // Standard non-orthogonal correction vectors are parallel to the patch, but
    // for axisymmetric cases we must use a correction vector that lies along
    // the centre plane. Then we can transform/rotate this centre plane value to
    // the wedge patch.
    const wedgeFvPatch& wedgePatch =
        refCast<const wedgeFvPatch>(this->patch());

    // Rotate patchC field back to centre plane to find transformed cell centres
    const vectorField patchC(patch().patch().faceCentres());
    const vectorField transC(wedgePatch.faceT().T() & patchC);

    // Field and gradient field names
#ifdef OPENFOAM_NOT_EXTEND
    const word fieldName(internalField().name());
#else
    const word fieldName(dimensionedInternalField().name());
#endif
    const word gradName("grad(" + fieldName + ")");

    // Do not apply corrections on old-time or previous fields as the gradients
    // do not exist
    bool applyCorrection = true;
    if (endsWith(fieldName, "_0") || endsWith(fieldName, "PrevIter"))
    {
        applyCorrection = false;
    }

    if (applyCorrection)
    {
        // Calculate correction vector which connects actual cell centre to the
        // transformed cell centre
    const vectorField k(transC - patch().Cn());

        const fvPatchField<tensor>& gradU =
            patch().lookupPatchField<volTensorField, tensor>(gradName);

        Field<vector> pif(this->patchInternalField());
        pif += (k & gradU.patchInternalField());

        Field<vector>::operator=
        (
            transform(wedgePatch.faceT(), pif)
        );
    }
    else
    {
        const Field<vector> pif(this->patchInternalField());

        Field<vector>::operator=
        (
            transform(wedgePatch.faceT(), pif)
        );
    }
}


void solidWedgeFvPatchVectorField::write(Ostream& os) const
{
    wedgeFvPatchVectorField::write(os);

#ifdef OPENFOAM_ORG
    writeEntry(os, "value", *this);
#else
    writeEntry("value", os);
#endif
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField(fvPatchVectorField, solidWedgeFvPatchVectorField);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
