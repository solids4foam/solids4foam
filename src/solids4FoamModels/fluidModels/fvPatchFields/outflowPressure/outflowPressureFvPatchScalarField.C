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
        fvPatchFields/outflowPressure/outflowPressureFvPatchScalarField.C
    of the FluidSolidInteraction toolbox, whose header says:
        For copyright notice see file Copyright
    It is distributed under the GNU General Public License, version 3 or
    (at your option) any later version.
    It was modified for solids4foam.

\*---------------------------------------------------------------------------*/

#include "outflowPressureFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "fvcMeshPhi.H"
#include "backwardDdtScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

outflowPressureFvPatchScalarField::outflowPressureFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(p, iF)
{}


outflowPressureFvPatchScalarField::outflowPressureFvPatchScalarField
(
    const outflowPressureFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchScalarField(ptf, p, iF, mapper)
{}


outflowPressureFvPatchScalarField::outflowPressureFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchScalarField(p, iF, dict)
{
//     fvPatchScalarField::operator=(scalarField("value", dict, p.size()));

// #ifdef OPENFOAM_NOT_EXTEND
//     const fvMesh& mesh = internalField().mesh();
//     const pointField& points = mesh.points();
// #else
//     const fvMesh& mesh = dimensionedInternalField().mesh();
//     const pointField& points = mesh.allPoints();
// #endif

//     forAll(Fc_, i)
//     {
//         Fc_[i] = patch().patch()[i].centre(points);
//     }

//     oldFc_ = Fc_;
//     oldoldFc_ = Fc_;
}


#ifndef OPENFOAM_ORG
outflowPressureFvPatchScalarField::outflowPressureFvPatchScalarField
(
    const outflowPressureFvPatchScalarField& pivpvf
)
:
    fixedValueFvPatchScalarField(pivpvf)
{}
#endif


outflowPressureFvPatchScalarField::outflowPressureFvPatchScalarField
(
    const outflowPressureFvPatchScalarField& pivpvf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(pivpvf, iF)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


void outflowPressureFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    scalarField pp(this->patch().size(), 0);

#ifdef OPENFOAM_NOT_EXTEND
    const fvMesh& mesh = internalField().mesh();
#else
    const fvMesh& mesh = dimensionedInternalField().mesh();
#endif

    IOdictionary transportProperties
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
    dimensionedScalar nu(transportProperties.lookup("nu"));

    const fvPatchField<vector>& pU =
        patch().lookupPatchField<volVectorField, vector>("U");

    vectorField n(patch().nf());

    pp = nu.value()*(n & pU.snGrad());

    scalarField::operator=(pp);

    fixedValueFvPatchScalarField::updateCoeffs();
}


void outflowPressureFvPatchScalarField::write(Ostream& os) const
{
    fixedValueFvPatchScalarField::write(os);
//     writeEntry("value", os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchScalarField,
    outflowPressureFvPatchScalarField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
