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

#include "backflowStabilisedOutletPressureFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "surfaceFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

backflowStabilisedOutletPressureFvPatchScalarField::
backflowStabilisedOutletPressureFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(p, iF),
    phiName_("phi"),
    p0_(0),
    beta_(0.5)
{}


backflowStabilisedOutletPressureFvPatchScalarField::
backflowStabilisedOutletPressureFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchScalarField(p, iF),
    phiName_(dict.lookupOrDefault<word>("phi", "phi")),
    p0_(readScalar(dict.lookup("p0"))),
    beta_(dict.lookupOrDefault<scalar>("beta", 0.5))
{
    if (beta_ < 0)
    {
        FatalIOErrorIn
        (
            "backflowStabilisedOutletPressureFvPatchScalarField::"
            "backflowStabilisedOutletPressureFvPatchScalarField(...)",
            dict
        )   << "beta must be non-negative on patch " << p.name()
            << exit(FatalIOError);
    }

    // c = -beta*min(u_n, 0)^2 is a kinematic pressure
    if (iF.dimensions() != dimPressure/dimDensity)
    {
        FatalIOErrorIn
        (
            "backflowStabilisedOutletPressureFvPatchScalarField::"
            "backflowStabilisedOutletPressureFvPatchScalarField(...)",
            dict
        )   << "The field " << iF.name() << " on patch " << p.name()
            << " has dimensions " << iF.dimensions() << ", but a kinematic"
            << " pressure " << dimPressure/dimDensity << " is required"
            << exit(FatalIOError);
    }

    if (dict.found("value"))
    {
        fvPatchScalarField::operator=
        (
            scalarField("value", dict, p.size())
        );
    }
    else
    {
        fvPatchScalarField::operator=(p0_);
    }
}


backflowStabilisedOutletPressureFvPatchScalarField::
backflowStabilisedOutletPressureFvPatchScalarField
(
    const backflowStabilisedOutletPressureFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchScalarField(ptf, p, iF, mapper),
    phiName_(ptf.phiName_),
    p0_(ptf.p0_),
    beta_(ptf.beta_)
{}


#ifndef OPENFOAM_ORG
backflowStabilisedOutletPressureFvPatchScalarField::
backflowStabilisedOutletPressureFvPatchScalarField
(
    const backflowStabilisedOutletPressureFvPatchScalarField& ptf
)
:
    fixedValueFvPatchScalarField(ptf),
    phiName_(ptf.phiName_),
    p0_(ptf.p0_),
    beta_(ptf.beta_)
{}
#endif


backflowStabilisedOutletPressureFvPatchScalarField::
backflowStabilisedOutletPressureFvPatchScalarField
(
    const backflowStabilisedOutletPressureFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(ptf, iF),
    phiName_(ptf.phiName_),
    p0_(ptf.p0_),
    beta_(ptf.beta_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void backflowStabilisedOutletPressureFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    // At start-up, before the solver has created the flux, there is no
    // backflow to stabilise
    if (!db().foundObject<surfaceScalarField>(phiName_))
    {
        fvPatchScalarField::operator==(p0_);
        fixedValueFvPatchScalarField::updateCoeffs();
        return;
    }

    const surfaceScalarField& phi =
        db().lookupObject<surfaceScalarField>(phiName_);

    if (phi.dimensions() != dimVolume/dimTime)
    {
        FatalErrorIn
        (
            "backflowStabilisedOutletPressureFvPatchScalarField::"
            "updateCoeffs()"
        )   << "A volumetric flux is required on patch " << patch().name()
            << ", but " << phiName_ << " has dimensions "
            << phi.dimensions() << abort(FatalError);
    }

    const scalarField& magSf = patch().magSf();

    // Normal velocity of each face, positive leaving the domain
    const scalarField& phip = phi.boundaryField()[patch().index()];
    const scalarField un(phip/magSf);

    const scalarField c(-beta_*sqr(min(un, scalar(0))));

    // All processors take part in the reductions, including those without
    // faces on the patch
    const scalar meanC = gSum(c*magSf)/gSum(magSf);

    fvPatchScalarField::operator==(p0_ + c - meanC);

    fixedValueFvPatchScalarField::updateCoeffs();
}


void backflowStabilisedOutletPressureFvPatchScalarField::write
(
    Ostream& os
) const
{
    fvPatchScalarField::write(os);

#ifdef OPENFOAM_COM
    os.writeEntryIfDifferent<word>("phi", "phi", phiName_);
#else
    writeEntryIfDifferent<word>(os, "phi", "phi", phiName_);
#endif

    os.writeKeyword("p0") << p0_ << token::END_STATEMENT << nl;
    os.writeKeyword("beta") << beta_ << token::END_STATEMENT << nl;

#ifdef OPENFOAM_ORG
    writeEntry(os, "value", *this);
#else
    writeEntry("value", os);
#endif
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchScalarField,
    backflowStabilisedOutletPressureFvPatchScalarField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
