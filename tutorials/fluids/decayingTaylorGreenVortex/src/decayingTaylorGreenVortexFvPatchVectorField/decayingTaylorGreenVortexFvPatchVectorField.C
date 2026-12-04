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

#include "decayingTaylorGreenVortexFvPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "fvcMeshPhi.H"
#include "patchCorrectionVectors.H"
#include "fvMeshQuadrature.H"
#include "compatibilityFunctions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

scalar decayingTaylorGreenVortexFvPatchVectorField::reynoldsNumber() const
{
    // The fluid model registers transportProperties, but a utility may not
    if (db().foundObject<IOdictionary>("transportProperties"))
    {
        return 1/dimensionedScalar
        (
            "nu",
            dimViscosity,
            db().lookupObject<IOdictionary>("transportProperties")
        ).value();
    }

    const IOdictionary transportProperties
    (
        IOobject
        (
            "transportProperties",
            db().time().constant(),
            db(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    return
        1/dimensionedScalar("nu", dimViscosity, transportProperties).value();
}


tmp<vectorField> decayingTaylorGreenVortexFvPatchVectorField::exactVelocity
(
    const vectorField& points,
    const scalar Re
) const
{
    const scalar t = db().time().value();
    const scalar pi = constant::mathematical::pi;
    const scalar A = Foam::exp(-2.0*sqr(pi)*t/Re);

    const scalarField x(points.component(vector::X));
    const scalarField y(points.component(vector::Y));

    return tmp<vectorField>
    (
        new vectorField
        (
            A*Foam::sin(pi*x)*Foam::cos(pi*y)*vector(1, 0, 0)
          - A*Foam::cos(pi*x)*Foam::sin(pi*y)*vector(0, 1, 0)
        )
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

decayingTaylorGreenVortexFvPatchVectorField::decayingTaylorGreenVortexFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(p, iF),
    nonOrthogonalCorrections_(true)
{}


decayingTaylorGreenVortexFvPatchVectorField::decayingTaylorGreenVortexFvPatchVectorField
(
    const decayingTaylorGreenVortexFvPatchVectorField& pvf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchVectorField(pvf, p, iF, mapper),
    nonOrthogonalCorrections_(pvf.nonOrthogonalCorrections_)
{}


decayingTaylorGreenVortexFvPatchVectorField::decayingTaylorGreenVortexFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchVectorField(p, iF, dict),
    nonOrthogonalCorrections_
    (
        dict.lookupOrDefault<Switch>("nonOrthogonalCorrections", true)
    )
{
    Info<< "Creating " << type() << " boundary condition" << endl;
}

decayingTaylorGreenVortexFvPatchVectorField::decayingTaylorGreenVortexFvPatchVectorField
(
    const decayingTaylorGreenVortexFvPatchVectorField& pvf
)
:
    fixedValueFvPatchVectorField(pvf),
    nonOrthogonalCorrections_(pvf.nonOrthogonalCorrections_)
{}

decayingTaylorGreenVortexFvPatchVectorField::decayingTaylorGreenVortexFvPatchVectorField
(
    const decayingTaylorGreenVortexFvPatchVectorField& pvf,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(pvf, iF),
    nonOrthogonalCorrections_(pvf.nonOrthogonalCorrections_)
{}


// * * * * * * * * * * * * * * * *  Destructors  * * * * * * * * * * * * * * //


decayingTaylorGreenVortexFvPatchVectorField::
~decayingTaylorGreenVortexFvPatchVectorField()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

// Map from self
void decayingTaylorGreenVortexFvPatchVectorField::autoMap
(
    const fvPatchFieldMapper& m
)
{
    fixedValueFvPatchVectorField::autoMap(m);
}


// Reverse-map the given fvPatchField onto this fvPatchField
void decayingTaylorGreenVortexFvPatchVectorField::rmap
(
    const fvPatchField<vector>& pvf,
    const labelList& addr
)
{
    fixedValueFvPatchVectorField::rmap(pvf, addr);
}


void decayingTaylorGreenVortexFvPatchVectorField::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    operator==(exactVelocity(patch().Cf(), reynoldsNumber()));

    fixedValueFvPatchVectorField::updateCoeffs();
}


Foam::tmp<Foam::Field<vector> >
decayingTaylorGreenVortexFvPatchVectorField::snGrad() const
{
    if
    (
        nonOrthogonalCorrections_
     && db().foundObject<volTensorField>("grad(" + internalField().name() + ")")
    )
    {
        const fvPatchField<tensor>& gradField =
            patch().lookupPatchField<volTensorField, tensor>
            (
                "grad(" + internalField().name() + ")"
            );

        // Non-orthogonal correction vectors
        const vectorField k(patchCorrectionVectors(patch()));

        return
        (
            *this
          - (patchInternalField() + (k & gradField.patchInternalField()))
        )*patch().deltaCoeffs();
    }
    else
    {
        WarningInFunction
            << "Non-orthogonal corrections not applied on " << patch().name()
            << endl;

        return (*this - patchInternalField())*patch().deltaCoeffs();
    }
}

tmp<Field<vector> >
decayingTaylorGreenVortexFvPatchVectorField::gradientBoundaryCoeffs() const
{
    if
    (
        nonOrthogonalCorrections_
     && db().foundObject<volTensorField>("grad(" + internalField().name() + ")")
    )
    {
        const fvPatchField<tensor>& gradField =
            patch().lookupPatchField<volTensorField, tensor>
            (
                "grad(" + internalField().name() + ")"
            );

        // Non-orthogonal correction vectors
        const vectorField k(patchCorrectionVectors(patch()));

        return
        (
            patch().deltaCoeffs()
           *(*this - (k & gradField.patchInternalField()))
        );
    }
    else
    {
        WarningInFunction
            << "Non-orthogonal corrections not applied on " << patch().name()
            << endl;

        return (patch().deltaCoeffs()*(*this));
    }
}


autoPtr<CompactListList<vector>>
decayingTaylorGreenVortexFvPatchVectorField::quadratureValues
(
    const fvMeshQuadrature& quad
) const
{
    // Quadrature points are indexed by global face labels
    auto& faceQuadPoints = compactListListCRef(quad.faceQuadPoints());

    const label start = patch().patch().start();

    labelList nQpPerFace(size(), 0);
    forAll(nQpPerFace, faceI)
    {
        nQpPerFace[faceI] = faceQuadPoints[faceI + start].size();
    }

    autoPtr<CompactListList<vector>> tQuadPointsValue
    (
        new CompactListList<vector>(nQpPerFace)
    );
    CompactListList<vector>& quadPointsValue = autoPtrRef(tQuadPointsValue);

    const scalar Re = reynoldsNumber();

    forAll(nQpPerFace, faceI)
    {
        const vectorField velocity
        (
            exactVelocity(vectorField(faceQuadPoints[faceI + start]), Re)
        );

        forAll(velocity, pointI)
        {
            quadPointsValue[faceI][pointI] = velocity[pointI];
        }
    }

    return tQuadPointsValue;
}


void decayingTaylorGreenVortexFvPatchVectorField::write(Ostream& os) const
{
    os.writeKeyword("nonOrthogonalCorrections")
        << nonOrthogonalCorrections_ << token::END_STATEMENT << nl;

    fixedValueFvPatchVectorField::write(os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchVectorField,
    decayingTaylorGreenVortexFvPatchVectorField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
