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

#include "kovasznayFlowFvPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "fvMeshQuadrature.H"
#include "compatibilityFunctions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void kovasznayFlowFvPatchVectorField::checkSolution() const
{
    if (solution_ != "kovasznay" && solution_ != "stagnationPoint")
    {
        FatalErrorInFunction
            << "Unknown solution " << solution_ << " on patch "
            << patch().name() << ": use kovasznay or stagnationPoint"
            << exit(FatalError);
    }
}


scalar kovasznayFlowFvPatchVectorField::reynoldsNumber() const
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


tmp<vectorField> kovasznayFlowFvPatchVectorField::exactVelocity
(
    const vectorField& points
) const
{
    const scalarField x(points.component(vector::X));
    const scalarField y(points.component(vector::Y));

    if (solution_ == "stagnationPoint")
    {
        return tmp<vectorField>
        (
            new vectorField(x*vector(1, 0, 0) - y*vector(0, 1, 0))
        );
    }

    const scalar pi = constant::mathematical::pi;
    const scalar Re = reynoldsNumber();
    const scalar lambda = 0.5*Re - Foam::sqrt(0.25*sqr(Re) + 4*sqr(pi));
    const scalarField expLambdaX(Foam::exp(lambda*x));

    return tmp<vectorField>
    (
        new vectorField
        (
            (1 - expLambdaX*Foam::cos(2*pi*y))*vector(1, 0, 0)
          + lambda/(2*pi)*expLambdaX*Foam::sin(2*pi*y)*vector(0, 1, 0)
        )
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

kovasznayFlowFvPatchVectorField::kovasznayFlowFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(p, iF),
    solution_("kovasznay")
{}


kovasznayFlowFvPatchVectorField::kovasznayFlowFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchVectorField(p, iF, dict),
    solution_(dict.lookupOrDefault<word>("solution", "kovasznay"))
{
    checkSolution();

    // Set the exact values now, so that the initial field is consistent
    fvPatchVectorField::operator=(exactVelocity(patch().Cf()));
}


kovasznayFlowFvPatchVectorField::kovasznayFlowFvPatchVectorField
(
    const kovasznayFlowFvPatchVectorField& pvf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchVectorField(pvf, p, iF, mapper),
    solution_(pvf.solution_)
{}


kovasznayFlowFvPatchVectorField::kovasznayFlowFvPatchVectorField
(
    const kovasznayFlowFvPatchVectorField& pvf
)
:
    fixedValueFvPatchVectorField(pvf),
    solution_(pvf.solution_)
{}


kovasznayFlowFvPatchVectorField::kovasznayFlowFvPatchVectorField
(
    const kovasznayFlowFvPatchVectorField& pvf,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(pvf, iF),
    solution_(pvf.solution_)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

kovasznayFlowFvPatchVectorField::~kovasznayFlowFvPatchVectorField()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void kovasznayFlowFvPatchVectorField::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    operator==(exactVelocity(patch().Cf()));

    fixedValueFvPatchVectorField::updateCoeffs();
}


autoPtr<CompactListList<vector>>
kovasznayFlowFvPatchVectorField::quadratureValues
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

    // Evaluate the exact velocity at all the quadrature points of the patch
    // in one call, so that the Reynolds number is looked up once
    vectorField points(sum(nQpPerFace));
    label i = 0;
    forAll(nQpPerFace, faceI)
    {
        const UList<vector>& facePoints = faceQuadPoints[faceI + start];

        forAll(facePoints, pointI)
        {
            points[i++] = facePoints[pointI];
        }
    }

    const vectorField velocity(exactVelocity(points));

    i = 0;
    forAll(nQpPerFace, faceI)
    {
        for (label pointI = 0; pointI < nQpPerFace[faceI]; ++pointI)
        {
            quadPointsValue[faceI][pointI] = velocity[i++];
        }
    }

    return tQuadPointsValue;
}


void kovasznayFlowFvPatchVectorField::write(Ostream& os) const
{
    os.writeKeyword("solution") << solution_ << token::END_STATEMENT << nl;

    fixedValueFvPatchVectorField::write(os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchVectorField,
    kovasznayFlowFvPatchVectorField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
