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

#include "taylorCouetteVelocityFvPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "fvMeshQuadrature.H"
#include "compatibilityFunctions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void taylorCouetteVelocityFvPatchVectorField::checkBoundaryData() const
{
    if (boundaryData_ != "exact" && boundaryData_ != "wall")
    {
        FatalErrorInFunction
            << "Unknown boundaryData " << boundaryData_ << " on patch "
            << patch().name() << ": use exact or wall"
            << exit(FatalError);
    }
}


void taylorCouetteVelocityFvPatchVectorField::readProperties()
{
    const IOdictionary properties
    (
        IOobject
        (
            "taylorCouetteProperties",
            db().time().constant(),
            db(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    innerRadius_ = readScalar(properties.lookup("innerRadius"));
    outerRadius_ = readScalar(properties.lookup("outerRadius"));
    innerOmega_ = readScalar(properties.lookup("innerOmega"));
    outerOmega_ = readScalar(properties.lookup("outerOmega"));

    if (innerRadius_ <= 0 || outerRadius_ <= innerRadius_)
    {
        FatalErrorInFunction
            << "The radii must satisfy 0 < innerRadius < outerRadius, but"
            << " innerRadius = " << innerRadius_ << " and outerRadius = "
            << outerRadius_ << exit(FatalError);
    }
}


tmp<vectorField> taylorCouetteVelocityFvPatchVectorField::velocity
(
    const vectorField& points
) const
{
    const scalarField x(points.component(vector::X));
    const scalarField y(points.component(vector::Y));
    const scalarField r(Foam::sqrt(sqr(x) + sqr(y)));

    scalarField uTheta(points.size());

    if (boundaryData_ == "wall")
    {
        const scalar rMid = 0.5*(innerRadius_ + outerRadius_);

        forAll(uTheta, pointI)
        {
            const scalar omega =
                r[pointI] < rMid ? innerOmega_ : outerOmega_;

            uTheta[pointI] = omega*r[pointI];
        }
    }
    else
    {
        const scalar R1Sqr = sqr(innerRadius_);
        const scalar R2Sqr = sqr(outerRadius_);
        const scalar A =
            (outerOmega_*R2Sqr - innerOmega_*R1Sqr)/(R2Sqr - R1Sqr);
        const scalar B =
            (innerOmega_ - outerOmega_)*R1Sqr*R2Sqr/(R2Sqr - R1Sqr);

        uTheta = A*r + B/r;
    }

    // The circumferential direction (-y, x) has length r. It is a concrete
    // field, so that the product below cannot reuse a temporary's storage
    const vectorField rETheta(-y*vector(1, 0, 0) + x*vector(0, 1, 0));

    return tmp<vectorField>(new vectorField(uTheta/r*rETheta));
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

taylorCouetteVelocityFvPatchVectorField::
taylorCouetteVelocityFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(p, iF),
    boundaryData_("exact"),
    innerRadius_(0),
    outerRadius_(0),
    innerOmega_(0),
    outerOmega_(0)
{
    readProperties();
}


taylorCouetteVelocityFvPatchVectorField::
taylorCouetteVelocityFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchVectorField(p, iF, dict),
    boundaryData_(dict.lookupOrDefault<word>("boundaryData", "exact")),
    innerRadius_(0),
    outerRadius_(0),
    innerOmega_(0),
    outerOmega_(0)
{
    checkBoundaryData();
    readProperties();

    // Set the values now, so that the initial field is consistent
    fvPatchVectorField::operator=(velocity(patch().Cf()));
}


taylorCouetteVelocityFvPatchVectorField::
taylorCouetteVelocityFvPatchVectorField
(
    const taylorCouetteVelocityFvPatchVectorField& pvf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchVectorField(pvf, p, iF, mapper),
    boundaryData_(pvf.boundaryData_),
    innerRadius_(pvf.innerRadius_),
    outerRadius_(pvf.outerRadius_),
    innerOmega_(pvf.innerOmega_),
    outerOmega_(pvf.outerOmega_)
{}


taylorCouetteVelocityFvPatchVectorField::
taylorCouetteVelocityFvPatchVectorField
(
    const taylorCouetteVelocityFvPatchVectorField& pvf
)
:
    fixedValueFvPatchVectorField(pvf),
    boundaryData_(pvf.boundaryData_),
    innerRadius_(pvf.innerRadius_),
    outerRadius_(pvf.outerRadius_),
    innerOmega_(pvf.innerOmega_),
    outerOmega_(pvf.outerOmega_)
{}


taylorCouetteVelocityFvPatchVectorField::
taylorCouetteVelocityFvPatchVectorField
(
    const taylorCouetteVelocityFvPatchVectorField& pvf,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(pvf, iF),
    boundaryData_(pvf.boundaryData_),
    innerRadius_(pvf.innerRadius_),
    outerRadius_(pvf.outerRadius_),
    innerOmega_(pvf.innerOmega_),
    outerOmega_(pvf.outerOmega_)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

taylorCouetteVelocityFvPatchVectorField::
~taylorCouetteVelocityFvPatchVectorField()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void taylorCouetteVelocityFvPatchVectorField::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    operator==(velocity(patch().Cf()));

    fixedValueFvPatchVectorField::updateCoeffs();
}


autoPtr<CompactListList<vector>>
taylorCouetteVelocityFvPatchVectorField::quadratureValues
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

    // Evaluate the velocity at all the quadrature points of the patch in one
    // call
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

    const vectorField values(velocity(points));

    i = 0;
    forAll(nQpPerFace, faceI)
    {
        for (label pointI = 0; pointI < nQpPerFace[faceI]; ++pointI)
        {
            quadPointsValue[faceI][pointI] = values[i++];
        }
    }

    return tQuadPointsValue;
}


void taylorCouetteVelocityFvPatchVectorField::write(Ostream& os) const
{
    os.writeKeyword("boundaryData") << boundaryData_
        << token::END_STATEMENT << nl;

    fixedValueFvPatchVectorField::write(os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchVectorField,
    taylorCouetteVelocityFvPatchVectorField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
