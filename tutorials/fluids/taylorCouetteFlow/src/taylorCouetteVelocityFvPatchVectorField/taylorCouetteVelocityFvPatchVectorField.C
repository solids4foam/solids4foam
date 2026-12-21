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
    if
    (
        boundaryData_ != "exact"
     && boundaryData_ != "wall"
     && boundaryData_ != "curvedWall"
    )
    {
        FatalErrorInFunction
            << "Unknown boundaryData " << boundaryData_ << " on patch "
            << patch().name() << ": use exact, wall or curvedWall"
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

    // curvedWall gives the wall velocity at the patch points, as wall does
    if (boundaryData_ == "wall" || boundaryData_ == "curvedWall")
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


void taylorCouetteVelocityFvPatchVectorField::patchQuadraturePoints
(
    const fvMeshQuadrature& quad,
    labelList& nPoints,
    vectorField& points
) const
{
    // Quadrature points are indexed by global face labels
    auto& faceQuadPoints = compactListListCRef(quad.faceQuadPoints());

    const label start = patch().patch().start();

    nPoints.setSize(size());
    forAll(nPoints, faceI)
    {
        nPoints[faceI] = faceQuadPoints[faceI + start].size();
    }

    points.setSize(sum(nPoints));
    label i = 0;
    forAll(nPoints, faceI)
    {
        const UList<vector>& facePoints = faceQuadPoints[faceI + start];

        forAll(facePoints, pointI)
        {
            points[i++] = facePoints[pointI];
        }
    }
}


tmp<vectorField> taylorCouetteVelocityFvPatchVectorField::wallProjection
(
    const vectorField& points
) const
{
    const scalar rMid = 0.5*(innerRadius_ + outerRadius_);

    tmp<vectorField> tprojected(new vectorField(points));
    vectorField& projected = tmpRef(tprojected);

    forAll(projected, pointI)
    {
        point& x = projected[pointI];
        const scalar r = Foam::sqrt(sqr(x.x()) + sqr(x.y()));
        const scalar R = r < rMid ? innerRadius_ : outerRadius_;

        // Scale the components normal to the axis, keeping z
        x.x() *= R/r;
        x.y() *= R/r;
    }

    return tprojected;
}


autoPtr<CompactListList<vector>>
taylorCouetteVelocityFvPatchVectorField::perFace
(
    const labelList& nPoints,
    const vectorField& values
)
{
    autoPtr<CompactListList<vector>> tresult
    (
        new CompactListList<vector>(nPoints)
    );
    CompactListList<vector>& result = autoPtrRef(tresult);

    label i = 0;
    forAll(nPoints, faceI)
    {
        for (label pointI = 0; pointI < nPoints[faceI]; ++pointI)
        {
            result[faceI][pointI] = values[i++];
        }
    }

    return tresult;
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
    labelList nPoints;
    vectorField points;
    patchQuadraturePoints(quad, nPoints, points);

    // Evaluate the velocity at all the quadrature points of the patch in one
    // call
    return perFace(nPoints, velocity(points));
}


autoPtr<CompactListList<point>>
taylorCouetteVelocityFvPatchVectorField::wallPoints
(
    const fvMeshQuadrature& quad
) const
{
    if (boundaryData_ != "curvedWall")
    {
        return autoPtr<CompactListList<point>>();
    }

    labelList nPoints;
    vectorField points;
    patchQuadraturePoints(quad, nPoints, points);

    return perFace(nPoints, wallProjection(points));
}


autoPtr<CompactListList<vector>>
taylorCouetteVelocityFvPatchVectorField::wallValues
(
    const fvMeshQuadrature& quad
) const
{
    if (boundaryData_ != "curvedWall")
    {
        return autoPtr<CompactListList<vector>>();
    }

    labelList nPoints;
    vectorField points;
    patchQuadraturePoints(quad, nPoints, points);

    // On the cylinders, the wall rule of velocity() gives omega R
    return perFace(nPoints, velocity(wallProjection(points)));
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
