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

#include "cylinderCurvedPatchGeometry.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(cylinderCurvedPatchGeometry, 0);
addToRunTimeSelectionTable
(
    curvedPatchGeometry,
    cylinderCurvedPatchGeometry,
    dictionary
);


// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

vector cylinderCurvedPatchGeometry::readAxis(const dictionary& dict)
{
    const vector axis(dict.lookup("axis"));

    if (mag(axis) < SMALL)
    {
        FatalErrorInFunction
            << "The axis " << axis << " of the cylinder has zero length"
            << exit(FatalError);
    }

    return axis/mag(axis);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

cylinderCurvedPatchGeometry::cylinderCurvedPatchGeometry
(
    const polyPatch&,
    const dictionary& dict
)
:
    curvedPatchGeometry(),
    origin_(dict.lookup("origin")),
    axis_(readAxis(dict)),
    radius_(readScalar(dict.lookup("radius")))
{
    if (radius_ < SMALL)
    {
        FatalErrorInFunction
            << "The radius " << radius_ << " of the cylinder is not positive"
            << exit(FatalError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void cylinderCurvedPatchGeometry::project
(
    const point& x,
    const vector& faceNormal,
    point& surfacePoint,
    vector& surfaceNormal,
    scalar& areaScale
) const
{
    // Parts of x along the axis and along the radius
    const vector d = x - origin_;
    const vector axial = (d & axis_)*axis_;
    const vector r = d - axial;
    const scalar rho = mag(r);

    if (rho < SMALL)
    {
        FatalErrorInFunction
            << "The point " << x << " is on the axis of the cylinder, so it"
            << " cannot be projected onto the cylinder" << exit(FatalError);
    }

    // Unit vector along the radius through x
    const vector er = r/rho;

    // Same position along the axis, moved along the radius to the cylinder
    surfacePoint = origin_ + axial + radius_*er;

    // The normal of the cylinder is along the radius, and points out of the
    // domain as the face normal does
    const scalar cosTheta = er & faceNormal;
    surfaceNormal = cosTheta > 0 ? er : -er;

    // Seen along the radius, an area of the face shrinks by the cosine of the
    // angle between the two normals. Moving it from rho to the cylinder then
    // scales its length around the axis by radius/rho
    areaScale = (radius_/rho)*mag(cosTheta);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
