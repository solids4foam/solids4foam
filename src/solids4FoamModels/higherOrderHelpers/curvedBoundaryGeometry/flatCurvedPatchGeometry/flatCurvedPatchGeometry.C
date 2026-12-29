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

#include "flatCurvedPatchGeometry.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(flatCurvedPatchGeometry, 0);
addToRunTimeSelectionTable
(
    curvedPatchGeometry,
    flatCurvedPatchGeometry,
    dictionary
);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

flatCurvedPatchGeometry::flatCurvedPatchGeometry
(
    const polyPatch&,
    const dictionary&
)
:
    curvedPatchGeometry()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void flatCurvedPatchGeometry::project
(
    const point& x,
    const vector& faceNormal,
    point& surfacePoint,
    vector& surfaceNormal,
    scalar& areaScale
) const
{
    surfacePoint = x;
    surfaceNormal = faceNormal;
    areaScale = 1;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
