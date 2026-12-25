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

Class
    Foam::cylinderCurvedPatchGeometry

Description
    A circular cylinder as the true geometry of a boundary patch. A point of
    a flat face is projected along the radius through it, which gives the
    closest point of the cylinder.

    Example of the dictionary:
    \verbatim
        type        cylinder;
        origin      (0 0 0);    // a point on the axis
        axis        (0 0 1);    // direction of the axis
        radius      0.5;
    \endverbatim

SourceFiles
    cylinderCurvedPatchGeometry.C

Author
    Amirhossein Taran, UCD.

\*---------------------------------------------------------------------------*/

#ifndef cylinderCurvedPatchGeometry_H
#define cylinderCurvedPatchGeometry_H

#include "curvedPatchGeometry.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                Class cylinderCurvedPatchGeometry Declaration
\*---------------------------------------------------------------------------*/

class cylinderCurvedPatchGeometry
:
    public curvedPatchGeometry
{
    // Private data

        //- A point on the axis
        const point origin_;

        //- Unit vector along the axis
        const vector axis_;

        //- Radius
        const scalar radius_;


    // Private Member Functions

        //- Read the axis from the dictionary and return it as a unit vector
        static vector readAxis(const dictionary& dict);


public:

    //- Runtime type information
    TypeName("cylinder");


    // Constructors

        //- Construct from patch and dictionary
        cylinderCurvedPatchGeometry
        (
            const polyPatch& patch,
            const dictionary& dict
        );


    //- Destructor
    virtual ~cylinderCurvedPatchGeometry()
    {}


    // Member Functions

        //- Project the point x of a flat boundary face onto the cylinder
        virtual void project
        (
            const point& x,
            const vector& faceNormal,
            point& surfacePoint,
            vector& surfaceNormal,
            scalar& areaScale
        ) const;

        //- The cylinder is fixed in space
        virtual bool fixedInSpace() const
        {
            return true;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
