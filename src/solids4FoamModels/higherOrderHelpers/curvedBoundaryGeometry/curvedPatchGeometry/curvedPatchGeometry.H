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
    Foam::curvedPatchGeometry

Description
    Abstract interface for run-time selectable descriptions of the true,
    curved geometry of a boundary patch, for higher-order reconstructions.

    The faces of a mesh patch are flat, so on a curved boundary their points
    lie off the true surface. A curvedPatchGeometry maps a point of a flat
    boundary face to the matching point of the true surface, and gives the
    normal of the surface there and the area scale between the face and the
    surface.

SourceFiles
    curvedPatchGeometry.C

Author
    Amirhossein Taran, UCD.

\*---------------------------------------------------------------------------*/

#ifndef curvedPatchGeometry_H
#define curvedPatchGeometry_H

#include "autoPtr.H"
#include "dictionary.H"
#include "point.H"
#include "polyPatch.H"
#include "runTimeSelectionTables.H"
#include "typeInfo.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class curvedPatchGeometry Declaration
\*---------------------------------------------------------------------------*/

class curvedPatchGeometry
{
public:

    //- Runtime type information
    TypeName("curvedPatchGeometry");


    // Declare run-time constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            curvedPatchGeometry,
            dictionary,
            (
                const polyPatch& patch,
                const dictionary& dict
            ),
            (patch, dict)
        );


    // Constructors

        //- Construct null
        curvedPatchGeometry()
        {}


    // Selectors

        //- Create the geometry of a patch, of type "type" in its dictionary
        static autoPtr<curvedPatchGeometry> New
        (
            const polyPatch& patch,
            const dictionary& dict
        );


    //- Destructor
    virtual ~curvedPatchGeometry()
    {}


    // Member Functions

        //- Project the point x of a flat boundary face onto the surface.
        //  faceNormal is the unit normal of the face, out of the domain.
        //  Return the matching point of the surface, the unit normal of the
        //  surface there, out of the domain, and the area scale, which is
        //  the area of the surface per unit area of the face at x
        virtual void project
        (
            const point& x,
            const vector& faceNormal,
            point& surfacePoint,
            vector& surfaceNormal,
            scalar& areaScale
        ) const = 0;

        //- Return true if the geometry is fixed in space, so that it
        //  describes the patch only while the points of the patch do not
        //  move
        virtual bool fixedInSpace() const = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
