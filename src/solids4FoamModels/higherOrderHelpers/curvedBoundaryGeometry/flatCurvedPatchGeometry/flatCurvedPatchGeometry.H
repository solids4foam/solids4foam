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
    Foam::flatCurvedPatchGeometry

Description
    A boundary patch whose true geometry is that of its flat faces. A point
    of a face is its own surface point, with the normal of the face and an
    area scale of one.

    Example of the dictionary:
    \verbatim
        type        flat;
    \endverbatim

SourceFiles
    flatCurvedPatchGeometry.C

Author
    Amirhossein Taran, UCD.

\*---------------------------------------------------------------------------*/

#ifndef flatCurvedPatchGeometry_H
#define flatCurvedPatchGeometry_H

#include "curvedPatchGeometry.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                  Class flatCurvedPatchGeometry Declaration
\*---------------------------------------------------------------------------*/

class flatCurvedPatchGeometry
:
    public curvedPatchGeometry
{
public:

    //- Runtime type information
    TypeName("flat");


    // Constructors

        //- Construct from patch and dictionary
        flatCurvedPatchGeometry
        (
            const polyPatch& patch,
            const dictionary& dict
        );


    //- Destructor
    virtual ~flatCurvedPatchGeometry()
    {}


    // Member Functions

        //- Return the point x of a flat boundary face as its surface point
        virtual void project
        (
            const point& x,
            const vector& faceNormal,
            point& surfacePoint,
            vector& surfaceNormal,
            scalar& areaScale
        ) const;

        //- The geometry follows the faces of the patch
        virtual bool fixedInSpace() const
        {
            return false;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
