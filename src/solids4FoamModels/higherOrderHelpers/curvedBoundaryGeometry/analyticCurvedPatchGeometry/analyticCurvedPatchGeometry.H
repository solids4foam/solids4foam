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
    Foam::analyticCurvedPatchGeometry

Description
    An analytic surface, given as a searchableSurface, as the true geometry
    of a boundary patch. A point of a flat face is projected onto the closest
    point of the surface.

    A searchableSurface gives the closest point and the normal there, but
    not the area scale, which is found here by differentiating the projection
    in the plane of the face, with central differences. The step is small
    against the shortest edge of the patch, as the faces must resolve the
    curvature of the surface. It is found from the whole patch, on all
    processors, so that the area scale does not depend on the decomposition.
    In parallel, the geometry must therefore be constructed on every
    processor. The round-off error of the area scale is about the machine
    precision times the size of the coordinates over the step, so it grows on
    a patch with edges that are many orders shorter than the domain.

    Example of the dictionary, where the entries after "surface" are those of
    the searchableSurface:
    \verbatim
        type        analytic;
        surface     searchableCylinder;
        point1      (0 0 -1);
        point2      (0 0 1);
        radius      0.5;
    \endverbatim

    The surface must extend beyond the patch. The end caps of a
    searchableCylinder, for example, are part of that surface, so its end
    points must lie well outside the patch.

SourceFiles
    analyticCurvedPatchGeometry.C

Author
    Amirhossein Taran, UCD.

\*---------------------------------------------------------------------------*/

#ifndef analyticCurvedPatchGeometry_H
#define analyticCurvedPatchGeometry_H

#include "curvedPatchGeometry.H"
#include "searchableSurface.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                Class analyticCurvedPatchGeometry Declaration
\*---------------------------------------------------------------------------*/

class analyticCurvedPatchGeometry
:
    public curvedPatchGeometry
{
    // Private data

        //- The surface
        const autoPtr<searchableSurface> surfacePtr_;

        //- Step of the central differences of the projection
        const scalar step_;


    // Private Member Functions

        //- Return the step of the central differences, which is small
        //  against the shortest edge of the patch on all processors
        static scalar differenceStep(const polyPatch& patch);


public:

    //- Runtime type information
    TypeName("analytic");


    // Constructors

        //- Construct from patch and dictionary
        analyticCurvedPatchGeometry
        (
            const polyPatch& patch,
            const dictionary& dict
        );


    //- Destructor
    virtual ~analyticCurvedPatchGeometry()
    {}


    // Member Functions

        //- Project the point x of a flat boundary face onto the closest
        //  point of the surface
        virtual void project
        (
            const point& x,
            const vector& faceNormal,
            point& surfacePoint,
            vector& surfaceNormal,
            scalar& areaScale
        ) const;

        //- The surface is fixed in space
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
