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
    Foam::curvedBoundaryGeometry

Description
    The true geometry of the curved boundary patches of a mesh, for
    higher-order reconstructions.

    The geometry of a curved patch is a curvedPatchGeometry, selected by the
    entry of the patch in the optional dictionary curvedBoundaryDict, in the
    constant directory of the mesh region. A patch that is not listed there
    is flat. It is an error if a name in the dictionary is not a patch of the
    mesh.

    Example of constant/curvedBoundaryDict:
    \verbatim
        inner
        {
            type        cylinder;
            origin      (0 0 0);
            axis        (0 0 1);
            radius      0.5;
        }
    \endverbatim

    A geometry that is fixed in space, e.g. a cylinder, describes its patch
    only where the patch was when the geometry was set. It is an error if the
    points of such a patch move. The geometry is set when this object is
    created and again after a change of the mesh topology, so a motion of the
    patch before either of these is not detected.

SourceFiles
    curvedBoundaryGeometry.C

Author
    Amirhossein Taran, UCD.

\*---------------------------------------------------------------------------*/

#ifndef curvedBoundaryGeometry_H
#define curvedBoundaryGeometry_H

#include "MeshObject.H"
#include "PtrList.H"
#include "curvedPatchGeometry.H"
#include "fvMesh.H"
#include "pointField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class mapPolyMesh;

/*---------------------------------------------------------------------------*\
                  Class curvedBoundaryGeometry Declaration
\*---------------------------------------------------------------------------*/

class curvedBoundaryGeometry
:
#ifdef FOAMEXTEND
    public MeshObject<fvMesh, curvedBoundaryGeometry>
#else
    public MeshObject
    <
        fvMesh,
        UpdateableMeshObject,
        curvedBoundaryGeometry
    >
#endif
{
    // Private data

        //- Geometry of the curved patches, by patch name
        const dictionary dict_;

        //- Geometry of each patch. Not set for a patch that is not listed in
        //  the dictionary, which is flat
        mutable PtrList<curvedPatchGeometry> patchGeometries_;

        //- Points of each patch whose geometry is fixed in space, as they
        //  were when the geometry was set. Empty for the other patches
        mutable List<pointField> fixedPatchPoints_;


    // Private Member Functions

        //- Read the optional dictionary of the mesh region
        static dictionary readDict(const fvMesh& mesh);

        //- Return the current points of a patch
        pointField patchPoints(const label patchI) const;

        //- Set the geometry of the patches listed in the dictionary
        void setGeometries() const;

        //- Stop if the points of a patch have moved whose geometry is fixed
        //  in space
        void checkFixedPatches() const;

        //- Disallow default bitwise copy construct
        curvedBoundaryGeometry(const curvedBoundaryGeometry&);

        //- Disallow default bitwise assignment
        void operator=(const curvedBoundaryGeometry&);


public:

    //- Runtime type information
    TypeName("curvedBoundaryGeometry");


    // Constructors

        //- Construct from mesh, reading the optional dictionary
        explicit curvedBoundaryGeometry(const fvMesh& mesh);

        //- Construct from mesh and the dictionary of the curved patches
        curvedBoundaryGeometry(const fvMesh& mesh, const dictionary& dict);


    //- Destructor
    virtual ~curvedBoundaryGeometry();


    // Member Functions

        //- Return the geometry of each patch. Not set for a patch that is
        //  not listed in the dictionary, which is flat
        const PtrList<curvedPatchGeometry>& patchGeometries() const
        {
            return patchGeometries_;
        }

#ifdef FOAMEXTEND
        //- Stop if a patch has moved whose geometry is fixed in space
        virtual bool movePoints() const;

        //- Set the geometry again after a topology change
        virtual bool updateMesh(const mapPolyMesh& mpm) const;

        //- Delete from the registry without dispatching through an fvMesh
        //  whose derived lifetime has ended during polyMesh destruction
        virtual bool deleteObject() const;
#else
        //- Stop if a patch has moved whose geometry is fixed in space
        virtual bool movePoints();

        //- Set the geometry again after a topology change
        virtual void updateMesh(const mapPolyMesh& mpm);
#endif
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
