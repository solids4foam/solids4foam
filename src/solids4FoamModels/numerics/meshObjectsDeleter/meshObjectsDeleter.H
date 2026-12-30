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
    meshObjectsDeleter

Description
    Deletes the mesh objects of a mesh when it goes out of scope.

    foam-extend-4.1 builds later than the v4.1 release delete the mesh objects
    in the destructor of polyMesh. The generic
    MeshObject<fvMesh, Type>::deleteObject() then calls a virtual function of
    the fvMesh, which no longer exists, and the run can end with a
    segmentation fault. The owner of an fvMesh therefore holds an object of
    this class, declared directly after the mesh so that it is destroyed
    directly before it.

    The mesh objects are checked out of the registry of the mesh directly, and
    not with their deleteObject(), as some belong to another mesh, such as an
    faMesh, which may already be deleted.

    It does nothing on OpenFOAM, where the mesh objects are deleted with the
    registry of the mesh.

\*---------------------------------------------------------------------------*/

#ifndef meshObjectsDeleter_H
#define meshObjectsDeleter_H

#include "fvMesh.H"
#ifdef FOAMEXTEND
    #include "meshObjectBase.H"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class meshObjectsDeleter Declaration
\*---------------------------------------------------------------------------*/

class meshObjectsDeleter
{
    // Private data

        //- The mesh, or null if it belongs to another owner
        const fvMesh* meshPtr_;


    // Private Member Functions

        //- Disallow default bitwise copy construct
        meshObjectsDeleter(const meshObjectsDeleter&);

        //- Disallow default bitwise assignment
        void operator=(const meshObjectsDeleter&);


public:

    // Constructors

        //- Construct from a pointer to the mesh, which may be null
        explicit meshObjectsDeleter(const fvMesh* meshPtr)
        :
            meshPtr_(meshPtr)
        {}


    //- Destructor
    ~meshObjectsDeleter()
    {
        if (meshPtr_)
        {
            deleteMeshObjects(*meshPtr_);
        }
    }


    // Static Member Functions

        //- Delete the mesh objects of the mesh (foam-extend only)
        static void deleteMeshObjects(const fvMesh& mesh)
        {
#ifdef FOAMEXTEND
            const wordList objectNames(mesh.names<meshObjectBase>());

            forAll(objectNames, i)
            {
                // Deleting an object may delete others: look each one up
                HashTable<regIOobject*>::const_iterator iter =
                    mesh.find(objectNames[i]);

                if (iter != mesh.end())
                {
                    mesh.checkOut(*iter());
                }
            }
#endif
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
