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
    Foam::leastSquaresS4fVectors

Description
    Least-squares gradient scheme vectors

    The vectors depend on the patches whose face values enter the stencil,
    useBoundaryFaceValues, which differ between fields. Each field therefore
    has its own object, registered on the mesh under the name given to New().

    OpenFOAM.com has mesh objects with a name. The MeshObject template of
    OpenFOAM.org and foam-extend registers one object per class and mesh, so
    this class derives there from the base class of the mesh objects, which
    takes a name, and defines New() itself.

    When the mesh moves, the vectors are not calculated in movePoints() but at
    their next use. The mesh is not complete inside movePoints(): the
    foam-extend-4.1 release moves the mesh objects before fvMesh clears its
    interpolation weights, so that mesh.weights() still returns the weights
    of the previous configuration there.

    The functions that return stored data (pVectors(), nVectors(),
    wideCells(), wideStencil(), wideStencilValues() and wideVectors()) may
    therefore recalculate the vectors after a mesh move. The calculation
    includes parallel communication, so every processor must call them at the
    same point: not inside a loop over local faces or patches, and not under a
    condition that differs between processors.

SourceFiles
    leastSquaresS4fVectors.C

\*---------------------------------------------------------------------------*/

#ifndef leastSquaresS4fVectors_H
#define leastSquaresS4fVectors_H

#include "MeshObject.H"
#include "fvMesh.H"
#include "surfaceFields.H"
#include "vectorList.H"
#ifdef OPENFOAM_COM
    #include "mapDistribute.H"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Class leastSquaresS4fVectors Declaration
\*---------------------------------------------------------------------------*/

class leastSquaresS4fVectors
:
#if defined(OPENFOAM_COM)
    public MeshObject<fvMesh, MoveableMeshObject, leastSquaresS4fVectors>
#elif defined(OPENFOAM_ORG)
    public MoveableMeshObject<fvMesh>
#else
    public meshObjectBase,
    public regIOobject
#endif
{
    // Private data

#ifndef OPENFOAM_COM
        //- Reference to the mesh
        const fvMesh& mesh_;

#endif
        //- Use boundary face values for patches
        const boolList useBoundaryFaceValues_;

        //- Least-squares gradient vectors
        mutable surfaceVectorField pVectors_;
        mutable surfaceVectorField nVectors_;

        //- Cells whose face stencil is rank-deficient and which instead use
        //  the wider point-cell (vertex-neighbour) stencil
        mutable labelList wideCells_;

        //- For each cell in wideCells_, the cells sharing at least one point
        mutable labelListList wideStencil_;

        //- For each cell in wideCells_, the least-squares vector of each
        //  cell in wideStencil_
        mutable List<vectorList> wideVectors_;

#ifdef OPENFOAM_COM
        //- Distribution map for point neighbours on other processors. It and
        //  wideStencil_ depend only on the mesh topology and the materials, so
        //  they are kept when the points move, unless wideCells_ changes
        mutable autoPtr<mapDistribute> wideMap_;

#endif

        //- Number of cells that remained rank-deficient after widening the
        //  stencil when the warning was last issued. The vectors are
        //  recomputed on every mesh change, so the warning is repeated only
        //  if this number grows
        mutable label nRankDeficientWarned_;

        //- False if the mesh has moved since the vectors were calculated
        mutable bool upToDate_;


    // Private Member Functions

        //- Construct Least-squares gradient vectors
        void calcLeastSquaresVectors() const;

        //- Calculate the vectors if the mesh has moved since they were
        //  calculated. Every function that returns stored data calls this
        //  first
        void update() const
        {
            if (!upToDate_)
            {
                calcLeastSquaresVectors();
            }
        }

        //- Collect values in the compact indexing of wideStencil_, without
        //  updating the vectors: also used while they are calculated
        template<class Type>
        tmp<Field<Type>> collectWideStencilValues
        (
            const Field<Type>& values
        ) const
        {
#ifdef OPENFOAM_COM
            if (wideMap_.valid())
            {
                tmp<Field<Type>> tValues
                (
                    new Field<Type>(wideMap_().constructSize(), Zero)
                );
                Field<Type>& gathered = tValues.ref();

                forAll(values, i)
                {
                    gathered[i] = values[i];
                }

                wideMap_().distribute(gathered);
                return tValues;
            }
#endif
            return tmp<Field<Type>>(values);
        }

#ifdef OPENFOAM_COM
        //- Build the wide stencil across processor interfaces, and its
        //  distribution map
        void makeDistributedWideStencil(const labelList& materialID) const;
#endif

        //- Replace the face stencil by the wider point-cell stencil in cells
        //  where the face stencil does not span three directions
        //  Takes the assembled (not yet inverted) face-stencil dd tensor
        void calcWideStencilVectors(const symmTensorField& dd) const;


public:

    // Declare name of the class and its debug switch
    TypeName("leastSquaresS4fVectors");


    // Constructors

        //- Construct given the object name, fvMesh and the
        //  useBoundaryFaceValues flags
        leastSquaresS4fVectors
        (
            const word& objName,
            const fvMesh& mesh,
            const boolList& useBoundaryFaceValues
        );


#ifndef OPENFOAM_COM
    // Selectors

        //- Return the vectors registered under the given name, and construct
        //  them from the useBoundaryFaceValues flags if there are none
        static const leastSquaresS4fVectors& New
        (
            const word& objName,
            const fvMesh& mesh,
            const boolList& useBoundaryFaceValues
        );


#endif
    //- Destructor
    virtual ~leastSquaresS4fVectors();


    // Member functions

#ifndef OPENFOAM_COM
        //- Return the mesh
        const fvMesh& mesh() const
        {
            return mesh_;
        }

        //- Nothing to write
        virtual bool writeData(Ostream&) const
        {
            return true;
        }

#endif

        //- Return reference to owner least square vectors
        const surfaceVectorField& pVectors() const
        {
            update();
            return pVectors_;
        }

        //- Return reference to neighbour least square vectors
        const surfaceVectorField& nVectors() const
        {
            update();
            return nVectors_;
        }

        //- Return a const-access to the boundary face values for patches
        const boolList& useBoundaryFaceValues() const
        {
            return useBoundaryFaceValues_;
        }

        //- Return the cells using the wider point-cell stencil
        const labelList& wideCells() const
        {
            update();
            return wideCells_;
        }

        //- Return the point-cell stencil of each cell in wideCells(). The
        //  entries are indices into the list returned by wideStencilValues():
        //  they can refer to cells on other processors, so they must not be
        //  used to index a local cell field
        const labelListList& wideStencil() const
        {
            update();
            return wideStencil_;
        }

        //- Collect values in the compact indexing of wideStencil()
        template<class Type>
        tmp<Field<Type>> wideStencilValues(const Field<Type>& values) const
        {
            update();
            return collectWideStencilValues(values);
        }

        //- Return the least-squares vectors of each cell in wideCells()
        const List<vectorList>& wideVectors() const
        {
            update();
            return wideVectors_;
        }

        //- Return true if the normal matrix dd of a stencil is
        //  rank-deficient or ill-conditioned, i.e. its smallest eigenvalue is
        //  below a fixed fraction of its largest. The test is scale-free and
        //  does not use eigenValues(symmTensor), which fails on small cells
        //  and on repeated eigenvalues. emptyDirs is the unit tensor of the
        //  empty directions of a 2-D mesh, which are filled before testing.
        //  The smallest and largest eigenvalues tested are returned
        static bool illConditioned
        (
            const symmTensor& dd,
            const symmTensor& emptyDirs,
            scalar& lambdaMin,
            scalar& lambdaMax
        );

        //- Mark the vectors as out of date when the mesh moves. They are
        //  calculated at their next use
#ifdef OPENFOAM_NOT_EXTEND
        virtual bool movePoints();
#else
        virtual bool movePoints() const;

        //- Update after topo change
        //  Delete this object, so that the vectors are constructed for the
        //  new mesh at their next use
        virtual bool updateMesh(const mapPolyMesh&) const;

        //- Remove this object from the registry, which deletes it
        virtual bool deleteObject() const;
#endif
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
