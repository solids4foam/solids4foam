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
    leastSquaresStencil

Description
    Constructs cell- and face-centred stencils for least-squares
    reconstruction using a nearest-neighbour strategy.

    The candidates of a face stencil are collected by a layered walk
    through cell neighbours, from the face's cells, until there are enough
    of them (stencilOverSampleFactor times the stencil size); the stencil is
    then the nearest of them to the face centre, with any candidate as near as
    the last one within a relative tolerance (stencilDistanceTolerance), so
    that cells at equal distances are all in the stencil or all out.
    With more than one material the walk keeps to one connected region of
    one material.

    In parallel the walk continues across processor faces in global
    numbering, so that a stencil holds the cells of the serial one whatever
    the decomposition. Remote candidates are first found with spatial
    bounding boxes (each processor's faces, grown by a multiple of the
    first-halo depth), and their centres and neighbours are exchanged once.
    When a walk reaches a cell beyond them, they are searched for again
    further out. Remote stencil entries are stored using global indices.

    Stencils can be enlarged after they are built (see setStencilSizes), which
    the adaptive enlargement of poorly conditioned stencils uses. An enlarged
    stencil keeps the cells of the stencil as first built, and the nearest
    further cells found by the same walk are added to them.

    Face-centred stencils are constructed first, and corresponding
    cell-centred stencils are subsequently assembled by combining the
    surrounding face stencils. Although constructing cell stencils directly
    would reduce the total number of stencil builds, the current approach
    was chosen for improved robustness, particularly for faces near
    processor boundaries and other geometrically challenging regions.

    The resulting stencils are intended for high-order least-squares gradient
    and reconstruction operators in solids4foam, with explicit support for
    parallel execution.

SourceFile
    leastSquaresStencil.C
    leastSquaresStencilTemplates.C

Author
    Ivan Batistic, UCD.
    Philip Cardiff, UCD.

\*---------------------------------------------------------------------------*/

#ifndef leastSquaresStencil_H
#define leastSquaresStencil_H

#include "Map.H"
#include "Field.H"
#include "tmp.H"
#include "globalIndex.H"
#include "orientedBoundBox.H"
#include "CompactListList.H"
#include "boolList.H"
#include "FixedList.H"
#include "Tuple2.H"
#include "compatibilityFunctions.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward Declarations
class dictionary;
class fvMesh;


class leastSquaresStencil
{
public:

    // Public data types

        //- The lists of stencils
        enum stencilFamily
        {
            FACES,
            INTERFACE_NEIGHBOUR_FACES,
            CELLS
        };

private:

    // Private data

        //- Store reference to the mesh
        const fvMesh& mesh_;

        //- Global cell addressing object for converting between local and
        //  global indices
        const globalIndex globalCells_;

        //- First halo depth is multiplied with this number to get estimation
        //  of multi-layer thickness
        const scalar haloDepthScale_;

        //- Relative tolerance on the squared distance within which cells are
        //  equally distant, and so all in a stencil or all out
        const scalar stencilDistanceTolerance_;

        //- The cell layers of a face stencil are collected until there are
        //  this many times N_ candidates
        const scalar stencilOverSampleFactor_;

        //- Stencil size for faces
        const label N_;

         //- Stencil size for cells
        const label Nc_;

        //- Face-centred least-squares stencils (global cell IDs)
        mutable autoPtr<CompactListList<label>> facesStencilPtr_;

        //- Cell-centred least-squares stencils assembled from face stencils
        //  (global cell IDs)
        mutable autoPtr<CompactListList<label>> cellsStencilPtr_;

        //- Remote (off-processor) cells referenced by stencils, grouped
        //  per processor
        mutable autoPtr<List<labelList>> remoteCellsPerProcPtr_;

        //- Geometric centres corresponding to remoteCellsPerProc
        mutable autoPtr<List<vectorField>> remoteCentresPerProcPtr_;

        //- Remote cell centres stored in a global cell id map
        mutable autoPtr<Map<vector>> remoteCentresMapPtr_;

        //- Remote cell location in remoteCellsPerProc mapped to global index
        //  First value in list is proc ID and second value represents index
        mutable autoPtr<Map<FixedList<label, 2>>> remoteCellLocationPtr_;

        //- With more than one material, the material region of every local
        //  cell: a global label for each connected region of one material
        //  (regionSplit, blocked at the faces between two materials).
        //  Empty with a single material.
        //  The stencils are restricted to one region, so that no
        //  reconstruction mixes two materials, nor two disconnected parts of
        //  one material. A region rather than a material, so that a stencil
        //  reached by distance across processors and one reached by
        //  neighbour layers within a processor are filtered alike
        mutable autoPtr<labelList> cellRegionPtr_;

        //- Whether the case has more than one material, the same on every
        //  rank. Set with cellRegionPtr_: an empty region list is not
        //  enough to tell, as a rank may hold no cells
        mutable bool multiMaterial_;

        //- Whether each face (internal and boundary) lies between two
        //  materials, empty with a single material. Set with cellRegionPtr_
        mutable autoPtr<boolList> materialInterfaceFacePtr_;

        //- The material region of each remote stencil candidate, by global
        //  cell index, exchanged with the candidates' cell centres
        mutable autoPtr<Map<label>> remoteRegionPtr_;

        //- Region whose cells build each face stencil, or -1 everywhere
        //  with a single material: the face owner's (the neighbour's is used
        //  for the neighbour-side stencils of the faces between two
        //  materials)
        mutable autoPtr<labelList> faceRegionPtr_;

        //- Face stencils of the neighbour side of the material interfaces:
        //  for a face between two materials, the stencil built from its
        //  neighbour's material; empty for every other face
        mutable autoPtr<CompactListList<label>>
            interfaceNeighbourFacesStencilPtr_;

        //- In parallel, for each boundary face (indexed from the first
        //  boundary face): the global index of the cell on the other side of
        //  a processor face, unless the face lies between two materials, and
        //  -1 for every other face
        mutable autoPtr<labelList> coupledFaceNeighbourPtr_;

        //- In parallel, the neighbours of each remote stencil candidate
        //  (in its own material region, with more than one material), in
        //  global indices, through internal and processor faces alike. Held
        //  only while the face stencils are built
        mutable autoPtr<Map<labelList>> remoteRegionNeighboursPtr_;

        //- The cell centre of each remote stencil candidate, by global cell
        //  index. Held only while the face stencils are built
        mutable autoPtr<Map<vector>> remoteCandidateCentresPtr_;

        //- Number of face stencils on this rank whose neighbour walk reached
        //  a remote cell that was not exchanged as a candidate
        mutable label nIncompleteWalks_;

        //- Keep the data of the search for the remote stencil candidates
        //  once the face stencils are built, so that stencils can be
        //  enlarged (see retainSearchData)
        mutable bool retainSearchData_;

        //- Average depth of the first halo of each neighbouring processor
        mutable List<scalar> neighbourHaloDepth_;

        //- Number of first-halo depths within which the remote candidates
        //  were last searched for
        mutable scalar haloScale_;

        //- Number of times the halo scale has been increased
        mutable label nHaloIncreases_;

        //- Whether the remote candidates are taken from the whole mesh
        mutable bool wholeMeshHalo_;

        //- All remote stencil candidates of each processor, in global
        //  indices. Held only while the stencils are built and enlarged
        mutable autoPtr<List<labelList>> remoteCandidatesPerProcPtr_;

        //- Cell centres corresponding to remoteCandidatesPerProc
        mutable autoPtr<List<vectorField>> remoteCandidateCentresPerProcPtr_;

        //- The enlarged stencils of each family as they were first built, by
        //  face or cell. Held only while the stencils are enlarged
        mutable FixedList<Map<labelList>, 3> originalStencils_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        leastSquaresStencil(const leastSquaresStencil&) = delete;

        //- Disallow default bitwise assignment
        void operator=(const leastSquaresStencil&) = delete;

        //- Calculate oriented bounding box for owned cells
        orientedBoundBox calcOwnedCellsBox() const;

        //- Calculate oriented bounding box for owned faces
        orientedBoundBox calcOwnedFacesBox() const;

        //- Get average depth of first-halo cells for each processors
        List<scalar> calcFirstHaloDepth() const;

        //- Calculate the material region of every local cell (empty with a
        //  single material) and mark the material interface faces. A
        //  material interface may lie on internal faces and on plain
        //  processor faces; one on a cyclic or processorCyclic face (or, on
        //  foam-extend, on a processor face decomposed from a cyclic) is
        //  refused
        void calcCellRegion() const;

        //- Calculate the processor face neighbours
        void calcCoupledFaceNeighbours() const;

        //- The processor face neighbours
        const labelList& coupledFaceNeighbour() const;

        //- In parallel, collect the cell centres and neighbours of the
        //  remote stencil candidates, and with more than one material their
        //  material regions
        void calcRemoteRegions
        (
            const List<labelList>& remoteCells,
            const List<vectorField>& remoteCellsCentres,
            const labelList& procToQuery
        ) const;

        //- Calculate the face region list
        void calcFaceRegion() const;

        //- The material region of the local cells, empty with a single
        //  material
        const labelList& cellRegion() const;

        //- Whether the case has more than one material, on every rank
        bool multiMaterial() const;

        //- Material region of a cell given in global numbering: a local
        //  cell or a remote stencil candidate (-1 with a single material)
        label regionOfGlobalCell(const label globalCellID) const;

        //- Check processor overlap between bounding box for remote processors
        /// cells and bounding box for local processor faces
        labelList checkProcessorOverlap
        (
            const List<orientedBoundBox>& allOwnedCellsBox,
            const List<orientedBoundBox>& allOwnedFacesBox
        ) const;

        //- Get remote cells candidates for stencil construction
        List<labelList> remoteCandidates
        (
            const List<orientedBoundBox>& allOwnedFacesBox,
            const labelList& procToQuery
        ) const;

        //- For the remote candidates of each processor, the values of a
        //  cell field on that processor (e.g. its cell centres)
        template<class Type>
        List<Field<Type>> remoteCandidatesValues
        (
            const List<labelList>& remoteCandidates,
            const labelList& procToQuery,
            const UList<Type>& localValues
        ) const;

        //- Get cell centre for remote candidates
        List<vectorField> remoteCandidatesCellCentres
        (
            const List<labelList>& remoteCandidates,
            const labelList& procToQuery
        ) const;

        //- Build the stencil of a face. Its cells are of the face's material
        //  region (faceRegion), or of region stencilRegion when that is
        //  given (>= 0)
        labelList buildFacesStencil
        (
            const label faceI,
            const label stencilRegion = -1
        ) const;

        //- Build the stencil of a face in parallel: the cells are collected
        //  by walking through neighbours (of the stencil's material region,
        //  -1 for any), across processor faces as within a processor, so
        //  the candidates are those of the serial walk
        labelList buildParallelFacesStencil
        (
            const label faceI,
            const label stencilRegion,
            const label nbOfCandidates
        ) const;

        //- The cells from which the stencil of a face is walked, in global
        //  indices: the cells of the face that are in the stencil's material
        //  region (-1 for any), across a processor face too
        labelList faceSeedCells
        (
            const label faceI,
            const label stencilRegion
        ) const;

        //- Collect stencil candidates by walking through neighbours (of the
        //  stencil's material region, -1 for any) from the seed cells, across
        //  processor faces as within a processor, in complete layers until
        //  there are nbOfCandidates of them. Returns the candidates, in
        //  global indices, with their squared distance to centre, nearest
        //  first. incomplete is set if the walk reached a remote cell that
        //  was not exchanged as a candidate
        void walkCandidates
        (
            const point& centre,
            const labelUList& seedCells,
            const label stencilRegion,
            const label nbOfCandidates,
            List<Tuple2<label, scalar>>& dist,
            bool& incomplete
        ) const;

        //- Build the stencil of a face or cell with the requested size N
        //  from its stencil as first built: the original cells are kept and
        //  the nearest further candidates are added to them, with any
        //  candidate as near as the last one added. If there are not enough
        //  candidates, all of them are added
        labelList buildEnlargedStencil
        (
            const stencilFamily family,
            const label row,
            const label N,
            const labelUList& originalStencil
        ) const;

        //- Replace the given rows of a stencil list
        static void replaceStencilRows
        (
            autoPtr<CompactListList<label>>& stencilsPtr,
            const labelUList& rows,
            const List<labelList>& newStencils
        );

        //- Search further out for the remote candidates, after
        //  nIncomplete stencil walks reached a cell beyond them: a few times
        //  twice as far, then over the whole mesh, which completes every walk
        void increaseHaloScale(const label nIncomplete) const;

        //- Exchange the remote stencil candidates within haloScale_
        //  first-halo depths of this processor's faces: their global
        //  indices, cell centres, neighbours and material regions
        void exchangeRemoteCandidates() const;

        //- Clear the data of the search for the remote stencil candidates
        void clearSearchData() const;

        //- Filter unused cells and store cells IDs and their cell centres.
        //  The used cells are those of the face stencils and, once they are
        //  built, of the cell stencils
        void filterUnusedCandidates
        (
            const List<labelList>& remoteCellsPerProc,
            const List<vectorField>& remoteCellsCentresPerProc
        ) const;

        //- Calculate faces stencil
        void calcFacesStencil() const;

        //- Build the face stencils once, with the remote candidates searched
        //  for within haloScale_ first-halo depths of this processor's faces
        void buildFacesStencils() const;

        //- Calculate cells stencil
        void calcCellsStencil() const;

public:

    TypeName("leastSquaresStencil");

    // Constructors

    //- Construct from the mesh, the dictionary of the reconstruction scheme,
    //  which may hold stencilDistanceTolerance and stencilOverSampleFactor,
    //  the halo depth scale and the stencil sizes
    leastSquaresStencil
    (
        const fvMesh& mesh,
        const dictionary& dict,
        const scalar haloDepthScale,
        const label N,
        const label Nc
    );

    // Destructor
    virtual ~leastSquaresStencil() = default;

    // Member Functions

        //- Stencil size for faces
        label faceNn() const
        {
            return N_;
        }

        //- Stencil size for cells
        label cellNn() const
        {
            return Nc_;
        }

        //- Return overall cell stencil size using cell faces stencils
        tmp<labelField> cellFacesStencilSize() const;

        //- Returns face stencils (global indexing)
        const CompactListList<label>& facesStencil() const;

        //- Returns the face stencils of the neighbour side of the material
        //  interfaces (global indexing): non-empty only for the faces between
        //  two materials, and built from the neighbour's material, where
        //  facesStencil() is built from the owner's
        const CompactListList<label>& interfaceNeighbourFacesStencil() const;

        //- Whether each face, internal or boundary, lies between two
        //  materials: an internal face whose cells are in two materials, or
        //  a processor face whose cells on the two processors are. Empty
        //  with a single material, and on a rank with no faces
        const boolList& materialInterfaceFace() const;

        //- Returns cell stencils (global indexing)
        const CompactListList<label>& cellsStencil() const;

        //- Return remote cells per processor written in global indexing
        const List<labelList>& remoteCellsPerProc() const;

        //- Return remote cell centres per processor, same order as remoteCells
        const List<vectorField>& remoteCentresPerProc() const;

        //- Return remote cell centres as a map keyed by global cell ID
        const Map<vector>& remoteCentresMap() const;

        //- Return const reference to globalCells
        const globalIndex& globalCells() const;

        //- Return map from remote global cell ID to {procI, index}
        const Map<FixedList<label, 2>>& remoteCellLocation() const;

        //- Clear all data, call after mesh topology change
        void clear() const;

    // Stencil enlargement

        //- Keep the data of the search for the remote stencil candidates
        //  once the stencils are built, so that they can be enlarged. Call
        //  it before the stencils are first used, and releaseSearchData()
        //  when all stencils have their final size
        void retainSearchData();

        //- Release the data kept by retainSearchData()
        void releaseSearchData();

        //- Give the stencils of the given faces, or cells, the requested
        //  sizes. A stencil is rebuilt from the stencil as first built: its
        //  cells are kept and the nearest further cells are added to them,
        //  with any cell as near as the last one added, so the stencil can
        //  be larger than requested. It is smaller than requested if there
        //  are no more cells to add. A requested size that is not larger
        //  than the size as first built gives back that stencil.
        //  Collective: every processor must call it, also with no stencils
        void setStencilSizes
        (
            const stencilFamily family,
            const labelUList& rows,
            const labelUList& sizes
        );

        //- Give the two processors of a processor face that share one face
        //  stencil the same value for that face: the value of the processor
        //  with the lower number. A face between two materials has a
        //  stencil of its own on each processor, and its values are left
        //  as they are, as are those of all other faces.
        //  Collective: every processor must call it
        void syncSharedFaceValues(labelList& faceValues) const;

    // Data exchange

        //- Return remote field values per processor
        template<class Type>
        List<Field<Type>> remoteFieldPerProc(const UList<Type>& fld) const;

        //- Return remote field values as a map keyed by global cell ID
        //  Same as remoteCentresMap but cell centres are already exchanged
        //  during stencil building.
        template<class Type> Map<Type>
        remoteFieldMap(const UList<Type>& fld) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "leastSquaresStencilTemplates.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif
