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

#include "leastSquaresStencil.H"
#include "fvMesh.H"
#include "dictionary.H"
#ifdef FOAMEXTEND
    #include "Pstream.H"
#else
    #include "PstreamBuffers.H"
#endif
#include "processorPolyPatch.H"
#ifndef FOAMEXTEND
    #include "processorCyclicPolyPatch.H"
#endif
#include "volFields.H"
#include "Tuple2.H"
#include "cellZoneInterface.H"
#include "regionSplit.H"
#include "processorFvPatch.H"
#include "exchangeProcessorPatchFields.H"
#include <cmath>


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

defineTypeNameAndDebug(leastSquaresStencil, 0);


namespace
{

// Whether a patch is a processor patch without a transform. A material
// interface may lie on one, and a stencil may be walked across one; the
// exchanged values on a cyclic, a processorCyclic or, on foam-extend, a
// processor patch decomposed from a cyclic would need transforming
bool plainProcessorPatch(const polyPatch& pp)
{
#ifdef FOAMEXTEND
    return
        isA<processorPolyPatch>(pp)
     && refCast<const coupledPolyPatch>(pp).parallel()
     && !refCast<const coupledPolyPatch>(pp).separated();
#else
    return
        isA<processorPolyPatch>(pp)
     && !isA<processorCyclicPolyPatch>(pp);
#endif
}

} // End anonymous namespace


// * * * * * * * * * * * * * Private Member Functions * * * * * * * * * * * * //

List<scalar> leastSquaresStencil::calcFirstHaloDepth() const
{
    // 1. Step: get local depth
    const scalarField& V = mesh_.V();

    scalar procPatchArea = 0.0;
    scalar haloVol = 0.0;

    forAll(mesh_.boundaryMesh(), patchI)
    {
        const polyPatch& pp = mesh_.boundaryMesh()[patchI];

        if (isA<processorPolyPatch>(pp))
        {
            // Copy: polyPatch::faceAreas() returns a temporary subField
            const vectorField Sf(pp.faceAreas());
            const labelUList& faceCells = pp.faceCells();

            forAll(faceCells, i)
            {
                const label cellID = faceCells[i];

                haloVol += V[cellID];
                procPatchArea += mag(Sf[i]);
            }
        }
    }

    const scalar localHaloDepth =
        (procPatchArea > 0 ? haloVol/procPatchArea : 0.0);

    // 2. Step: get list of neighbouring processors
    labelHashSet nbrSet;

    forAll(mesh_.boundaryMesh(), patchI)
    {
        const polyPatch& pp = mesh_.boundaryMesh()[patchI];

        if (isA<processorPolyPatch>(pp))
        {
            const processorPolyPatch& ppp =
                refCast<const processorPolyPatch>(pp);

            nbrSet.insert(ppp.neighbProcNo());
        }
    }

    const labelList nbrs =  nbrSet.toc();

    // 3. Step: exchange local depth with neighbouring processors
    List<scalar> neighbourHaloDepth(Pstream::nProcs(), 0.0);

    if (!Pstream::parRun())
    {
        return neighbourHaloDepth;
    }

#ifdef FOAMEXTEND
    List<scalarField> sendHaloDepth(Pstream::nProcs());
    forAll(nbrs, i)
    {
        sendHaloDepth[nbrs[i]].setSize(1, localHaloDepth);
    }

    List<scalarField> receivedHaloDepth;
    labelListList sizes;
    Pstream::exchange<scalarField, scalar>
    (
        sendHaloDepth,
        receivedHaloDepth,
        sizes
    );

    forAll(nbrs, i)
    {
        const label from = nbrs[i];

        if (receivedHaloDepth[from].size() != 1)
        {
            FatalErrorInFunction
                << "Expected one halo depth from processor " << from
                << " but received " << receivedHaloDepth[from].size()
                << abort(FatalError);
        }

        neighbourHaloDepth[from] = receivedHaloDepth[from][0];
    }
#else
    PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);
    forAll(nbrs, i)
    {
        UOPstream os(nbrs[i], pBufs);
        os << localHaloDepth;
    }
    pBufs.finishedSends();

    forAll(nbrs, i)
    {
        const label from = nbrs[i];

#ifdef OPENFOAM_COM
        if (!pBufs.recvDataCount(from))
        {
            continue;
        }
#endif
        UIPstream is(from, pBufs);

        scalar lenN;
        is >> lenN;
        neighbourHaloDepth[from] = lenN;
    }
#endif

    // Return averaged first halo depth per processor
    return neighbourHaloDepth;
}

labelList leastSquaresStencil::checkProcessorOverlap
(
    const List<orientedBoundBox>& allOwnedCellsBox,
    const List<orientedBoundBox>& allOwnedFacesBox
) const
{
    DynamicList<label> overlappingProcessor;
    const label myProcNo = Pstream::myProcNo();

    for (label proc = 0; proc < Pstream::nProcs(); ++proc)
    {
        if (proc == myProcNo)
        {
            continue;
        }

        // Both ranks must evaluate the same ordered SAT operations so that
        // round-off cannot produce different communication partner lists.
        const label first = min(myProcNo, proc);
        const label second = max(myProcNo, proc);

        if
        (
            allOwnedCellsBox[first].overlaps(allOwnedFacesBox[second])
         || allOwnedFacesBox[first].overlaps(allOwnedCellsBox[second])
        )
        {
            overlappingProcessor.append(proc);
        }
    }

    return overlappingProcessor.shrink();
}

orientedBoundBox leastSquaresStencil::calcOwnedCellsBox() const
{
    return orientedBoundBox(primitiveField(mesh_.C()));
}


orientedBoundBox leastSquaresStencil::calcOwnedFacesBox() const
{
    return orientedBoundBox(mesh_.faceCentres());
}

List<labelList> leastSquaresStencil::remoteCandidates
(
    const List<orientedBoundBox>& allOwnedFacesBox,
    const labelList& procToQuery
) const
{
    const vectorField& C = primitiveField(mesh_.C());

    List<labelList> remoteCandidatesPerProc;

    remoteCandidatesPerProc.setSize(Pstream::nProcs());

    forAll(remoteCandidatesPerProc, procI)
    {
        remoteCandidatesPerProc[procI].clear();
    }

    if (!Pstream::parRun())
    {
        return remoteCandidatesPerProc;
    }

    // Mark local cells inside each partner's gathered face box. Partner lists
    // are symmetric by construction, so the boxes need not be exchanged again
    List<labelList> sendCandidates(Pstream::nProcs());
    forAll(procToQuery, i)
    {
        const label sender = procToQuery[i];
        const orientedBoundBox& queryBox = allOwnedFacesBox[sender];
        DynamicList<label> markedCells;

        forAll(C, cellI)
        {
            if (queryBox.contains(C[cellI]))
            {
                markedCells.append(globalCells_.toGlobal(cellI));
            }
        }

        sendCandidates[sender].transfer(markedCells.shrink());
    }

#ifdef FOAMEXTEND
    labelListList candidateSizes;
    Pstream::exchange<labelList, label>
    (
        sendCandidates,
        remoteCandidatesPerProc,
        candidateSizes
    );
#else
    PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);

    forAll(procToQuery, i)
    {
        const label toProc = procToQuery[i];
        UOPstream os(toProc, pBufs);
        os << sendCandidates[toProc];
    }

    pBufs.finishedSends();

    forAll(procToQuery, i)
    {
        const label fromProc = procToQuery[i];
#ifdef OPENFOAM_COM
        if (!pBufs.recvDataCount(fromProc))
        {
            continue;
        }
#endif
        UIPstream is(fromProc, pBufs);
        is >> remoteCandidatesPerProc[fromProc];
    }
#endif

    return remoteCandidatesPerProc;
}


List<vectorField> leastSquaresStencil::remoteCandidatesCellCentres
(
    const List<labelList>& remoteCandidates,
    const labelList& procToQuery
) const
{
    return remoteCandidatesValues
    (
        remoteCandidates,
        procToQuery,
        primitiveField(mesh_.C())
    );
}


void leastSquaresStencil::calcCellRegion() const
{
    const labelList material(cellMaterialID(mesh_));

    bool multiMaterial = false;
    forAll(material, cellI)
    {
        if (material[cellI] != -1)
        {
            multiMaterial = true;
            break;
        }
    }
    reduce(multiMaterial, orOp<bool>());

    multiMaterial_ = multiMaterial;

    if (!multiMaterial)
    {
        // Single material: nothing is filtered, stencils are unchanged
        cellRegionPtr_.reset(new labelList());
        materialInterfaceFacePtr_.reset(new boolList());
        return;
    }

    // The faces between two materials: internal faces, and coupled faces
    // whose cells on the two sides are in two materials
    const List<boolList> coupledInterface(cellZoneInterfaceCoupled(mesh_));

    materialInterfaceFacePtr_.reset(new boolList(mesh_.nFaces(), false));
    boolList& interfaceFace = autoPtrRef(materialInterfaceFacePtr_);

    const labelUList& own = mesh_.faceOwner();
    const labelUList& nei = mesh_.faceNeighbour();

    for (label faceI = 0; faceI < mesh_.nInternalFaces(); ++faceI)
    {
        interfaceFace[faceI] = (material[own[faceI]] != material[nei[faceI]]);
    }

    // On a processor face each processor evaluates its own side and the two
    // sides' tractions are exchanged. Other coupled patches (cyclic,
    // processorCyclic, and on foam-extend a processor patch decomposed from
    // a cyclic, which carries its transform) would need the exchanged
    // values transformed and are not supported
    label nUnsupported = 0;
    forAll(coupledInterface, patchI)
    {
        const polyPatch& pp = mesh_.boundaryMesh()[patchI];
        const bool plainProcessor = plainProcessorPatch(pp);

        forAll(coupledInterface[patchI], i)
        {
            if (coupledInterface[patchI][i])
            {
                if (plainProcessor)
                {
                    interfaceFace[pp.start() + i] = true;
                }
                else
                {
                    ++nUnsupported;
                }
            }
        }
    }
    reduce(nUnsupported, sumOp<label>());

    if (nUnsupported > 0)
    {
        FatalErrorInFunction
            << nUnsupported << " faces between two materials lie on a cyclic "
            << "or processorCyclic patch." << nl
            << "    High-order reconstruction with more than one material "
            << "supports material interfaces on internal and processor faces "
            << "only"
            << exit(FatalError);
    }

    // The connected regions of each material: cells are connected through
    // every face but those between two materials. A blocked processor face
    // is blocked on both sides, as the material test is symmetric
    const boolList& blockedFace = interfaceFace;

    const regionSplit regions(mesh_, blockedFace);

    cellRegionPtr_.reset(new labelList(regions));
}


const labelList& leastSquaresStencil::cellRegion() const
{
    if (!cellRegionPtr_.valid())
    {
        calcCellRegion();
    }

    return cellRegionPtr_();
}


bool leastSquaresStencil::multiMaterial() const
{
    if (!cellRegionPtr_.valid())
    {
        calcCellRegion();
    }

    return multiMaterial_;
}


void leastSquaresStencil::calcCoupledFaceNeighbours() const
{
    const label nInternalFaces = mesh_.nInternalFaces();

    coupledFaceNeighbourPtr_.reset
    (
        new labelList(mesh_.nFaces() - nInternalFaces, -1)
    );
    labelList& coupledNbr = autoPtrRef(coupledFaceNeighbourPtr_);

    if (!Pstream::parRun())
    {
        return;
    }

    // The global index of each cell, carried across the processor faces as
    // a field so that the exchange is the one the mesh already does. A
    // scalar holds a label exactly up to 2^53
    volScalarField globalCellID
    (
        IOobject
        (
            "leastSquaresStencilGlobalCellID",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        mesh_,
        dimensionedScalar("minusOne", dimless, -1.0),
        "zeroGradient"
    );

#ifdef OPENFOAM_NOT_EXTEND
    scalarField& globalCellIDI = globalCellID.primitiveFieldRef();
#else
    scalarField& globalCellIDI = globalCellID.internalField();
#endif

    forAll(globalCellIDI, cellI)
    {
        globalCellIDI[cellI] = globalCells_.toGlobal(cellI);
    }

    globalCellID.correctBoundaryConditions();

    const boolList& interfaceFace = materialInterfaceFace();

    forAll(mesh_.boundaryMesh(), patchI)
    {
        const polyPatch& pp = mesh_.boundaryMesh()[patchI];

        if (!plainProcessorPatch(pp))
        {
            continue;
        }

        const scalarField nbrID
        (
            globalCellID.boundaryField()[patchI].patchNeighbourField()
        );

        forAll(nbrID, i)
        {
            const label faceI = pp.start() + i;

            // The two cells of a face between two materials are in two
            // regions; those of any other processor face are in one
            if (interfaceFace.empty() || !interfaceFace[faceI])
            {
                coupledNbr[faceI - nInternalFaces] = label(nbrID[i] + 0.5);
            }
        }
    }
}


const labelList& leastSquaresStencil::coupledFaceNeighbour() const
{
    if (!coupledFaceNeighbourPtr_.valid())
    {
        calcCoupledFaceNeighbours();
    }

    return coupledFaceNeighbourPtr_();
}


void leastSquaresStencil::calcRemoteRegions
(
    const List<labelList>& remoteCells,
    const List<vectorField>& remoteCellsCentres,
    const labelList& procToQuery
) const
{
    remoteRegionPtr_.reset(new Map<label>());
    remoteRegionNeighboursPtr_.reset(new Map<labelList>());
    remoteCandidateCentresPtr_.reset(new Map<vector>());

    // Serial: there are no remote candidates
    if (!Pstream::parRun())
    {
        return;
    }

    Map<vector>& remoteCentres = autoPtrRef(remoteCandidateCentresPtr_);

    forAll(remoteCells, procI)
    {
        forAll(remoteCells[procI], i)
        {
            remoteCentres.set
            (
                remoteCells[procI][i], remoteCellsCentres[procI][i]
            );
        }
    }

    // With more than one material, the candidates' regions. Collective:
    // every rank takes this branch, or none does
    const bool multiMat = multiMaterial();
    const labelList& region = cellRegion();

    if (multiMat)
    {
        const List<Field<label>> regions =
            remoteCandidatesValues(remoteCells, procToQuery, region);

        Map<label>& remoteRegion = autoPtrRef(remoteRegionPtr_);

        forAll(remoteCells, procI)
        {
            forAll(remoteCells[procI], i)
            {
                remoteRegion.set(remoteCells[procI][i], regions[procI][i]);
            }
        }
    }

    // The neighbours of every local cell (in its own region, with more than
    // one material), in global numbering, through internal and processor
    // faces
    const labelListList& cellCells = mesh_.cellCells();
    const cellList& cells = mesh_.cells();
    const labelList& coupledNbr = coupledFaceNeighbour();
    const label nInternalFaces = mesh_.nInternalFaces();

    List<DynamicList<label>> localNbrs(mesh_.nCells());
    label maxNbrs = 0;

    forAll(localNbrs, cellI)
    {
        const labelList& nbrs = cellCells[cellI];

        forAll(nbrs, i)
        {
            if (!multiMat || region[nbrs[i]] == region[cellI])
            {
                localNbrs[cellI].append(globalCells_.toGlobal(nbrs[i]));
            }
        }

        const labelList& faces = cells[cellI];

        forAll(faces, i)
        {
            if (faces[i] >= nInternalFaces)
            {
                const label nbr = coupledNbr[faces[i] - nInternalFaces];

                if (nbr != -1)
                {
                    localNbrs[cellI].append(nbr);
                }
            }
        }

        maxNbrs = max(maxNbrs, localNbrs[cellI].size());
    }

    reduce(maxNbrs, maxOp<label>());

    // Exchanged one neighbour slot at a time, so that every exchange is of a
    // plain cell field, as for the regions above
    List<List<DynamicList<label>>> remoteNbrs(remoteCells.size());
    forAll(remoteCells, procI)
    {
        remoteNbrs[procI].setSize(remoteCells[procI].size());
    }

    for (label slotI = 0; slotI < maxNbrs; ++slotI)
    {
        labelList slot(mesh_.nCells(), -1);

        forAll(localNbrs, cellI)
        {
            if (slotI < localNbrs[cellI].size())
            {
                slot[cellI] = localNbrs[cellI][slotI];
            }
        }

        const List<Field<label>> slotValues =
            remoteCandidatesValues(remoteCells, procToQuery, slot);

        forAll(remoteCells, procI)
        {
            forAll(remoteCells[procI], i)
            {
                if (slotValues[procI][i] != -1)
                {
                    remoteNbrs[procI][i].append(slotValues[procI][i]);
                }
            }
        }
    }

    Map<labelList>& remoteRegionNbrs = autoPtrRef(remoteRegionNeighboursPtr_);

    forAll(remoteCells, procI)
    {
        forAll(remoteCells[procI], i)
        {
            remoteRegionNbrs.set
            (
                remoteCells[procI][i], labelList(remoteNbrs[procI][i])
            );
        }
    }
}


label leastSquaresStencil::regionOfGlobalCell(const label globalCellID) const
{
    if (!multiMaterial())
    {
        return -1;
    }

    const labelList& region = cellRegion();

    if (globalCells_.isLocal(globalCellID))
    {
        return region[globalCells_.toLocal(globalCellID)];
    }

    if (remoteRegionPtr_.valid())
    {
        const Map<label>& remoteRegion = remoteRegionPtr_();
        const Map<label>::const_iterator iter =
            remoteRegion.find(globalCellID);

        if (iter != remoteRegion.end())
        {
            return iter();
        }
    }

    FatalErrorInFunction
        << "No material region for remote cell " << globalCellID
        << abort(FatalError);

    return -1;
}


void leastSquaresStencil::calcFaceRegion() const
{
    faceRegionPtr_.reset(new labelList(mesh_.nFaces(), -1));
    labelList& faceRegion = autoPtrRef(faceRegionPtr_);

    if (!multiMaterial())
    {
        return;
    }

    const labelList& region = cellRegion();

    // Every face: its owner's region. Inside one material that is the face's
    // region; a face between two materials is reconstructed from each side
    // separately - from the owner's region here, and from the neighbour's in
    // interfaceNeighbourFacesStencil - so that no reconstruction mixes two
    // materials and neither material is preferred
    const labelUList& own = mesh_.faceOwner();

    forAll(faceRegion, faceI)
    {
        faceRegion[faceI] = region[own[faceI]];
    }
}


labelList leastSquaresStencil::buildFacesStencil
(
    const label faceI,
    const label stencilRegionIn
) const
{
    // When this number of cell is reached, layer approach stops
    const label nbOfCandidates =
        label(std::ceil(stencilOverSampleFactor_*scalar(N_)));

    // When building stencils, stencil is larger than N if there are cells with
    // equall distance. We use stencilDistanceTolerance_ to detect such cases.
    // This results in symmetric stencils on regular meshes.

    // Get potential candidates using complete layers looping.
    // Cell ID is in local indexing format.
    labelHashSet localCandidates;

    localCandidates.clear();

    labelHashSet currentLayer;
    labelHashSet nextLayer;

    // With more than one material only cells of the face's material region
    // enter the stencil (-1: single material, no filtering)
    if (!faceRegionPtr_.valid())
    {
        calcFaceRegion();
    }
    const label stencilRegion =
        stencilRegionIn >= 0
      ? stencilRegionIn
      : faceRegionPtr_()[faceI];

    // In parallel the same walk continues across the processor faces, so
    // that a stencil does not depend on the decomposition
    if (Pstream::parRun())
    {
        return
            buildParallelFacesStencil
            (
                faceI, stencilRegion, nbOfCandidates
            );
    }

    const auto sameMaterial = [&](const label localCellID)
    {
        return
            stencilRegion == -1
         || cellRegion()[localCellID] == stencilRegion;
    };

    const label ownerCell = mesh_.faceOwner()[faceI];
    if (sameMaterial(ownerCell))
    {
        currentLayer.insert(ownerCell);
        localCandidates.insert(ownerCell);
    }

    if (faceI < mesh_.nInternalFaces())
    {
        const label nei = mesh_.faceNeighbour()[faceI];
        if (sameMaterial(nei))
        {
            currentLayer.insert(nei);
            localCandidates.insert(nei);
        }
    }

    const labelListList& cellCells = mesh_.cellCells();

    while
    (
        !currentLayer.empty()
     && localCandidates.size() < nbOfCandidates
    )
    {
        nextLayer.clear();

        forAllConstIter(labelHashSet, currentLayer, it)
        {
            const label c = it.key();
            const labelList& neighbours = cellCells[c];

            forAll(neighbours, i)
            {
                const label cellID = neighbours[i];
                if (!sameMaterial(cellID))
                {
                    continue;
                }
                if (localCandidates.insert(cellID))
                {
                    nextLayer.insert(cellID);
                }
            }
        }

        currentLayer.transfer(nextLayer);
    }

    // Phase 1: Build distance list for local candidates
    //          Using squared distance for efficiency

    const vector faceCentre = mesh_.faceCentres()[faceI];
    const vectorField& C = primitiveField(mesh_.C());

    labelList localList(localCandidates.size());
    {
        label k = 0;
        forAllConstIter(labelHashSet, localCandidates, it)
        {
            localList[k++] = it.key();
        }
    }

    List<Tuple2<label, scalar>> localDist(localList.size());

    forAll(localList, i)
    {
        const label cI = localList[i];
        localDist[i] = Tuple2<label, scalar>(cI, magSqr(C[cI] - faceCentre));
    }

    Foam::sort
    (
        localDist,
        []
        (
            const Tuple2<label, scalar>& A,
            const Tuple2<label, scalar>& B
        )
        {
            return A.second() < B.second();
        }
    );

    if (localList.size() < N_)
    {
        FatalErrorInFunction
            << "Local candidates for stencil have size of: "
            << localList.size()
            << " but required minimum  stencil size is larger: " << N_ << nl
            << "Increase the mesh size!"
            << exit(FatalError);
    }

    // When building stencils, stencil is larger than N if there are cells
    // with equall distance. We use stencilDistanceTolerance_ to detect such
    // cases. This results in symmetric stencils on regular meshes.
    const scalar cut = localDist[N_ - 1].second();
    const scalar cutTol = cut*(1.0 + stencilDistanceTolerance_);

    label nPick = N_;
    while (nPick < localDist.size() && localDist[nPick].second() <= cutTol)
    {
        ++nPick;
    }

    labelList stencil(nPick);
    for (label i = 0; i < nPick; ++i)
    {
        const label localCellID = localDist[i].first();
        stencil[i] = globalCells_.toGlobal(localCellID);
    }

    return stencil;
}


labelList leastSquaresStencil::faceSeedCells
(
    const label faceI,
    const label stencilRegion
) const
{
    const labelList& region = cellRegion();
    const label nInternalFaces = mesh_.nInternalFaces();

    const auto inRegion = [&](const label cellI)
    {
        return stencilRegion == -1 || region[cellI] == stencilRegion;
    };

    DynamicList<label> seedCells(2);

    const label ownerCell = mesh_.faceOwner()[faceI];
    if (inRegion(ownerCell))
    {
        seedCells.append(globalCells_.toGlobal(ownerCell));

        // A processor face is internal to the serial mesh
        if (faceI >= nInternalFaces)
        {
            const label nbr = coupledFaceNeighbour()[faceI - nInternalFaces];

            if (nbr != -1)
            {
                seedCells.append(nbr);
            }
        }
    }

    if (faceI < nInternalFaces)
    {
        const label nei = mesh_.faceNeighbour()[faceI];
        if (inRegion(nei))
        {
            seedCells.append(globalCells_.toGlobal(nei));
        }
    }

    return labelList(seedCells);
}


void leastSquaresStencil::walkCandidates
(
    const point& centre,
    const labelUList& seedCells,
    const label stencilRegion,
    const label nbOfCandidates,
    List<Tuple2<label, scalar>>& dist,
    bool& incomplete
) const
{
    const labelList& region = cellRegion();
    const labelListList& cellCells = mesh_.cellCells();
    const cellList& cells = mesh_.cells();
    const labelList& coupledNbr = coupledFaceNeighbour();
    const label nInternalFaces = mesh_.nInternalFaces();
    const Map<labelList>& remoteNbrs = remoteRegionNeighboursPtr_();
    const Map<vector>& remoteCentres = remoteCandidateCentresPtr_();

    // The walk of the serial stencil, in global numbering: complete layers
    // of neighbours (in the stencil's material region, with more than one
    // material), from the seed cells, until there are enough candidates.
    // A cell on another processor continues the walk through its exchanged
    // neighbours, which are already restricted to its own region
    const auto inRegion = [&](const label cellI)
    {
        return stencilRegion == -1 || region[cellI] == stencilRegion;
    };

    labelHashSet candidates;
    DynamicList<label> currentLayer;
    DynamicList<label> nextLayer;
    incomplete = false;

    const auto visit = [&](const label globalCellID)
    {
        if
        (
            !globalCells_.isLocal(globalCellID)
         && !remoteCentres.found(globalCellID)
        )
        {
            // Not exchanged: the candidate search must reach further
            incomplete = true;
            return;
        }

        if (candidates.insert(globalCellID))
        {
            nextLayer.append(globalCellID);
        }
    };

    forAll(seedCells, i)
    {
        visit(seedCells[i]);
    }

    currentLayer = nextLayer;

    while (!currentLayer.empty() && candidates.size() < nbOfCandidates)
    {
        nextLayer.clear();

        forAll(currentLayer, layerI)
        {
            const label globalCellID = currentLayer[layerI];

            if (globalCells_.isLocal(globalCellID))
            {
                const label cellI = globalCells_.toLocal(globalCellID);
                const labelList& nbrs = cellCells[cellI];

                forAll(nbrs, i)
                {
                    if (inRegion(nbrs[i]))
                    {
                        visit(globalCells_.toGlobal(nbrs[i]));
                    }
                }

                // Processor face neighbours, in this cell's region
                const labelList& faces = cells[cellI];

                forAll(faces, i)
                {
                    if (faces[i] >= nInternalFaces)
                    {
                        const label nbr =
                            coupledNbr[faces[i] - nInternalFaces];

                        if (nbr != -1)
                        {
                            visit(nbr);
                        }
                    }
                }
            }
            else
            {
                // Exchanged with the candidate's region filter applied
                const labelList& nbrs = remoteNbrs[globalCellID];

                forAll(nbrs, i)
                {
                    visit(nbrs[i]);
                }
            }
        }

        currentLayer = nextLayer;
    }

    // The candidates with their squared distance to the centre, nearest
    // first
    const vectorField& C = primitiveField(mesh_.C());

    dist.setSize(candidates.size());
    {
        label k = 0;
        forAllConstIter(labelHashSet, candidates, iter)
        {
            const label globalCellID = iter.key();
            const vector& cellCentre =
                globalCells_.isLocal(globalCellID)
              ? C[globalCells_.toLocal(globalCellID)]
              : remoteCentres[globalCellID];

            dist[k++] =
                Tuple2<label, scalar>
                (
                    globalCellID, magSqr(cellCentre - centre)
                );
        }
    }

    Foam::sort
    (
        dist,
        [](const Tuple2<label, scalar>& A, const Tuple2<label, scalar>& B)
        {
            return A.second() < B.second();
        }
    );
}


labelList leastSquaresStencil::buildParallelFacesStencil
(
    const label faceI,
    const label stencilRegion,
    const label nbOfCandidates
) const
{
    // The walk of the serial stencil, from the face's cells
    List<Tuple2<label, scalar>> dist;
    bool incomplete = false;

    walkCandidates
    (
        mesh_.faceCentres()[faceI],
        faceSeedCells(faceI, stencilRegion),
        stencilRegion,
        nbOfCandidates,
        dist,
        incomplete
    );

    if (incomplete)
    {
        ++nIncompleteWalks_;
    }

    // The serial selection: the N nearest candidates, and any as near as the
    // Nth within stencilDistanceTolerance_
    if (dist.size() < N_)
    {
        if (incomplete)
        {
            // The walk is repeated with more candidates
            return labelList();
        }

        FatalErrorInFunction
            << "Candidates for stencil have size of: " << dist.size()
            << " but required minimum stencil size is larger: " << N_ << nl
            << "Increase the mesh size!"
            << exit(FatalError);
    }

    const scalar cut = dist[N_ - 1].second();
    const scalar cutTol = cut*(1.0 + stencilDistanceTolerance_);

    label nPick = N_;
    while (nPick < dist.size() && dist[nPick].second() <= cutTol)
    {
        ++nPick;
    }

    labelList faceStencil(nPick);
    for (label i = 0; i < nPick; ++i)
    {
        faceStencil[i] = dist[i].first();
    }

    return faceStencil;
}


labelList leastSquaresStencil::buildEnlargedStencil
(
    const stencilFamily family,
    const label row,
    const label N,
    const labelUList& originalStencil
) const
{
    // A size that is not larger gives back the stencil as first built
    if (N <= originalStencil.size())
    {
        return labelList(originalStencil);
    }

    // Centre, seed cells and material region of the walk. The cell of a cell
    // stencil is a candidate of its own walk but is not part of its stencil
    point centre;
    labelList seedCells;
    label stencilRegion = -1;
    label excludedCell = -1;
    label nbOfCandidates = 0;

    if (family == CELLS)
    {
        centre = primitiveField(mesh_.C())[row];
        excludedCell = globalCells_.toGlobal(row);
        seedCells.setSize(1, excludedCell);

        if (multiMaterial())
        {
            stencilRegion = cellRegion()[row];
        }

        nbOfCandidates =
            label(std::ceil(stencilOverSampleFactor_*scalar(N + 1)));
    }
    else
    {
        centre = mesh_.faceCentres()[row];

        if (family == FACES)
        {
            if (!faceRegionPtr_.valid())
            {
                calcFaceRegion();
            }

            stencilRegion = faceRegionPtr_()[row];
        }
        else
        {
            // The neighbour side of a face between two materials
            stencilRegion = cellRegion()[mesh_.faceNeighbour()[row]];
        }

        seedCells = faceSeedCells(row, stencilRegion);

        nbOfCandidates = label(std::ceil(stencilOverSampleFactor_*scalar(N)));
    }

    List<Tuple2<label, scalar>> dist;
    bool incomplete = false;

    walkCandidates
    (
        centre,
        seedCells,
        stencilRegion,
        nbOfCandidates,
        dist,
        incomplete
    );

    if (incomplete)
    {
        // The walk is repeated with more candidates
        ++nIncompleteWalks_;
    }

    // The original cells are kept, and the nearest of the other candidates
    // are added to them until the stencil has N cells. Any candidate as near
    // as the last one added, within stencilDistanceTolerance_, is added too
    labelHashSet selected(2*N);
    DynamicList<label> stencil(N + 8);

    forAll(originalStencil, i)
    {
        selected.insert(originalStencil[i]);
        stencil.append(originalStencil[i]);
    }

    scalar cutTol = -1;

    forAll(dist, i)
    {
        const label globalCellID = dist[i].first();

        if (globalCellID == excludedCell || selected.found(globalCellID))
        {
            continue;
        }

        if (stencil.size() < N)
        {
            stencil.append(globalCellID);
            cutTol = dist[i].second()*(1.0 + stencilDistanceTolerance_);
        }
        else if (dist[i].second() <= cutTol)
        {
            stencil.append(globalCellID);
        }
        else
        {
            break;
        }
    }

    return labelList(stencil);
}


void leastSquaresStencil::replaceStencilRows
(
    autoPtr<CompactListList<label>>& stencilsPtr,
    const labelUList& rows,
    const List<labelList>& newStencils
)
{
    auto& oldStencils =
        compactListListCRef
        (
            static_cast<const CompactListList<label>&>
            (
                autoPtrRef(stencilsPtr)
            )
        );

    // Position of each replaced row in the list of new stencils
    labelList newStencilID(oldStencils.size(), -1);
    labelList sizes(oldStencils.size());

    forAll(sizes, rowI)
    {
        sizes[rowI] = oldStencils[rowI].size();
    }

    forAll(rows, i)
    {
        newStencilID[rows[i]] = i;
        sizes[rows[i]] = newStencils[i].size();
    }

    autoPtr<CompactListList<label>> updatedPtr
    (
        new CompactListList<label>(sizes)
    );
    CompactListList<label>& updated = autoPtrRef(updatedPtr);

    forAll(sizes, rowI)
    {
        labelUList dst = updated[rowI];

        if (newStencilID[rowI] < 0)
        {
            const labelUList src = oldStencils[rowI];

            forAll(src, j)
            {
                dst[j] = src[j];
            }
        }
        else
        {
            const labelList& src = newStencils[newStencilID[rowI]];

            forAll(src, j)
            {
                dst[j] = src[j];
            }
        }
    }

    stencilsPtr.reset(updatedPtr.ptr());
}


void leastSquaresStencil::filterUnusedCandidates
(
    const List<labelList>& remoteCellsPerProc,
    const List<vectorField>& remoteCellsCentresPerProc
) const
{
    // Initialise storage
    remoteCellsPerProcPtr_.reset(new List<labelList>(Pstream::nProcs()));
    remoteCentresPerProcPtr_.reset(new List<vectorField>(Pstream::nProcs()));
    List<labelList>& storedRemoteCells = autoPtrRef(remoteCellsPerProcPtr_);
    List<vectorField>& storedRemoteCentres =
        autoPtrRef(remoteCentresPerProcPtr_);

    labelHashSet usedRemoteCells;

#ifdef OPENFOAM_COM
    label totalRemote = 0;
    forAll(remoteCellsPerProc, p)
    {
        totalRemote += remoteCellsPerProc[p].size();
    }
    usedRemoteCells.reserve(totalRemote);
#endif

    // Remote cells used by any face stencil, the neighbour-side interface
    // stencils included
    for (label sideI = 0; sideI < 2; ++sideI)
    {
        auto& facesStencil =
            compactListListCRef
            (
                sideI == 0
              ? this->facesStencil()
              : this->interfaceNeighbourFacesStencil()
            );

        forAll(facesStencil, faceI)
        {
            const labelUList faceStencil = facesStencil[faceI];

            forAll(faceStencil, cellI)
            {
                const label gCellID = faceStencil[cellI];
                if (!globalCells_.isLocal(gCellID))
                {
                    usedRemoteCells.insert(gCellID);
                }
            }
        }
    }

    // The cell stencils are assembled from the face stencils, so they use
    // further remote cells only once they have been enlarged
    if (cellsStencilPtr_.valid())
    {
        auto& cellsStencil = compactListListCRef(this->cellsStencil());

        forAll(cellsStencil, cellI)
        {
            const labelUList cellStencil = cellsStencil[cellI];

            forAll(cellStencil, i)
            {
                const label gCellID = cellStencil[i];
                if (!globalCells_.isLocal(gCellID))
                {
                    usedRemoteCells.insert(gCellID);
                }
            }
        }
    }

    // The data derived from the stored remote cells is no longer valid
    remoteCentresMapPtr_.clear();
    remoteCellLocationPtr_.clear();

    forAll(remoteCellsPerProc, procI)
    {
        const labelList& globalIDs = remoteCellsPerProc[procI];
        const vectorField& cellCentres = remoteCellsCentresPerProc[procI];

        if (globalIDs.empty())
        {
            continue;
        }

        if (globalIDs.size() != cellCentres.size())
        {
            FatalErrorInFunction
                << "Size for remote lists of cell centres and global IDs "
                << "are in mismatch for processor " << procI
                << exit(FatalError);
        }

        DynamicList<label> filteredGlobalIDs;
        DynamicList<vector> filteredCellCentres;
        filteredGlobalIDs.reserve(globalIDs.size());
        filteredCellCentres.reserve(globalIDs.size());

        forAll(globalIDs, i)
        {
            const label globalID = globalIDs[i];
            if (usedRemoteCells.found(globalID))
            {
                filteredGlobalIDs.append(globalID);
                filteredCellCentres.append(cellCentres[i]);
            }
        }

        storedRemoteCells[procI].transfer(filteredGlobalIDs.shrink());
        storedRemoteCentres[procI].transfer(filteredCellCentres.shrink());
    }
}


void leastSquaresStencil::increaseHaloScale(const label nIncomplete) const
{
    const label nDoublings = 3;

    if (wholeMeshHalo_)
    {
        FatalErrorInFunction
            << nIncomplete << " stencils need cells beyond the "
            << "remote candidates, which cover the whole mesh"
            << abort(FatalError);
    }

    if (nHaloIncreases_ < nDoublings)
    {
        haloScale_ *= 2;
    }
    else
    {
        // A halo as deep as the mesh is wide reaches every cell. A
        // processor with no processor faces has no halo depth, and no
        // walk that leaves it
        const scalar meshSpan =
            mag(gMax(mesh_.points()) - gMin(mesh_.points()));
        const scalar haloDepth = max(neighbourHaloDepth_);

        if (haloDepth > 0)
        {
            haloScale_ = max(haloScale_, 2*meshSpan/haloDepth);
        }

        // Once per run: every processor now exchanges the cells of the
        // whole mesh, which costs memory and time in proportion to the
        // whole mesh
        static bool warned = false;

        if (!warned)
        {
            WarningInFunction
                << nIncomplete << " stencils still need cells "
                << "beyond the remote candidates after " << nDoublings
                << " doublings of the halo, so the remote candidates are "
                << "taken from the whole mesh. This costs memory and time "
                << "in proportion to the whole mesh on every processor"
                << endl;

            warned = true;
        }

        wholeMeshHalo_ = true;
    }

    ++nHaloIncreases_;

    if (debug)
    {
        Info<< "leastSquaresStencil: " << nIncomplete << " stencils "
            << "need more remote candidates" << endl;
    }
}


void leastSquaresStencil::clearSearchData() const
{
    remoteRegionNeighboursPtr_.clear();
    remoteCandidateCentresPtr_.clear();
    remoteCandidatesPerProcPtr_.clear();
    remoteCandidateCentresPerProcPtr_.clear();

    forAll(originalStencils_, familyI)
    {
        originalStencils_[familyI].clear();
    }
}


void leastSquaresStencil::calcFacesStencil() const
{
    // Get average first halo depth per processor boundary
    neighbourHaloDepth_ = calcFirstHaloDepth();

    // In parallel, the stencils are walked through neighbours across
    // processors, and a walk can need a remote cell beyond the candidates
    // exchanged. The candidates are then searched for again further out,
    // until every walk is complete: a few times twice as far, then over the
    // whole mesh, which completes every walk. In serial, one pass
    haloScale_ = haloDepthScale_;
    nHaloIncreases_ = 0;
    wholeMeshHalo_ = false;

    while (true)
    {
        nIncompleteWalks_ = 0;

        buildFacesStencils();

        if (!Pstream::parRun())
        {
            break;
        }

        const label nIncomplete =
            returnReduce(nIncompleteWalks_, sumOp<label>());

        if (nIncomplete == 0)
        {
            break;
        }

        increaseHaloScale(nIncomplete);
    }

    // Only needed while the stencils are built, and enlarged
    if (!retainSearchData_)
    {
        clearSearchData();
    }
}


void leastSquaresStencil::exchangeRemoteCandidates() const
{
    // We will take max halo depth and scale it to get multi halo depth
    const scalar scaledHaloDepth = max(neighbourHaloDepth_)*haloScale_;

    // Absolute halo distance, independent of the partition box diagonal.
    // This replaces the former fractional inflate() call on OpenFOAM.org.
    orientedBoundBox ownedFacesBox = calcOwnedFacesBox();
    ownedFacesBox.grow(scaledHaloDepth);

    // Box for remote processors cells
    List<orientedBoundBox> allOwnedCellsBox(Pstream::nProcs());
    allOwnedCellsBox[Pstream::myProcNo()] = calcOwnedCellsBox();

    List<orientedBoundBox> allOwnedFacesBox(Pstream::nProcs());
    allOwnedFacesBox[Pstream::myProcNo()] = ownedFacesBox;

#ifdef OPENFOAM_COM
    Pstream::allGatherList(allOwnedCellsBox);
    Pstream::allGatherList(allOwnedFacesBox);
#else
    Pstream::gatherList(allOwnedCellsBox);
    Pstream::scatterList(allOwnedCellsBox);
    Pstream::gatherList(allOwnedFacesBox);
    Pstream::scatterList(allOwnedFacesBox);
#endif

    // Get processors that may have stencil cells, detected using overlap test
    labelList procToQuery =
       checkProcessorOverlap(allOwnedCellsBox, allOwnedFacesBox);

    // List of remote cells (per processor) written using global indexing
    remoteCandidatesPerProcPtr_.reset
    (
        new List<labelList>(remoteCandidates(allOwnedFacesBox, procToQuery))
    );
    const List<labelList>& remoteCells =
        autoPtrRef(remoteCandidatesPerProcPtr_);

    // Get cell centre for remote candidates
    remoteCandidateCentresPerProcPtr_.reset
    (
        new List<vectorField>
        (
            remoteCandidatesCellCentres(remoteCells, procToQuery)
        )
    );
    const List<vectorField>& remoteCellsCentres =
        autoPtrRef(remoteCandidateCentresPerProcPtr_);

    // With more than one material, the candidates' material regions, and
    // in parallel their centres and neighbours for the stencil walk
    calcRemoteRegions(remoteCells, remoteCellsCentres, procToQuery);
}


void leastSquaresStencil::buildFacesStencils() const
{
    // The remote stencil candidates of this pass
    exchangeRemoteCandidates();

    const List<labelList>& remoteCells =
        autoPtrRef(remoteCandidatesPerProcPtr_);
    const List<vectorField>& remoteCellsCentres =
        autoPtrRef(remoteCandidateCentresPerProcPtr_);

    // Build face stencils using local and remote cells
    List<labelList> facesStencil(mesh_.nFaces());
    forAll(facesStencil, faceI)
    {
        facesStencil[faceI].clear();
    }

    // Build stencil for internal faces
    for (label faceI = 0; faceI < mesh_.nInternalFaces(); ++faceI)
    {
        facesStencil[faceI] =
            buildFacesStencil(faceI);
    }

    // Build stencil for boundary faces
    forAll(mesh_.boundaryMesh(), patchI)
    {
        const polyPatch& pp = mesh_.boundaryMesh()[patchI];

        // Skip empty faces
        if (isA<emptyPolyPatch>(pp))
        {
            continue;
        }

        forAll(pp, i)
        {
            const label faceI = pp.start() + i;

            facesStencil[faceI] =
                buildFacesStencil(faceI);
        }
    }

    // The neighbour side of the faces between two materials, built here so
    // that their remote cells are kept by filterUnusedCandidates below
    List<labelList> interfaceNeighbourStencil(mesh_.nFaces());

    if (multiMaterial())
    {
        const labelList& region = cellRegion();
        const labelUList& own = mesh_.faceOwner();
        const labelUList& nei = mesh_.faceNeighbour();

        for (label faceI = 0; faceI < mesh_.nInternalFaces(); ++faceI)
        {
            const label neiRegion = region[nei[faceI]];

            if (neiRegion != region[own[faceI]])
            {
                interfaceNeighbourStencil[faceI] =
                    buildFacesStencil(faceI, neiRegion);
            }
        }
    }

    facesStencilPtr_.reset(toCompactListList(facesStencil).ptr());
    interfaceNeighbourFacesStencilPtr_.reset
    (
        toCompactListList(interfaceNeighbourStencil).ptr()
    );

    // Filter and store remote cells and cell centres
    filterUnusedCandidates(remoteCells, remoteCellsCentres);
}


void leastSquaresStencil::calcCellsStencil() const
{
    // Prerequisites
    auto& faceStencils =
        compactListListCRef(this->facesStencil());
    auto& interfaceNeighbourStencils =
        compactListListCRef(this->interfaceNeighbourFacesStencil());
    const labelUList& faceNeighbour = mesh_.faceNeighbour();

    const List<labelList>& remoteCellsPerProc = this->remoteCellsPerProc();

    const List<vectorField>& remoteCentresPerProc =
        this->remoteCentresPerProc();

    // Collect remote cells and their location in one hash table
    label totalRemote = 0;
    forAll(remoteCellsPerProc, p)
    {
        totalRemote += remoteCellsPerProc[p].size();
    }

    HashTable<vector, label> remoteCellsData;
    remoteCellsData.resize(2*totalRemote + 1);

    forAll(remoteCellsPerProc, p)
    {
        const labelList& globalIDs = remoteCellsPerProc[p];
        const vectorField& cellCentres = remoteCentresPerProc[p];

        forAll(globalIDs, i)
        {
            remoteCellsData.insert(globalIDs[i], cellCentres[i]);
        }
    }

    // Loop over cells, collect cells from face stencils, sort them by distance
    // and construct cell stencil by taking first Nc_ cells
    const vectorField& C = mesh_.C();
    const cellList& cellFaces = mesh_.cells();

    List<labelList> cellStencils(mesh_.nCells());

    DynamicList<Tuple2<label, scalar>> dist;
    dist.reserve(label(std::ceil(stencilOverSampleFactor_*scalar(N_))));

    labelHashSet candidates;
    for (label cellI = 0; cellI < mesh_.nCells(); ++cellI)
    {
        candidates.clear();

        const labelList& faces = cellFaces[cellI];

        // Loop over cell faces and include stencil cells to candidates
        forAll(faces, fI)
        {
            const label faceID = faces[fI];

            // On a material interface the neighbour cell takes the
            // neighbour side's face stencil, as the owner's is of the other
            // material. Then each side gathers the same candidates whether
            // the face is internal or, once decomposed, a processor face
            // whose local cell is that side's owner
            const bool neighbourSide =
                faceID < mesh_.nInternalFaces()
             && faceNeighbour[faceID] == cellI
             && interfaceNeighbourStencils[faceID].size() > 0;

            const labelUList faceStencil =
                neighbourSide
              ? interfaceNeighbourStencils[faceID]
              : faceStencils[faceID];

            forAll(faceStencil, j)
            {
                // With more than one material a face stencil on a material
                // interface belongs to one side only; keep this cell's own
                if
                (
                    regionOfGlobalCell(faceStencil[j])
                 == regionOfGlobalCell(globalCells_.toGlobal(cellI))
                )
                {
                    candidates.insert(faceStencil[j]);
                }
            }
        }

        // Remove the current cell itself from candidates. The reconstruction
        // scheme handles its contribution separately, so the stencil contains
        // neighbours only.
        const label globalCellID = globalCells_.toGlobal(cellI);

        if (candidates.found(globalCellID))
        {
            candidates.erase(globalCellID);
        }

        // Build distance list (squared distance to cell centre)
        dist.clear();
        if (dist.capacity() < candidates.size())
        {
            // Do reserve only if needed
            dist.reserve(candidates.size());
        }

        const vector& cellCentre = C[cellI];

        forAllConstIter(labelHashSet, candidates, iter)
        {
            scalar d2 = GREAT;

            const label globalID = iter.key();

            if (globalCells_.isLocal(globalID))
            {
                const label localID = globalCells_.toLocal(globalID);
                d2 = magSqr(C[localID] - cellCentre);
            }
            else
            {
                const auto it = remoteCellsData.find(globalID);
                d2 = magSqr(it() - cellCentre);
            }

            dist.append(Tuple2<label, scalar>(globalID, d2));
        }

        // Sort cells based on squared distance
        Foam::sort
        (
            dist,
            [](const Tuple2<label, scalar>& A, const Tuple2<label, scalar>& B)
            {
                return A.second() < B.second();
            }
        );

        // Required numnber of cell is for one smaller becouse of cell centre
        // which is also part of the stencil
        const label nReq = Nc_ - 1;

        if (dist.size() < nReq)
        {
            FatalErrorInFunction
                << "Cell " << cellI << " has only " << dist.size()
                << " candidates but requred minimum number is " << Nc_
                << exit(FatalError);
        }

        // Enlarge stencil to include cells with the same distance
        const scalar cut = dist[nReq-1].second();
        const scalar cutTol = cut*(1.0 + stencilDistanceTolerance_);

        label nPick = nReq;
        while (nPick < dist.size() && dist[nPick].second() <= cutTol)
        {
            ++nPick;
        }

        labelList st(nPick);
        for (label i = 0; i < nPick; ++i)
        {
            st[i] = dist[i].first();
        }

        cellStencils[cellI].transfer(st);
    }

    cellsStencilPtr_.reset(toCompactListList(cellStencils).ptr());
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //


leastSquaresStencil::leastSquaresStencil
(
    const fvMesh& mesh,
    const dictionary& dict,
    const scalar haloDepthScale,
    const label N,
    const label Nc
)
:
    mesh_(mesh),
    globalCells_(mesh.nCells()),
    haloDepthScale_(haloDepthScale),
    stencilDistanceTolerance_
    (
        dict.lookupOrDefault<scalar>("stencilDistanceTolerance", 1e-8)
    ),
    stencilOverSampleFactor_
    (
        dict.lookupOrDefault<scalar>("stencilOverSampleFactor", 1.5)
    ),
    N_(N),
    Nc_(Nc),
    facesStencilPtr_(),
    cellsStencilPtr_(),
    remoteCellsPerProcPtr_(),
    remoteCentresPerProcPtr_(),
    remoteCentresMapPtr_(),
    remoteCellLocationPtr_(),
    cellRegionPtr_(),
    multiMaterial_(false),
    materialInterfaceFacePtr_(),
    remoteRegionPtr_(),
    faceRegionPtr_(),
    interfaceNeighbourFacesStencilPtr_(),
    coupledFaceNeighbourPtr_(),
    remoteRegionNeighboursPtr_(),
    remoteCandidateCentresPtr_(),
    nIncompleteWalks_(0),
    retainSearchData_(false),
    neighbourHaloDepth_(),
    haloScale_(haloDepthScale),
    nHaloIncreases_(0),
    wholeMeshHalo_(false),
    remoteCandidatesPerProcPtr_(),
    remoteCandidateCentresPerProcPtr_(),
    originalStencils_()
{
    if (!(haloDepthScale_ > 0) || !std::isfinite(haloDepthScale_))
    {
        FatalErrorInFunction
            << "haloDepthScale must be finite and greater than zero, found "
            << haloDepthScale_ << abort(FatalError);
    }

    if
    (
        !(stencilDistanceTolerance_ > 0)
     || !std::isfinite(stencilDistanceTolerance_)
    )
    {
        FatalErrorInFunction
            << "stencilDistanceTolerance must be finite and greater than "
            << "zero, found " << stencilDistanceTolerance_
            << abort(FatalError);
    }

    if
    (
        !(stencilOverSampleFactor_ >= 1)
     || !std::isfinite(stencilOverSampleFactor_)
    )
    {
        FatalErrorInFunction
            << "stencilOverSampleFactor must be finite and at least one, "
            << "found " << stencilOverSampleFactor_ << abort(FatalError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


tmp<labelField> leastSquaresStencil::cellFacesStencilSize() const
{
    const fvMesh& mesh = mesh_;

    tmp<labelField> tpnf(new labelField(mesh.nCells()));
    labelField& pnf = tmpRef(tpnf);

    // Get each face stencil
    auto& facesStencil =
        compactListListCRef(this->facesStencil());

    // Loop over cell faces stencils and merge thems into one
    forAll(mesh.cells(), cellI)
    {
        labelHashSet cellStencil;

        const labelList& cellFaces = mesh.cells()[cellI];

        forAll(cellFaces, faceI)
        {
            label faceID = cellFaces[faceI];

            // Loop over face stencil and store face stencil
            forAll(facesStencil[faceID], i)
            {
                cellStencil.insert(facesStencil[faceID][i]);
            }
        }

        pnf[cellI] = cellStencil.size();
    }

    return tpnf;
}


const CompactListList<label>& leastSquaresStencil::facesStencil() const
{
    if (facesStencilPtr_.empty())
    {
        calcFacesStencil();
    }

    return autoPtrRef(facesStencilPtr_);
}


const CompactListList<label>&
leastSquaresStencil::interfaceNeighbourFacesStencil() const
{
    if (interfaceNeighbourFacesStencilPtr_.empty())
    {
        calcFacesStencil();
    }

    return autoPtrRef(interfaceNeighbourFacesStencilPtr_);
}


const boolList& leastSquaresStencil::materialInterfaceFace() const
{
    if (!cellRegionPtr_.valid())
    {
        calcCellRegion();
    }

    return materialInterfaceFacePtr_();
}


const CompactListList<label>& leastSquaresStencil::cellsStencil() const
{
    // Cells stencils are constructed from faces stencils
    if (facesStencilPtr_.empty())
    {
        calcFacesStencil();
    }

    if (cellsStencilPtr_.empty())
    {
        calcCellsStencil();
    }

    return autoPtrRef(cellsStencilPtr_);
}


const List<labelList>& leastSquaresStencil::remoteCellsPerProc() const
{
    if (remoteCellsPerProcPtr_.empty())
    {
        calcFacesStencil();
    }

    return autoPtrRef(remoteCellsPerProcPtr_);
}


const List<vectorField>& leastSquaresStencil::remoteCentresPerProc() const
{
    if (remoteCentresPerProcPtr_.empty())
    {
        calcFacesStencil();
    }

    return autoPtrRef(remoteCentresPerProcPtr_);
}


const Map<vector>& leastSquaresStencil::remoteCentresMap() const
{
    if (!remoteCentresMapPtr_.valid())
    {
        const labelListList& remoteCells = this->remoteCellsPerProc();
        const List<vectorField>& remoteCentres = this->remoteCentresPerProc();

        // Get number of entries to avoid dynamic allocation
        label nRemote = 0;
        forAll(remoteCells, procI)
        {
            nRemote += remoteCells[procI].size();
        }
        remoteCentresMapPtr_.set(new Map<vector>(2*nRemote));

        Map<vector>& remoteCentresMap = autoPtrRef(remoteCentresMapPtr_);

        // Fill map
        forAll(remoteCells, procI)
        {
            const labelList& curRemoteCells = remoteCells[procI];
            const vectorField& curRemoteCentres = remoteCentres[procI];

            if (curRemoteCells.size() != curRemoteCentres.size())
            {
                FatalErrorInFunction
                    << "remoteCellsPerProc and remoteCentresPerProc sizes do "
                    << "not match for processor " << procI << nl
                    << "Number of remote cells = " << curRemoteCells.size()
                    << nl << "Number of remote centres = "
                    << curRemoteCentres.size()
                    << abort(FatalError);
            }

            forAll(curRemoteCells, i)
            {
                remoteCentresMap.insert(curRemoteCells[i], curRemoteCentres[i]);
            }
        }
    }

    return autoPtrRef(remoteCentresMapPtr_);
}


const globalIndex& leastSquaresStencil::globalCells() const
{
    return globalCells_;
}


const Map<FixedList<label, 2>>&
leastSquaresStencil::remoteCellLocation() const
{
    if (!remoteCellLocationPtr_.valid())
    {
        const List<labelList>& remoteCells = remoteCellsPerProc();

        label nRemote = 0;
        forAll(remoteCells, procI)
        {
            nRemote += remoteCells[procI].size();
        }

        remoteCellLocationPtr_.set
        (
            new Map<FixedList<label, 2>>(2*nRemote)
        );
        Map<FixedList<label, 2>>& locMap =
            autoPtrRef(remoteCellLocationPtr_);

        forAll(remoteCells, procI)
        {
            const labelList& thisProcRemoteCells = remoteCells[procI];

            forAll(thisProcRemoteCells, i)
            {
                FixedList<label, 2> loc;
                loc[0] = procI;
                loc[1] = i;

                locMap.insert(thisProcRemoteCells[i], loc);
            }
        }
    }

    return autoPtrRef(remoteCellLocationPtr_);
}


void leastSquaresStencil::retainSearchData()
{
    if (facesStencilPtr_.valid())
    {
        FatalErrorInFunction
            << "The search data cannot be retained once the stencils are "
            << "built" << abort(FatalError);
    }

    retainSearchData_ = true;
}


void leastSquaresStencil::releaseSearchData()
{
    retainSearchData_ = false;

    clearSearchData();
}


void leastSquaresStencil::setStencilSizes
(
    const stencilFamily family,
    const labelUList& rows,
    const labelUList& sizes
)
{
    if (rows.size() != sizes.size())
    {
        FatalErrorInFunction
            << "Number of stencils " << rows.size() << " and number of "
            << "requested sizes " << sizes.size() << " are not the same"
            << abort(FatalError);
    }

    if (!retainSearchData_)
    {
        FatalErrorInFunction
            << "Stencils can be enlarged only between retainSearchData() "
            << "and releaseSearchData()" << abort(FatalError);
    }

    // All stencils exist before any is enlarged: the cell stencils are
    // assembled from the face stencils as first built
    this->cellsStencil();

    autoPtr<CompactListList<label>>& stencilsPtr =
    (
        family == FACES
      ? facesStencilPtr_
      : family == INTERFACE_NEIGHBOUR_FACES
      ? interfaceNeighbourFacesStencilPtr_
      : cellsStencilPtr_
    );

    // Keep the stencils as first built
    Map<labelList>& originalStencils = originalStencils_[family];
    {
        auto& stencils =
            compactListListCRef
            (
                static_cast<const CompactListList<label>&>
                (
                    autoPtrRef(stencilsPtr)
                )
            );

        forAll(rows, i)
        {
            if (!originalStencils.found(rows[i]))
            {
                originalStencils.insert
                (
                    rows[i],
                    labelList(stencils[rows[i]])
                );
            }
        }
    }

    // In parallel a walk can need a remote cell beyond the candidates
    // exchanged. As when the face stencils are built, the candidates are
    // then searched for further out and the stencils are built again. Only
    // the incomplete walks are repeated, as a complete walk does not change
    // with more candidates
    List<labelList> newStencils(rows.size());
    boolList repeat(rows.size(), true);

    while (true)
    {
        nIncompleteWalks_ = 0;

        forAll(rows, i)
        {
            if (!repeat[i])
            {
                continue;
            }

            const label nIncompleteBefore = nIncompleteWalks_;

            newStencils[i] =
                buildEnlargedStencil
                (
                    family,
                    rows[i],
                    sizes[i],
                    originalStencils[rows[i]]
                );

            repeat[i] = (nIncompleteWalks_ > nIncompleteBefore);
        }

        if (!Pstream::parRun())
        {
            break;
        }

        const label nIncomplete =
            returnReduce(nIncompleteWalks_, sumOp<label>());

        if (nIncomplete == 0)
        {
            break;
        }

        increaseHaloScale(nIncomplete);
        exchangeRemoteCandidates();
    }

    replaceStencilRows(stencilsPtr, rows, newStencils);

    // The remote cells used by the stencils have changed
    filterUnusedCandidates
    (
        autoPtrRef(remoteCandidatesPerProcPtr_),
        autoPtrRef(remoteCandidateCentresPerProcPtr_)
    );
}


void leastSquaresStencil::syncSharedFaceValues(labelList& faceValues) const
{
    if (faceValues.size() != mesh_.nFaces())
    {
        FatalErrorInFunction
            << "Number of values " << faceValues.size() << " is not the "
            << "number of faces " << mesh_.nFaces() << abort(FatalError);
    }

    if (!Pstream::parRun())
    {
        return;
    }

    const fvBoundaryMesh& bm = mesh_.boundary();

    List<Field<label>> sendValues(bm.size());

    forAll(bm, patchI)
    {
        if (isA<processorFvPatch>(bm[patchI]))
        {
            const polyPatch& pp = bm[patchI].patch();
            Field<label>& patchValues = sendValues[patchI];
            patchValues.setSize(pp.size());

            forAll(patchValues, i)
            {
                patchValues[i] = faceValues[pp.start() + i];
            }
        }
    }

    List<Field<label>> receiveValues;
    exchangeProcessorPatchFields(mesh_, sendValues, receiveValues);

    // The faces that have a neighbour cell in coupledFaceNeighbour are the
    // processor faces whose stencil is walked from the cells of both
    // processors, so that both hold the same stencil
    const labelList& coupledNbr = coupledFaceNeighbour();
    const label nInternalFaces = mesh_.nInternalFaces();

    forAll(bm, patchI)
    {
        if (!isA<processorFvPatch>(bm[patchI]))
        {
            continue;
        }

        const processorFvPatch& procPatch =
            refCast<const processorFvPatch>(bm[patchI]);

        if (Pstream::myProcNo() < procPatch.neighbProcNo())
        {
            continue;
        }

        const polyPatch& pp = bm[patchI].patch();

        forAll(pp, i)
        {
            const label faceI = pp.start() + i;

            if (coupledNbr[faceI - nInternalFaces] != -1)
            {
                faceValues[faceI] = receiveValues[patchI][i];
            }
        }
    }
}


void leastSquaresStencil::clear() const
{
    facesStencilPtr_.clear();
    cellsStencilPtr_.clear();
    remoteCellsPerProcPtr_.clear();
    remoteCentresPerProcPtr_.clear();
    remoteCentresMapPtr_.clear();
    remoteCellLocationPtr_.clear();
    cellRegionPtr_.clear();
    materialInterfaceFacePtr_.clear();
    remoteRegionPtr_.clear();
    faceRegionPtr_.clear();
    interfaceNeighbourFacesStencilPtr_.clear();
    coupledFaceNeighbourPtr_.clear();
    clearSearchData();
}

} // End namespace Foam

// ************************************************************************* //
