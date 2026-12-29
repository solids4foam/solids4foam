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

#include "fvMeshQuadrature.H"
#include "curvedBoundaryGeometry.H"
#include "triangle.H"
#include "emptyPolyPatch.H"
#include "wedgePolyPatch.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "triFace.H"
#ifndef OPENFOAM_COM
    #include "triPointRef.H"
#endif
#ifdef OPENFOAM_ORG
    #include "faceAreaIntersect.H"
#endif
#include "triQuadrature.H"
#include "tetQuadrature.H"
#include "lineQuadrature.H"
#include "processorFvPatch.H"
#include "DynamicList.H"
#ifdef FOAMEXTEND
    #include "Pstream.H"
#else
    #include "PstreamBuffers.H"
#endif
#include "cellModeller.H"
#include "debug.H"

namespace Foam
{

#ifndef OPENFOAM_COM
typedef triangle<point, point> genericTriPoints;
inline scalar genericTriQuality(const genericTriPoints& tri)
{
    return tri.quality();
}
#else
typedef triPoints genericTriPoints;
inline scalar genericTriQuality(const genericTriPoints& tri)
{
    return tri.tri().quality();
}
#endif

#ifndef OPENFOAM_COM
namespace
{

class storedTriPoints
{
    point a_;
    point b_;
    point c_;

public:

    storedTriPoints()
    :
        a_(point::zero),
        b_(point::zero),
        c_(point::zero)
    {}

    storedTriPoints(const point& a, const point& b, const point& c)
    :
        a_(a),
        b_(b),
        c_(c)
    {}

    const point& a() const
    {
        return a_;
    }

    const point& b() const
    {
        return b_;
    }

    const point& c() const
    {
        return c_;
    }

    scalar mag() const
    {
        return triPointRef(a_, b_, c_).mag();
    }

    scalar quality() const
    {
        return triPointRef(a_, b_, c_).quality();
    }
};

inline bool isTetCellShape(const cellShape& shape)
{
#ifdef FOAMEXTEND
    return shape.model() == *cellModeller::lookup("tet");
#else
    return shape.model().name() == "tet";
#endif
}

}
#endif

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(fvMeshQuadrature, 0);

const scalar fvMeshQuadrature::minTriAreaRatio_
(
#ifdef FOAMEXTEND
    debug::optimisationSwitches().lookupOrAddDefault<scalar>
    (
        "fvMeshQuadratureMinTriAreaRatio",
        0.05
    )
#else
    debug::floatOptimisationSwitch("fvMeshQuadratureMinTriAreaRatio", 0.05)
#endif
);

const scalar fvMeshQuadrature::minTriQuality_
(
#ifdef FOAMEXTEND
    debug::optimisationSwitches().lookupOrAddDefault<scalar>
    (
        "fvMeshQuadratureMinTriQuality",
        0.01
    )
#else
    debug::floatOptimisationSwitch("fvMeshQuadratureMinTriQuality", 0.01)
#endif
);

// * * * * * * * * * * *  Private Member Functions * * * * * * * * * * * * * //


bool fvMeshQuadrature::poorTriangulation
(
#ifdef OPENFOAM_ORG
    const triFaceList& triFaces,
#else
    const faceList& triFaces,
#endif
    const pointField& pts
) const
{
    scalar totalArea = 0.0;

    // Compute total area and check area of each triangle
    forAll(triFaces, triI)
    {
#ifdef OPENFOAM_ORG
        const triFace& triF = triFaces[triI];

        const triPointRef tri
        (
            pts[triF[0]],
            pts[triF[1]],
            pts[triF[2]]
        );
#else
        const face& triF = triFaces[triI];

        const genericTriPoints tri
        (
            pts[triF[0]],
            pts[triF[1]],
            pts[triF[2]]
        );
#endif
        const scalar triArea = tri.mag();
        totalArea += triArea;

        if (triArea < SMALL)
        {
            return true;
        }
    }

    if (totalArea < SMALL)
    {
        return true;
    }

    // Check individual triangles
    forAll(triFaces, triI)
    {
#ifdef OPENFOAM_ORG
        const triFace& triF = triFaces[triI];

        const triPointRef tri
        (
            pts[triF[0]],
            pts[triF[1]],
            pts[triF[2]]
        );
#else
        const face& triF = triFaces[triI];

        const genericTriPoints tri
        (
            pts[triF[0]],
            pts[triF[1]],
            pts[triF[2]]
        );
#endif
        const scalar triArea = tri.mag();
        const scalar areaRatio = triArea/(totalArea + VSMALL);

        if (areaRatio < minTriAreaRatio_)
        {
            return true;
        }
#ifdef OPENFOAM_ORG
        if (tri.quality() < minTriQuality_)
#else
        if (genericTriQuality(tri) < minTriQuality_)
#endif
        {
            return true;
        }
    }

    return false;
}


void fvMeshQuadrature::calcQuadPointsAndWeights() const
{
    if (mesh_.nGeometricD() == 2)
    {
        calcQuadPointsAndWeights2D();
    }
    else if (mesh_.nGeometricD() == 3)
    {
        calcQuadPointsAndWeights3D();
    }
    else
    {
        FatalErrorIn("calcQuadPointsAndWeights()")
            << "Only implemented for 2D and 3D models, current model is "
            << mesh_.nGeometricD() << "D model!"
            << abort(FatalError);
    }
}


void fvMeshQuadrature::synchroniseProcessorFaceQuadrature() const
{
    if (processorFaceQuadratureSynchronised_)
    {
        return;
    }

    if (!Pstream::parRun())
    {
        processorFaceQuadratureSynchronised_ = true;
        return;
    }

    if (faceQuadPointsPtr_.empty() || faceQuadWeightsPtr_.empty())
    {
        FatalErrorInFunction
            << "Face quadrature points and weights must be calculated before "
            << "processor-face synchronisation"
            << abort(FatalError);
    }

    CompactListList<point>& faceQuadPoints = autoPtrRef(faceQuadPointsPtr_);
    CompactListList<scalar>& faceQuadWeights = autoPtrRef(faceQuadWeightsPtr_);

    // The lower processor rank supplies the ordering used on both sides. The
    // data are packed per neighbouring processor and exchanged collectively
    // with non-blocking communication: a one-sided buffered send is only
    // progressed by the sender's next MPI call, so a blocking receive on the
    // neighbour would otherwise wait until the sender has finished whatever
    // it computes next.
    // When several processor patches share the same neighbour, e.g.
    // processorCyclic patches, the data of all of them are packed into one
    // message in local patch order and the receiver unpacks in its own patch
    // order. Both sides are assumed to list their patches to a given
    // neighbour in the same order, as syncTools assumes; the per-face size
    // check below catches most mismatches
    const label nProcs = Pstream::nProcs();

    // Processor patches on which this rank sends (lower rank) or receives
    // (higher rank)
    DynamicList<label> sendPatches;
    DynamicList<label> recvPatches;

    forAll(mesh_.boundary(), patchI)
    {
        const fvPatch& patch = mesh_.boundary()[patchI];

        if (!isA<processorFvPatch>(patch))
        {
            continue;
        }

        const label nbrProc =
            refCast<const processorFvPatch>(patch).neighbProcNo();

        if (Pstream::myProcNo() < nbrProc)
        {
            sendPatches.append(patchI);
        }
        else
        {
            recvPatches.append(patchI);
        }
    }

    labelList nSendFaces(nProcs, 0);
    labelList nSendValues(nProcs, 0);
    labelList nRecvFaces(nProcs, 0);

    forAll(sendPatches, i)
    {
        const fvPatch& patch = mesh_.boundary()[sendPatches[i]];
        const label nbrProc =
            refCast<const processorFvPatch>(patch).neighbProcNo();
        const label patchStart = patch.patch().start();

        nSendFaces[nbrProc] += patch.size();

        forAll(patch, patchFaceI)
        {
            nSendValues[nbrProc] +=
                faceQuadPoints[patchStart + patchFaceI].size();
        }
    }

    forAll(recvPatches, i)
    {
        const fvPatch& patch = mesh_.boundary()[recvPatches[i]];
        const label nbrProc =
            refCast<const processorFvPatch>(patch).neighbProcNo();

        nRecvFaces[nbrProc] += patch.size();
    }

    List<labelList> sendSizes(nProcs);
    List<pointField> sendPoints(nProcs);
    List<scalarField> sendWeights(nProcs);

    forAll(sendSizes, procI)
    {
        sendSizes[procI].setSize(nSendFaces[procI]);
        sendPoints[procI].setSize(nSendValues[procI]);
        sendWeights[procI].setSize(nSendValues[procI]);
    }

    labelList sendFaceI(nProcs, 0);
    labelList sendValueI(nProcs, 0);

    forAll(sendPatches, i)
    {
        const fvPatch& patch = mesh_.boundary()[sendPatches[i]];
        const label nbrProc =
            refCast<const processorFvPatch>(patch).neighbProcNo();
        const label patchStart = patch.patch().start();

        forAll(patch, patchFaceI)
        {
            const label faceI = patchStart + patchFaceI;

            sendSizes[nbrProc][sendFaceI[nbrProc]++] =
                faceQuadPoints[faceI].size();

            forAll(faceQuadPoints[faceI], qpI)
            {
                sendPoints[nbrProc][sendValueI[nbrProc]] =
                    faceQuadPoints[faceI][qpI];
                sendWeights[nbrProc][sendValueI[nbrProc]] =
                    faceQuadWeights[faceI][qpI];
                ++sendValueI[nbrProc];
            }
        }
    }

    List<labelList> recvSizes(nProcs);
    List<pointField> recvPoints(nProcs);
    List<scalarField> recvWeights(nProcs);

#ifdef FOAMEXTEND
    // Each exchange takes its own size table: foam-extend fills the table
    // with a listEq combine, so entries left from a previous call would be
    // taken as the sizes of this one
    labelListList sizesSizes;
    Pstream::exchange<labelList, label>
    (
        sendSizes,
        recvSizes,
        sizesSizes
    );

    labelListList pointSizes;
    Pstream::exchange<pointField, point>
    (
        sendPoints,
        recvPoints,
        pointSizes
    );

    labelListList weightSizes;
    Pstream::exchange<scalarField, scalar>
    (
        sendWeights,
        recvWeights,
        weightSizes
    );
#else
    PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);

    forAll(sendSizes, procI)
    {
        if (nSendFaces[procI] > 0)
        {
            UOPstream os(procI, pBufs);
            os << sendSizes[procI] << sendPoints[procI] << sendWeights[procI];
        }
    }

    pBufs.finishedSends();

    forAll(recvSizes, procI)
    {
        if (nRecvFaces[procI] == 0)
        {
            continue;
        }

#ifdef OPENFOAM_COM
        if (!pBufs.recvDataCount(procI))
        {
            FatalErrorInFunction
                << "Did not receive face quadrature data from processor "
                << procI << abort(FatalError);
        }
#endif

        UIPstream is(procI, pBufs);
        is >> recvSizes[procI] >> recvPoints[procI] >> recvWeights[procI];
    }
#endif

    forAll(recvSizes, procI)
    {
        if (recvSizes[procI].size() != nRecvFaces[procI])
        {
            FatalErrorInFunction
                << "Expected quadrature sizes for " << nRecvFaces[procI]
                << " faces from processor " << procI << " but received "
                << recvSizes[procI].size()
                << abort(FatalError);
        }

        const label nRecvValues = sum(recvSizes[procI]);

        if
        (
            recvPoints[procI].size() != nRecvValues
         || recvWeights[procI].size() != nRecvValues
        )
        {
            FatalErrorInFunction
                << "Expected " << nRecvValues
                << " quadrature values from processor " << procI
                << " but received " << recvPoints[procI].size()
                << " points and " << recvWeights[procI].size() << " weights"
                << abort(FatalError);
        }
    }

    labelList recvFaceI(nProcs, 0);
    labelList recvValueI(nProcs, 0);

    forAll(recvPatches, i)
    {
        const fvPatch& patch = mesh_.boundary()[recvPatches[i]];
        const label nbrProc =
            refCast<const processorFvPatch>(patch).neighbProcNo();
        const label patchStart = patch.patch().start();

        forAll(patch, patchFaceI)
        {
            const label faceI = patchStart + patchFaceI;
            const label nMasterPoints =
                recvSizes[nbrProc][recvFaceI[nbrProc]++];

            if (faceQuadPoints[faceI].size() != nMasterPoints)
            {
                FatalErrorInFunction
                    << "Processor patch " << patch.name() << " face "
                    << patchFaceI << " has " << faceQuadPoints[faceI].size()
                    << " local quadrature points but " << nMasterPoints
                    << " master quadrature points"
                    << abort(FatalError);
            }

            forAll(faceQuadPoints[faceI], qpI)
            {
                faceQuadPoints[faceI][qpI] =
                    recvPoints[nbrProc][recvValueI[nbrProc]];
                faceQuadWeights[faceI][qpI] =
                    recvWeights[nbrProc][recvValueI[nbrProc]];
                ++recvValueI[nbrProc];
            }
        }
    }

    processorFaceQuadratureSynchronised_ = true;
}


void fvMeshQuadrature::calcCurvedBoundaryQuadrature() const
{
    if
    (
        curvedBoundaryQuadPointsPtr_.valid()
     || curvedBoundaryQuadNormalsPtr_.valid()
     || curvedBoundaryQuadWeightsPtr_.valid()
    )
    {
        FatalErrorInFunction
            << "Pointers already set!" << abort(FatalError);
    }

    const fvMesh& mesh = mesh_;
    const label nInternalFaces = mesh.nInternalFaces();

    auto& faceQP = compactListListCRef(faceQuadPoints());
    auto& faceQW = compactListListCRef(faceQuadWeights());

    // One row for each boundary face, of the size of its row in the face
    // quadrature
    labelList quadPtsPerFace(mesh.nFaces() - nInternalFaces, 0);

    forAll(quadPtsPerFace, bFaceI)
    {
        quadPtsPerFace[bFaceI] = faceQP[bFaceI + nInternalFaces].size();
    }

    curvedBoundaryQuadPointsPtr_.set
    (
        new CompactListList<point>(quadPtsPerFace)
    );
    curvedBoundaryQuadNormalsPtr_.set
    (
        new CompactListList<vector>(quadPtsPerFace)
    );
    curvedBoundaryQuadWeightsPtr_.set
    (
        new CompactListList<scalar>(quadPtsPerFace)
    );

    CompactListList<point>& points =
        autoPtrRef(curvedBoundaryQuadPointsPtr_);
    CompactListList<vector>& normals =
        autoPtrRef(curvedBoundaryQuadNormalsPtr_);
    CompactListList<scalar>& weights =
        autoPtrRef(curvedBoundaryQuadWeightsPtr_);

    // The geometry of each patch, which is not set for a flat patch
    const PtrList<curvedPatchGeometry>& geometries =
        curvedBoundaryGeometry::New(mesh).patchGeometries();

    const vectorField& Sf = mesh.faceAreas();

    forAll(mesh.boundaryMesh(), patchI)
    {
        const polyPatch& pp = mesh.boundaryMesh()[patchI];
        const bool curved = geometries.set(patchI);

        forAll(pp, patchFaceI)
        {
            const label faceI = pp.start() + patchFaceI;
            const label bFaceI = faceI - nInternalFaces;

            if (!faceQP[faceI].size())
            {
                // Skip empty faces
                continue;
            }

            const vector faceNormal = Sf[faceI]/mag(Sf[faceI]);

            forAll(faceQP[faceI], qpI)
            {
                // On a flat patch, the point of the face, the normal of the
                // face and an area scale of one
                point surfacePoint = faceQP[faceI][qpI];
                vector surfaceNormal = faceNormal;
                scalar areaScale = 1;

                if (curved)
                {
                    geometries[patchI].project
                    (
                        faceQP[faceI][qpI],
                        faceNormal,
                        surfacePoint,
                        surfaceNormal,
                        areaScale
                    );
                }

                points[bFaceI][qpI] = surfacePoint;
                normals[bFaceI][qpI] = surfaceNormal;
                weights[bFaceI][qpI] = faceQW[faceI][qpI]*areaScale;
            }
        }
    }
}


void fvMeshQuadrature::calcQuadPointsAndWeights2D() const
{
    if
    (
        faceQuadPointsPtr_.valid() || faceQuadWeightsPtr_.valid()
     || cellQuadPointsPtr_.valid() || cellQuadWeightsPtr_.valid()
    )
    {
        FatalErrorInFunction
            << "Pointers already set!" << abort(FatalError);
    }

    const fvMesh& mesh = mesh_;
    const pointField& pts = mesh.points();
    const faceList& faces = mesh.faces();

    // Empty direction vector
    vector emptyDir(vector::zero);

    label emptyCmpt = -1;
    const Vector<label>& solD = mesh_.solutionD();
    for (direction cmpt = 0; cmpt < vector::nComponents; ++cmpt)
    {
        if (solD[cmpt] == -1)
        {
            emptyDir[cmpt] = 1.0;
            emptyCmpt = cmpt;
            break;
        }
    }

    if (emptyCmpt == -1)
    {
        FatalErrorInFunction
            << "Mesh is not 2D! No empty direction detected!"
            << abort(FatalError);
    }

    emptyDir[emptyCmpt] = 1.0;

    // Domain midpoint in empty direction
    const boundBox bb(pts);
    const scalar thickness = bb.span()[emptyCmpt];
#ifndef OPENFOAM_COM
    const scalar mid = bb.midpoint()[emptyCmpt];
#else
    const scalar mid = bb.centre()[emptyCmpt];
#endif

    // Determine number of quadrature points per face, for storage allocation
    labelList quadPtsPerFace(mesh.nFaces(), 0);
    const label nLineQP = lineQuadrature::nPoints(faceOrder_);

    forAll(faces, faceI)
    {
        if (faceI >= mesh.nInternalFaces())
        {
            const label patchID = mesh.boundaryMesh().whichPatch(faceI);
            const polyPatch& pp = mesh.boundaryMesh()[patchID];

            if (isA<emptyPolyPatch>(pp))
            {
                quadPtsPerFace[faceI] = 0;
                continue;
            }

            if (isA<wedgePolyPatch>(pp))
            {
                FatalErrorInFunction
                    << "Not implemented for axisymmetric case!"
                    << abort(FatalError);
            }
        }

        quadPtsPerFace[faceI] = nLineQP;
    }

    // Initialise quadrature points and weights for faces
    faceQuadPointsPtr_.set(new CompactListList<point>(quadPtsPerFace));
    faceQuadWeightsPtr_.set(new CompactListList<scalar>(quadPtsPerFace));

    CompactListList<point>& faceQP = autoPtrRef(faceQuadPointsPtr_);
    CompactListList<scalar>& faceQW = autoPtrRef(faceQuadWeightsPtr_);

    forAll(faces, faceI)
    {
        if (!faceQP[faceI].size())
        {
            // Skip empty faces
            continue;
        }

        // Set face quadrature points and corresponding weights. We will loop
        // over face edges and take the first edge on the empty patch.

        const face& curFace = faces[faceI];
        const edgeList curFaceEdges = curFace.edges();

        bool found = false;

        forAll(curFaceEdges, edgeI)
        {
            const edge& curEdge = curFaceEdges[edgeI];
            const vector e = curEdge.vec(pts);
            const vector eNorm = e/mag(e);

            // In-plane edge, perpendicular to empty direction
            if (mag(eNorm & emptyDir) < SMALL)
            {
                // This edge is perpendicular to empty direction, we will use it
                point a = pts[curEdge.start()];
                point b = pts[curEdge.end()];

               // Translate edge to mid-plane along empty direction
                a[emptyCmpt] = mid;
                b[emptyCmpt] = mid;

                // Construct line and lineQuadrature
                const linePointRef l(a,b);
                const lineQuadrature lq(l, faceOrder_);

                const List<point>& points = lq.points();
                const List<scalar>& weights = lq.weights();

                forAll(points, pI)
                {
                    faceQP[faceI][pI] = points[pI];
                    faceQW[faceI][pI] = weights[pI]*l.mag()*thickness;
                }

                // Go to next face, this face is done
                found = true;
                break;
            }
        }

        if (!found)
        {
            FatalErrorInFunction
                << "Could not find an in-plane edge for face " << faceI
                << ". Check 2D mesh, face topology and used tolerance"
                << abort(FatalError);
        }
    }

    // Cell quadrature points and weights
    const polyBoundaryMesh& patches = mesh.boundaryMesh();
    const label nTriQP = triQuadrature::nPoints(cellOrder_);

    labelList selectedFace(mesh.nCells(), -1);
    labelList quadPtsPerCell(mesh.nCells(), 0);

    forAll(patches, patchI)
    {
        const polyPatch& pp = patches[patchI];

        if (!isA<emptyPolyPatch>(pp))
        {
            continue;
        }

        const vectorField patchSf(pp.faceAreas());
        forAll(pp, patchFaceI)
        {
            const label faceI = pp.start() + patchFaceI;
            const vector& Sf = patchSf[patchFaceI];

            if ((Sf & emptyDir) > SMALL)
            {
                const label cellI = mesh.faceOwner()[faceI];

                if (selectedFace[cellI] != -1)
                {
                    FatalErrorInFunction
                        << "More than one positively-oriented empty face found "
                        << "for cell " << cellI
                        << abort(FatalError);
                }

                selectedFace[cellI] = faceI;
                quadPtsPerCell[cellI] = faces[faceI].nTriangles()*nTriQP;
            }
        }
    }

    forAll(selectedFace, cellI)
    {
        if (selectedFace[cellI] == -1)
        {
            FatalErrorInFunction
                << "No positively-oriented empty face found for cell "
                << cellI << abort(FatalError);
        }
    }

    // Allocate memory for compactListList for cell points and weights
    cellQuadPointsPtr_.set(new CompactListList<point>(quadPtsPerCell));
    cellQuadWeightsPtr_.set(new CompactListList<scalar>(quadPtsPerCell));

    CompactListList<point>& cellQP = autoPtrRef(cellQuadPointsPtr_);
    CompactListList<scalar>& cellQW = autoPtrRef(cellQuadWeightsPtr_);

    // Triangulate selected faces and fill cell quadrature
    forAll(selectedFace, cellI)
    {
        const label faceI = selectedFace[cellI];
        const face& f = faces[faceI];

        const label nTri = f.nTriangles();
#ifdef OPENFOAM_ORG
        triFaceList triFaces;
        faceAreaIntersect::triangulate
        (
            f,
            pts,
            faceAreaIntersect::tmFan,
            triFaces
        );
#else
        faceList triFaces(nTri);

        label t2 = 0;
        const label t1 = f.triangles(pts, t2, triFaces);

        if (nTri != t1 || nTri != t2)
        {
            FatalErrorInFunction
                << "The numbers of reported triangles in the face do not "
                << "match that generated by the triangulation for face "
                << faceI << abort(FatalError);
        }
#endif

        if (poorTriangulation(triFaces, pts))
        {
            WarningInFunction
                << "Cell " << cellI  << " has poor triangulation."
                << "Consider improving the mesh or implement central point"
                << " decomposition." << endl;
        }

        // Now fill quadrature points and weights
        forAll(triFaces, triI)
        {
            point a = pts[triFaces[triI][0]];
            point b = pts[triFaces[triI][1]];
            point c = pts[triFaces[triI][2]];

            a[emptyCmpt] = mid;
            b[emptyCmpt] = mid;
            c[emptyCmpt] = mid;

            const genericTriPoints tp(a, b, c);
            const scalar triArea = tp.mag();

#ifndef OPENFOAM_COM
            const triQuadrature tq(tp.a(), tp.b(), tp.c(), cellOrder_);
#else
            const triQuadrature tq(tp, cellOrder_);
#endif
            const List<point>& points = tq.points();
            const List<scalar>& weights = tq.weights();

            const label base = triI*nTriQP;

            forAll(points, i)
            {
                cellQP[cellI][base + i] = points[i];
                cellQW[cellI][base + i] = weights[i]*triArea*thickness;
            }
        }
    }
}


void fvMeshQuadrature::calcFaceTriangles() const
{
    if (faceTrianglesPtr_.valid())
    {
        FatalErrorInFunction
            << "Pointer already set!" << abort(FatalError);
    }

    const pointField& pts = mesh_.points();
    const faceList& faces = mesh_.faces();

    faceTrianglesPtr_.set(new labelListList(mesh_.nFaces()));
    labelListList& faceTriangles = autoPtrRef(faceTrianglesPtr_);

    // Decompose faces into triangles.
    // We have two options (N-number of face points):
    //                      - central point triangulation (N triangles)
    //                      - fan triangulation (N-2 triangles)
    // We will use fan triangulation for face decomposition. In the case that
    // resulting faces are small or invalid we will switch to more robust
    // central point decomposition (for each face separately).
    // Instead of central decomposition, the alternative is interior constrained
    // Delaunay triangulation which is much more complex to implement.
    // Note: We are using fan triangulation from face.H class which is smart
    // and adaptive triangulation.

    bool fallbackActivated = false;

    forAll(faces, faceI)
    {
        const face& f = faces[faceI];
        const label nPoints = f.size();

        // Fan triangulation
#ifdef OPENFOAM_ORG
        triFaceList triFaces;
        faceAreaIntersect::triangulate
        (
            f,
            pts,
            faceAreaIntersect::tmFan,
            triFaces
        );
#else
        const label nTri = f.nTriangles();
        faceList triFaces(nTri);
        label t2 = 0;
        const label t1 = f.triangles(pts, t2, triFaces);

        if (nTri != t1 || nTri != t2)
        {
            FatalErrorInFunction
                << "The numbers of reported triangles in the face do not "
                << "match that generated by the triangulation for face "
                << faceI << abort(FatalError);
        }
#endif

        labelList& triLabels = faceTriangles[faceI];

        // Check decomposition and perform central point triangulation if needed
        if (allowDegenerateTriFallback_ && poorTriangulation(triFaces, pts))
        {
            // Triangulation using central point, which is labelled -1
            fallbackActivated = true;

            triLabels.setSize(3*nPoints);

            for (label pI = 0; pI < nPoints; ++pI)
            {
                const label nextpI = (pI + 1 < nPoints ? pI + 1 : 0);

                triLabels[3*pI] = f[pI];
                triLabels[3*pI + 1] = f[nextpI];
                triLabels[3*pI + 2] = -1;
            }
        }
        else
        {
            triLabels.setSize(3*triFaces.size());

            forAll(triFaces, triI)
            {
                for (label i = 0; i < 3; ++i)
                {
                    triLabels[3*triI + i] = triFaces[triI][i];
                }
            }
        }
    }

    if (fallbackActivated)
    {
        WarningInFunction
            << "Switching to central point triangulation for one or more faces!"
            << endl;
    }
}


void fvMeshQuadrature::calcQuadPointsAndWeights3D() const
{
    if
    (
        faceQuadPointsPtr_.valid() || faceQuadWeightsPtr_.valid()
     || cellQuadPointsPtr_.valid() || cellQuadWeightsPtr_.valid()
    )
    {
        FatalErrorInFunction
            << "Pointers already set!" << abort(FatalError);
    }

    // Preliminaries
    const fvMesh& mesh = mesh_;
    const pointField& pts = mesh.points();
    const faceList& faces = mesh.faces();
    const List<cell>& cells = mesh.cells();
    const vectorField& C = mesh_.C().internalField();

    // Use one integration point per face and cell if distribution of variable
    // is linear (polynomialOrder is 1)
    if (faceOrder_ <= 1 && cellOrder_ <= 1)
    {
        const vectorField& Cf = mesh.faceCentres();
        const vectorField& Sf = mesh.faceAreas();
        const scalarField& V = mesh.V();

        faceQuadPointsPtr_.set
        (
            new CompactListList<point>(labelList(mesh.nFaces(), 1))
        );
        faceQuadWeightsPtr_.set
        (
            new CompactListList<scalar>(labelList(mesh.nFaces(), 1))
        );
        cellQuadPointsPtr_.set
        (
            new CompactListList<point>(labelList(mesh.nCells(), 1))
        );
        cellQuadWeightsPtr_.set
        (
            new CompactListList<scalar>(labelList(mesh.nCells(), 1))
        );

        CompactListList<point>& faceQP = autoPtrRef(faceQuadPointsPtr_);
        CompactListList<scalar>& faceQW = autoPtrRef(faceQuadWeightsPtr_);
        CompactListList<point>& cellQP = autoPtrRef(cellQuadPointsPtr_);
        CompactListList<scalar>& cellQW = autoPtrRef(cellQuadWeightsPtr_);

        forAll(faces, faceI)
        {
            faceQP[faceI][0] = Cf[faceI];
            faceQW[faceI][0] = mag(Sf[faceI]);
        }

        forAll(cells, cellI)
        {
            cellQP[cellI][0] = C[cellI];
            cellQW[cellI][0] = V[cellI];
        }

        return;
    }

    // The face triangulation is chosen once and then kept while the points
    // move. OpenFOAM.com and foam-extend start the fan at the vertex with the
    // largest angle, which differs between nearly equal angles as the mesh
    // moves, and the fallback test also depends on the points. A triangulation
    // chosen again from the moved points would place the face quadrature
    // points elsewhere on the face, or change their number, so data stored at
    // them would no longer belong to them
    if (faceTrianglesPtr_.empty())
    {
        calcFaceTriangles();
    }

    const labelListList& faceTriangles = autoPtrRef(faceTrianglesPtr_);

    // The stored triangulation holds the point labels of the faces it was
    // chosen for, so it belongs to that topology only
    if (faceTriangles.size() != mesh.nFaces())
    {
        FatalErrorInFunction
            << "The stored face triangulation has " << faceTriangles.size()
            << " faces, but the mesh has " << mesh.nFaces() << nl
            << "    After a topology change, construct a new "
            << "fvMeshQuadrature instead of clearing this one"
            << abort(FatalError);
    }

    // Points of each triangle sub-element
#ifndef OPENFOAM_COM
    List<List<storedTriPoints>> faceTri(mesh.nFaces());
#else
    List<List<genericTriPoints>> faceTri(mesh.nFaces());
#endif

    labelList quadPtsPerFace(mesh.nFaces(), 0);
    const label nTriQP = triQuadrature::nPoints(faceOrder_);

    const vectorField& Sf = mesh.faceAreas();
    label nFoldedFaces = 0;

    forAll(faces, faceI)
    {
        const face& f = faces[faceI];
        const labelList& triLabels = faceTriangles[faceI];
        const label nTri = triLabels.size()/3;

        // A fan has N - 2 triangles and a split about the face centre N. Each
        // vertex is a point of the face, or the face centre (-1) in the third
        // place of a triangle
        bool matches =
            3*nTri == triLabels.size()
         && (nTri == f.size() - 2 || nTri == f.size());

        forAll(triLabels, i)
        {
            if (triLabels[i] == -1)
            {
                if (i % 3 != 2)
                {
                    matches = false;
                }
            }
            else if (findIndex(f, triLabels[i]) == -1)
            {
                matches = false;
            }
        }

        if (!matches)
        {
            FatalErrorInFunction
                << "The stored triangulation of face " << faceI
                << " does not match its points " << f << nl
                << "    After a topology change, construct a new "
                << "fvMeshQuadrature instead of clearing this one"
                << abort(FatalError);
        }

        faceTri[faceI].setSize(nTri);

        bool folded = false;

        for (label triI = 0; triI < nTri; ++triI)
        {
            const point& a = pts[triLabels[3*triI]];
            const point& b = pts[triLabels[3*triI + 1]];

            // Only the third vertex can be the face centre
            const label cI = triLabels[3*triI + 2];
            const point c(cI == -1 ? f.centre(pts) : pts[cI]);

            // A triangle whose normal opposes that of the face has folded
            // over: the face has become concave at a vertex that the stored
            // split does not start from
            if ((((b - a) ^ (c - a)) & Sf[faceI]) < 0)
            {
                folded = true;
            }

#ifndef OPENFOAM_COM
            const storedTriPoints tp(a, b, c);
#else
            const genericTriPoints tp(a, b, c);
#endif
            faceTri[faceI][triI] = tp;
        }

        if (folded)
        {
            ++nFoldedFaces;
        }

        // Final number of quadrature points is:
        // number of face triangles*quadrature points per triangle
        quadPtsPerFace[faceI] = nTri*nTriQP;
    }

    // The weights below use the unsigned triangle areas, so a folded triangle
    // adds to the face area instead of taking from it
    reduce(nFoldedFaces, sumOp<label>());

    if (nFoldedFaces > 0)
    {
        WarningInFunction
            << nFoldedFaces << " faces have a triangle of their stored split "
            << "folded over, so the integrals over them are too large" << nl
            << "    The split of each face into triangles is chosen when the "
            << "quadrature is first built and kept as the mesh moves, and "
            << "these faces have since become concave. Check the deformed "
            << "mesh with checkMesh -allGeometry" << endl;
    }

    // Allocate face quadrature storage and fill
    faceQuadPointsPtr_.set(new CompactListList<point>(quadPtsPerFace));
    faceQuadWeightsPtr_.set(new CompactListList<scalar>(quadPtsPerFace));

    CompactListList<point>& faceQP = autoPtrRef(faceQuadPointsPtr_);
    CompactListList<scalar>& faceQW = autoPtrRef(faceQuadWeightsPtr_);

    forAll(faceTri, faceI)
    {
#ifndef OPENFOAM_COM
        const List<storedTriPoints>& fT = faceTri[faceI];
#else
        const List<genericTriPoints>& fT = faceTri[faceI];
#endif

        forAll(fT, tI)
        {
#ifndef OPENFOAM_COM
            const storedTriPoints& tp = fT[tI];
            const triQuadrature tq(tp.a(), tp.b(), tp.c(), faceOrder_);
#else
            const genericTriPoints& tp = fT[tI];
            const triQuadrature tq(tp, faceOrder_);
#endif
            const scalar triArea = tp.mag();
            const List<point>& points = tq.points();
            const List<scalar>& weights = tq.weights();

            forAll(points, i)
            {
                const label pos = tI*nTriQP + i;
                faceQP[faceI][pos] = points[i];
                faceQW[faceI][pos] = weights[i]*triArea;
            }
        }
    }

    // Decompose cells into tetrahedrals.
    // We will use existing face triangulation and cell centre to construct
    // tetrahedrals.
    labelList quadPtsPerCell(mesh.nCells(), 0);

    const label nTetQP = tetQuadrature::nPoints(cellOrder_);

    forAll(quadPtsPerCell, cellI)
    {
        const cellShape& shape = mesh.cellShapes()[cellI];

#ifndef OPENFOAM_COM
        if (isTetCellShape(shape))
#else
        if (shape.model() == cellModel::ref(cellModel::TET))
#endif
        {
            quadPtsPerCell[cellI] = nTetQP;
        }
        else
        {
            const cell& c = cells[cellI];
            label cellTets = 0;

            forAll(c, fI)
            {
                const label faceI = c[fI];
                cellTets += faceTri[faceI].size();
            }
            quadPtsPerCell[cellI] = nTetQP*cellTets;
        }
    }

    // Allocate memory for compactListList for points and weights
    cellQuadPointsPtr_.set(new CompactListList<point>(quadPtsPerCell));
    cellQuadWeightsPtr_.set(new CompactListList<scalar>(quadPtsPerCell));

    CompactListList<point>& cellQP = autoPtrRef(cellQuadPointsPtr_);
    CompactListList<scalar>& cellQW = autoPtrRef(cellQuadWeightsPtr_);

    // Loop over cells

    forAll(cells, cellI)
    {
        const cellShape& shape = mesh.cellShapes()[cellI];
        const labelList& cellPoints = mesh.cellPoints()[cellI];
        const point& cellC = C[cellI];
        const cell& c = mesh.cells()[cellI];

        // Skip decomposition for tetrahedral cells
#ifndef OPENFOAM_COM
        if (isTetCellShape(shape))
        {
            const tetrahedron<point, point> tet
            (
                pts[cellPoints[0]],
                pts[cellPoints[1]],
                pts[cellPoints[2]],
                pts[cellPoints[3]]
            );

            // Get tet quadrature points and their weight
            const tetQuadrature tq
            (
                tet.a(),
                tet.b(),
                tet.c(),
                tet.d(),
                cellOrder_
            );
            const List<point>& points = tq.points();
            const List<scalar>& weights = tq.weights();

            const scalar tetV = mag(tet.mag());
#else
        if (shape.model() == cellModel::ref(cellModel::TET))
        {
            const tetPoints tet =
                tetPoints
                (
                    pts[cellPoints[0]],
                    pts[cellPoints[1]],
                    pts[cellPoints[2]],
                    pts[cellPoints[3]]
                 );

            const tetQuadrature tq(tet, cellOrder_);
            const List<point>& points = tq.points();
            const List<scalar>& weights = tq.weights();

            tetPointRef tetRef(tet);
            const scalar tetV = mag(tetRef.mag());
#endif

            // Store quadrature points and weights
            forAll(points, i)
            {
                cellQP[cellI][i] = points[i];
                cellQW[cellI][i] = weights[i]*tetV;
            }
        }
        else
        {
            label tetI = 0;

            // Loop over faces of the cell
            forAll(c, fI)
            {
                const label faceI = c[fI];
#ifndef OPENFOAM_COM
                const List<storedTriPoints>& tris = faceTri[faceI];
#else
                const List<genericTriPoints>& tris = faceTri[faceI];
#endif

                forAll(tris, triI)
                {
#ifndef OPENFOAM_COM
                    const storedTriPoints& tp = tris[triI];
                    const tetrahedron<point, point> subTet
                    (
                        cellC,
                        tp.a(),
                        tp.b(),
                        tp.c()
                    );
                    const scalar tetV = mag(subTet.mag());

                    const tetQuadrature tq
                    (
                        subTet.a(),
                        subTet.b(),
                        subTet.c(),
                        subTet.d(),
                        cellOrder_
                    );
#else
                    const genericTriPoints& tp = tris[triI];
                    const tetPoints subTet(cellC, tp.a(), tp.b(), tp.c());
                    const scalar tetV = mag(tetPointRef(subTet).mag());

                    const tetQuadrature tq(subTet, cellOrder_);
#endif
                    const List<point>& points = tq.points();
                    const List<scalar>& weights = tq.weights();

                    // Store quadrature points and weights
                    const label base = tetI*nTetQP;
                    forAll(points, i)
                    {
                        cellQP[cellI][base + i] = points[i];
                        cellQW[cellI][base + i] = weights[i]*tetV;
                    }
                    ++tetI;
                }
            }
        }
    }
}


void fvMeshQuadrature::calcFirstOrderCellMoments() const
{
    if (firstOrderCellMomentsPtr_.valid())
    {
        FatalErrorInFunction
            << "Pointer already set" << abort(FatalError);
    }

    if (cellOrder_ < 1)
    {
        FatalErrorInFunction
            << "First-order cell moments are not available for integration "
            << "order " << cellOrder_ << abort(FatalError);
    }

    const bool twoD = mesh_.nGeometricD() == 2;
    if (twoD && mesh_.solutionD()[vector::Z] != -1)
    {
        FatalErrorInFunction
            << "The empty direction must be vector::Z"
            << abort(FatalError);
    }

#ifdef FOAMEXTEND
    // foam-extend's const CompactListList::operator[] cannot construct its
    // const sub-list with modern Clang, so initialise through the public
    // accessors and use the mutable cached storage for read-only traversal.
    cellQuadPoints();
    cellQuadWeights();
    CompactListList<point>& quadPoints = autoPtrRef(cellQuadPointsPtr_);
    CompactListList<scalar>& quadWeights = autoPtrRef(cellQuadWeightsPtr_);
#else
    const CompactListList<point>& quadPoints = cellQuadPoints();
    const CompactListList<scalar>& quadWeights = cellQuadWeights();
#endif
    const vectorField& cellCentres = mesh_.C();
    const scalarField& cellVolumes = mesh_.V();

    firstOrderCellMomentsPtr_.set
    (
        new List<vector>(mesh_.nCells(), vector::zero)
    );

    List<vector>& firstOrderCellMoments =
        autoPtrRef(firstOrderCellMomentsPtr_);

    forAll(cellCentres, cellI)
    {
        vector& firstMoment = firstOrderCellMoments[cellI];

        forAll(quadPoints[cellI], qI)
        {
            const vector r = quadPoints[cellI][qI] - cellCentres[cellI];
            const scalar w = quadWeights[cellI][qI];

            firstMoment.x() += w*r.x();
            firstMoment.y() += w*r.y();

            if (!twoD)
            {
                firstMoment.z() += w*r.z();
            }
        }

        firstMoment /= cellVolumes[cellI];
    }
}


void fvMeshQuadrature::calcCellMoments() const
{
    if
    (
        secondOrderCellMomentsPtr_.valid()
     || thirdOrderCellMomentsPtr_.valid()
    )
    {
        FatalErrorInFunction
            << "Pointers already set" << abort(FatalError);
    }

    if (cellOrder_ < 2)
    {
        FatalErrorInFunction
            << "Cell moments are not required for integration order "
            << cellOrder_ << abort(FatalError);
    }

    const bool twoD = mesh_.nGeometricD() == 2;
    if (twoD && mesh_.solutionD()[vector::Z] != -1)
    {
        FatalErrorInFunction
            << "The empty direction must be vector::Z"
            << abort(FatalError);
    }

#ifdef FOAMEXTEND
    // See calcFirstOrderCellMoments() for the CompactListList workaround.
    cellQuadPoints();
    cellQuadWeights();
    CompactListList<point>& quadPoints = autoPtrRef(cellQuadPointsPtr_);
    CompactListList<scalar>& quadWeights = autoPtrRef(cellQuadWeightsPtr_);
#else
    const CompactListList<point>& quadPoints = cellQuadPoints();
    const CompactListList<scalar>& quadWeights = cellQuadWeights();
#endif
    const vectorField& cellCentres = mesh_.C();
    const scalarField& cellVolumes = mesh_.V();

    secondOrderCellMomentsPtr_.set
    (
        new List<symmTensor>(mesh_.nCells(), symmTensor::zero)
    );

    if (cellOrder_ > 2)
    {
        thirdOrderCellMomentsPtr_.set
        (
            new List<symmTensor3rdOrder>
            (
                mesh_.nCells(),
                symmTensor3rdOrder::zero
            )
        );
    }

    List<symmTensor>& secondOrderCellMoments =
        autoPtrRef(secondOrderCellMomentsPtr_);

    forAll(cellCentres, cellI)
    {
        symmTensor& secondMoment = secondOrderCellMoments[cellI];

        forAll(quadPoints[cellI], qI)
        {
            const vector r = quadPoints[cellI][qI] - cellCentres[cellI];
            const scalar w = quadWeights[cellI][qI];

            secondMoment.xx() += w*r.x()*r.x();
            secondMoment.xy() += w*r.x()*r.y();
            secondMoment.yy() += w*r.y()*r.y();

            if (!twoD)
            {
                secondMoment.xz() += w*r.x()*r.z();
                secondMoment.yz() += w*r.y()*r.z();
                secondMoment.zz() += w*r.z()*r.z();
            }

            if (thirdOrderCellMomentsPtr_.valid())
            {
                symmTensor3rdOrder& thirdMoment =
                    autoPtrRef(thirdOrderCellMomentsPtr_)[cellI];

                thirdMoment.xxx() += w*r.x()*r.x()*r.x();
                thirdMoment.xxy() += w*r.x()*r.x()*r.y();
                thirdMoment.xyy() += w*r.x()*r.y()*r.y();
                thirdMoment.yyy() += w*r.y()*r.y()*r.y();

                if (!twoD)
                {
                    thirdMoment.xxz() += w*r.x()*r.x()*r.z();
                    thirdMoment.xyz() += w*r.x()*r.y()*r.z();
                    thirdMoment.xzz() += w*r.x()*r.z()*r.z();
                    thirdMoment.yyz() += w*r.y()*r.y()*r.z();
                    thirdMoment.yzz() += w*r.y()*r.z()*r.z();
                    thirdMoment.zzz() += w*r.z()*r.z()*r.z();
                }
            }
        }

        secondMoment /= cellVolumes[cellI];
        if (thirdOrderCellMomentsPtr_.valid())
        {
            autoPtrRef(thirdOrderCellMomentsPtr_)[cellI] /= cellVolumes[cellI];
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

fvMeshQuadrature::fvMeshQuadrature
(
    const fvMesh& mesh,
    const label cellOrder,
    const label faceOrder,
    const Switch allowDegenerateTriFallback
)
:
    mesh_(mesh),
    cellOrder_(cellOrder),
    faceOrder_(faceOrder),
    allowDegenerateTriFallback_(allowDegenerateTriFallback),
    faceTrianglesPtr_(),
    faceQuadPointsPtr_(),
    faceQuadWeightsPtr_(),
    processorFaceQuadratureSynchronised_(false),
    curvedBoundaryQuadPointsPtr_(),
    curvedBoundaryQuadNormalsPtr_(),
    curvedBoundaryQuadWeightsPtr_(),
    cellQuadPointsPtr_(),
    cellQuadWeightsPtr_(),
    firstOrderCellMomentsPtr_(),
    secondOrderCellMomentsPtr_(),
    thirdOrderCellMomentsPtr_()
{
}


// * * * * * * * * * * * * * * * * Destructors * * * * * * * * * * * * * * * //

fvMeshQuadrature::~fvMeshQuadrature()
{
    this->clear();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


const CompactListList<point>& fvMeshQuadrature::faceQuadPoints() const
{
    if (faceQuadPointsPtr_.empty())
    {
        calcQuadPointsAndWeights();
    }

    synchroniseProcessorFaceQuadrature();

    return autoPtrRef(faceQuadPointsPtr_);
}


const CompactListList<scalar>& fvMeshQuadrature::faceQuadWeights() const
{
    if (faceQuadWeightsPtr_.empty())
    {
        calcQuadPointsAndWeights();
    }

    synchroniseProcessorFaceQuadrature();

    return autoPtrRef(faceQuadWeightsPtr_);
}


const CompactListList<point>&
fvMeshQuadrature::curvedBoundaryQuadPoints() const
{
    if (curvedBoundaryQuadPointsPtr_.empty())
    {
        calcCurvedBoundaryQuadrature();
    }

    return autoPtrRef(curvedBoundaryQuadPointsPtr_);
}


const CompactListList<vector>&
fvMeshQuadrature::curvedBoundaryQuadNormals() const
{
    if (curvedBoundaryQuadNormalsPtr_.empty())
    {
        calcCurvedBoundaryQuadrature();
    }

    return autoPtrRef(curvedBoundaryQuadNormalsPtr_);
}


const CompactListList<scalar>&
fvMeshQuadrature::curvedBoundaryQuadWeights() const
{
    if (curvedBoundaryQuadWeightsPtr_.empty())
    {
        calcCurvedBoundaryQuadrature();
    }

    return autoPtrRef(curvedBoundaryQuadWeightsPtr_);
}


const CompactListList<point>& fvMeshQuadrature::cellQuadPoints() const
{
    if (cellQuadPointsPtr_.empty())
    {
        calcQuadPointsAndWeights();
    }

    return autoPtrRef(cellQuadPointsPtr_);
}


const CompactListList<scalar>& fvMeshQuadrature::cellQuadWeights() const
{
    if (cellQuadWeightsPtr_.empty())
    {
        calcQuadPointsAndWeights();
    }

    return autoPtrRef(cellQuadWeightsPtr_);
}


const List<vector>& fvMeshQuadrature::firstOrderCellMoments() const
{
    if (cellOrder_ < 1)
    {
        FatalErrorInFunction
            << "First-order cell moments are not available for integration "
            << "order " << cellOrder_ << abort(FatalError);
    }

    if (firstOrderCellMomentsPtr_.empty())
    {
        calcFirstOrderCellMoments();
    }

    return autoPtrRef(firstOrderCellMomentsPtr_);
}


const List<symmTensor>& fvMeshQuadrature::secondOrderCellMoments() const
{
    if (cellOrder_ < 2)
    {
        FatalErrorInFunction
            << "Second-order cell moments are not required for integration "
            << "order " << cellOrder_ << abort(FatalError);
    }

    if (secondOrderCellMomentsPtr_.empty())
    {
        calcCellMoments();
    }

    return autoPtrRef(secondOrderCellMomentsPtr_);
}


const List<symmTensor3rdOrder>&
fvMeshQuadrature::thirdOrderCellMoments() const
{
    if (cellOrder_ < 3)
    {
        FatalErrorInFunction
            << "Third-order cell moments are not required for integration "
            << "order " << cellOrder_ << abort(FatalError);
    }

    if (thirdOrderCellMomentsPtr_.empty())
    {
        calcCellMoments();
    }

    return autoPtrRef(thirdOrderCellMomentsPtr_);
}


void fvMeshQuadrature::clear()
{
    processorFaceQuadratureSynchronised_ = false;
    faceQuadPointsPtr_.clear();
    faceQuadWeightsPtr_.clear();
    curvedBoundaryQuadPointsPtr_.clear();
    curvedBoundaryQuadNormalsPtr_.clear();
    curvedBoundaryQuadWeightsPtr_.clear();
    cellQuadPointsPtr_.clear();
    cellQuadWeightsPtr_.clear();
    firstOrderCellMomentsPtr_.clear();
    secondOrderCellMomentsPtr_.clear();
    thirdOrderCellMomentsPtr_.clear();
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
