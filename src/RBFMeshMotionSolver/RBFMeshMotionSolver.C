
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

Author
    David Blom, TU Delft. All rights reserved.
    NOTE: This file is distributed under the GNU General Public License (GPL).
    The phrase "All rights reserved" above is retained from the original
    source but does not limit the permissions granted by the GPL.

\*---------------------------------------------------------------------------*/

#include "RBFMeshMotionSolver.H"
#include <unordered_map>
#include <memory>
#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include "FieldSumOp.H"

#include "primitivePatchInterpolation.H"
#include "syncTools.H"
#include "ListListOps.H"

using namespace Foam;

namespace
{
    //- Combine operator that keeps the larger of two vectors, ordered by
    //  their magnitude and then by their components. This is a total order,
    //  so the result does not depend on the order in which the processors
    //  combine their values: every copy of a shared point gets the same
    //  value, even when two processors prescribe different motions of the
    //  same magnitude
    class maxMagSqrEqOpRBF
    {
    public:

        void operator()(vector& x, const vector& y) const
        {
            const scalar magSqrX = magSqr(x);
            const scalar magSqrY = magSqr(y);

            if (magSqrY > magSqrX)
            {
                x = y;
            }
            else if (magSqrY == magSqrX)
            {
                for (direction cmpt = 0; cmpt < vector::nComponents; ++cmpt)
                {
                    if (y[cmpt] > x[cmpt])
                    {
                        x = y;
                        break;
                    }
                    else if (y[cmpt] < x[cmpt])
                    {
                        break;
                    }
                }
            }
        }
    };
}

defineTypeNameAndDebug(RBFMeshMotionSolver, 0);

addToRunTimeSelectionTable
(
    motionSolver,
    RBFMeshMotionSolver,
    dictionary
);


RBFMeshMotionSolver::RBFMeshMotionSolver
(
    const polyMesh& mesh,
#if defined(OPENFOAM_ORG)
    const dictionary& msData
#elif defined(OPENFOAM_COM)
    const IOdictionary& msData
#else
    Istream& msData
#endif
)
    :
#ifdef OPENFOAM_ORG
    motionSolver(mesh, msData, typeName),
#else
    motionSolver(mesh),
#endif
    motionCenters(mesh.boundaryMesh().size(), vectorField(0)),
    pointMotion_(mesh.boundaryMesh().size(), vectorField(0)),
    accumulatedMotionCentersField_
    (
        IOobject
        (
            "rbfMotionCentersField",
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh.parent().lookupObject<fvMesh>(mesh.name()),
        dimensionedVector("0", dimLength, vector::zero)
    ),
#ifdef OPENFOAM_NOT_EXTEND
    staticPatches
    (
        msData.subDict("RBFMeshMotionSolverCoeffs").lookup("staticPatches")
    ),
    staticPatchIDs(staticPatches.size()),
    movingPatches
    (
        msData.subDict("RBFMeshMotionSolverCoeffs").lookup("movingPatches")
    ),
    movingPatchIDs(movingPatches.size()),
    fixedPatches
    (
        msData.subDict("RBFMeshMotionSolverCoeffs").lookup("fixedPatches")
    ),
    fixedPatchIDs(fixedPatches.size()),
#else
    staticPatches(lookup("staticPatches")),
    staticPatchIDs(staticPatches.size()),
    movingPatches(lookup("movingPatches")),
    movingPatchIDs(movingPatches.size()),
    fixedPatches(lookup("fixedPatches")),
    fixedPatchIDs(fixedPatches.size()),
#endif
    newPoints(mesh.points().size(), vector::zero),
    rbf(),
    nbGlobalFaceCenters(Pstream::nProcs(), 0),
    nbGlobalMovingFaceCenters(Pstream::nProcs(), 0),
    nbGlobalStaticFaceCenters(Pstream::nProcs(), 0),
    nbGlobalFixedFaceCenters(Pstream::nProcs(), 0),
    globalMovingPointsLabelList(mesh.boundaryMesh().size(), labelList(0)),
    twoDCorrector(mesh),
    nbPoints(0),
    faceCellCenters(true),
    cpu(false),
    motionCentersSet_(false),
    fixedMovingPointsWarned_(false),
    blending_(true),
    blendingExplicit_(false),
    blendingInnerDistance_(-1),
    blendingOuterDistance_(-1),
    blendingNeighbours_(12),
    blendingReady_(false),
    blendingWarned_(false),
    blendingOwnedPoints_(),
    blendingPoints_(),
    blendingFactors_(),
    blendingStencils_(),
    blendingWeights_(),
    corrector(false),
    k(0)
{
#ifdef OPENFOAM_NOT_EXTEND
    const dictionary& coeffDict = msData.subDict("RBFMeshMotionSolverCoeffs");
#else
    const dictionary& coeffDict = *this;
#endif

    // Create previous iteration field
    accumulatedMotionCentersField_.storePrevIter();

    // Find IDs of staticPatches
    forAll(staticPatches, patchI)
    {
        const label patchIndex =
            mesh.boundaryMesh().findPatchID(staticPatches[patchI]);

        assert(patchIndex >= 0);

        staticPatchIDs[patchI] = patchIndex;
    }

    // Find IDs of movingPatches
    forAll(movingPatches, patchI)
    {
        const label patchIndex =
            mesh.boundaryMesh().findPatchID(movingPatches[patchI]);

        assert(patchIndex >= 0);

        movingPatchIDs[patchI] = patchIndex;
    }

    // Find IDs of fixedPatches
    forAll(fixedPatches, patchI)
    {
        const label patchIndex =
            mesh.boundaryMesh().findPatchID(fixedPatches[patchI]);

        assert(patchIndex >= 0);

        fixedPatchIDs[patchI] = patchIndex;
    }

    // Verify that a patch is not defined as a static and a moving patch

    forAll(staticPatchIDs, staticPatchI)
    {
        // Search the moving patches for static patchI
        forAll(movingPatchIDs, movingPatchI)
        {
            assert
            (
                movingPatchIDs[movingPatchI] != staticPatchIDs[staticPatchI]
            );
        }

        // Search the fixed patches for static patchI
        forAll(fixedPatchIDs, fixedPatchI)
        {
            assert(fixedPatchIDs[fixedPatchI] != staticPatchIDs[staticPatchI]);
        }
    }

    forAll(fixedPatchIDs, fixedPatchI)
    {
        // Search the moving patches for fixed patchI
        forAll(movingPatchIDs, movingPatchI)
        {
            assert(movingPatchIDs[movingPatchI] != fixedPatchIDs[fixedPatchI]);
        }
    }

    // Initialize RBF interpolator

    const dictionary& dict = coeffDict.subDict("interpolation");

    word function = word(dict.lookup("function"));

    assert
    (
        function == "TPS"
     || function == "WendlandC0"
     || function == "WendlandC2"
     || function == "WendlandC4"
     || function == "WendlandC6"
   );

    std::shared_ptr<rbf::RBFFunctionInterface> rbfFunction;

    Info<< "Radial Basis Function interpolation: Selecting RBF function: "
        << function << endl;

    if (function == "TPS")
        rbfFunction = std::shared_ptr<rbf::RBFFunctionInterface>
        (
            new rbf::TPSFunction()
        );

    if (function == "WendlandC0")
    {
        scalar radius = readScalar(dict.lookup("radius"));
        rbfFunction = std::shared_ptr<rbf::RBFFunctionInterface>
        (
            new rbf::WendlandC0Function(radius)
        );
    }

    if (function == "WendlandC2")
    {
        scalar radius = readScalar(dict.lookup("radius"));
        rbfFunction = std::shared_ptr<rbf::RBFFunctionInterface>
        (
            new rbf::WendlandC2Function(radius)
        );
    }

    if (function == "WendlandC4")
    {
        scalar radius = readScalar(dict.lookup("radius"));
        rbfFunction = std::shared_ptr<rbf::RBFFunctionInterface>
        (
            new rbf::WendlandC4Function(radius)
        );
    }

    if (function == "WendlandC6")
    {
        scalar radius = readScalar(dict.lookup("radius"));
        rbfFunction = std::shared_ptr<rbf::RBFFunctionInterface>
        (
            new rbf::WendlandC6Function(radius)
        );
    }

    assert(rbfFunction);

    bool polynomialTerm = dict.lookupOrDefault("polynomial", false);

    // The "cpu" option selects the memory-lean formulation, where the
    // factorisation of the interpolation matrix is stored and back-substituted
    // at each interpolation, instead of storing the explicit (dense)
    // interpolation matrix.
    // The "fullCPU" option additionally discards the factorisation after every
    // mesh motion update, forcing the control point positions and the
    // factorisation to be recomputed from the current (deformed) mesh. This is
    // only meaningful for the "cpu" formulation, hence "fullCPU" implies "cpu".
    this->cpu = dict.lookupOrDefault("fullCPU", false);
    bool cpu = dict.lookupOrDefault("cpu", false);

    if (this->cpu && !cpu)
    {
        if (dict.found("cpu"))
        {
            WarningInFunction
                << "cpu is disabled but fullCPU is enabled: "
                << "enabling cpu, as required by fullCPU" << endl;
        }

        cpu = true;
    }

    std::shared_ptr<rbf::RBFInterpolation> rbfInterpolator
    (
        new rbf::RBFInterpolation(rbfFunction, polynomialTerm, cpu)
    );

    const bool coarsening =
        readBool(coeffDict.subDict("coarsening").lookup("enabled"));
    scalar tol = 0.1;
    scalar tolLivePointSelection = 0.1;
    bool livePointSelection = false;
    bool exportSelectedPoints = false;
    int coarseningMinPoints = 1;
    int coarseningMaxPoints = 2;
    bool twoPointSelection = false;
    bool surfaceCorrection = false;
    scalar ratioRadiusError = 10.0;

    if (coarsening)
    {
        tol = readScalar(coeffDict.subDict("coarsening").lookup("tol"));
        coarseningMinPoints =
            readLabel(coeffDict.subDict("coarsening").lookup("minPoints"));
        coarseningMaxPoints =
            readLabel(coeffDict.subDict("coarsening").lookup("maxPoints"));
        livePointSelection =
            readBool
            (
                coeffDict.subDict("coarsening").lookup("livePointSelection")
            );
        exportSelectedPoints =
            readBool
            (
                coeffDict.subDict("coarsening").lookup("exportSelectedPoints")
            );
        twoPointSelection =
            coeffDict.subDict("coarsening").lookupOrDefault
            (
                "twoPointSelection", false
            );
    }

    if (livePointSelection)
    {
        tolLivePointSelection = readScalar
        (
            coeffDict.subDict("coarsening").lookup("tolLivePointSelection")
        );
        surfaceCorrection =
            coeffDict.subDict("coarsening").lookupOrDefault
            (
                "surfaceCorrection", false
            );

        if (surfaceCorrection)
        {
            ratioRadiusError =
                coeffDict.subDict("coarsening").lookupOrDefault
                (
                    "ratioRadiusError", 10.0
                );
        }
    }

    rbf = std::shared_ptr<rbf::RBFCoarsening>
    (
        new rbf::RBFCoarsening
        (
            rbfInterpolator, coarsening, livePointSelection, true, tol,
            tolLivePointSelection, coarseningMinPoints, coarseningMaxPoints,
            twoPointSelection, surfaceCorrection, ratioRadiusError,
            exportSelectedPoints
        )
    );

    faceCellCenters = coeffDict.lookupOrDefault("faceCellCenters", true);

    // Blending of the interpolation error at the moving and fixed patch
    // points into the nearby points (see blendBoundaryError). It is on by
    // default, with distances derived from the moving patch face size;
    // "errorBlending no;" switches it off, and a dictionary can set the
    // distances
    blending_ = true;

    if (coeffDict.found("errorBlending"))
    {
        if (coeffDict.isDict("errorBlending"))
        {
            const dictionary& blendingDict =
                coeffDict.subDict("errorBlending");

            blending_ = blendingDict.lookupOrDefault("enabled", true);
            blendingInnerDistance_ =
                blendingDict.lookupOrDefault<scalar>("innerDistance", -1);
            blendingOuterDistance_ =
                blendingDict.lookupOrDefault<scalar>("outerDistance", -1);
            blendingNeighbours_ =
                blendingDict.lookupOrDefault<label>("neighbours", 12);
        }
        else
        {
            blending_ = Switch(coeffDict.lookup("errorBlending"));
        }

        blendingExplicit_ = blending_;
    }

    if (blending_)
    {
        const bool innerSet = blendingInnerDistance_ >= 0;
        const bool outerSet = blendingOuterDistance_ >= 0;

        if
        (
            (innerSet && outerSet
             && blendingOuterDistance_ <= blendingInnerDistance_)
         || (outerSet && blendingOuterDistance_ <= 0)
         || blendingNeighbours_ < 2
        )
        {
            FatalErrorInFunction
                << "errorBlending requires 0 <= innerDistance"
                << " < outerDistance and neighbours >= 2, but"
                << " innerDistance = " << blendingInnerDistance_
                << ", outerDistance = " << blendingOuterDistance_
                << " and neighbours = " << blendingNeighbours_
                << abort(FatalError);
        }
    }

    Info<< "RBF mesh deformation settings:" << endl;
    Info<< "    interpolation function = " << function << endl;
    Info<< "    interpolation polynomial term = " << polynomialTerm << endl;
    Info<< "    interpolation cpu formulation = " << cpu << endl;
    Info<< "    interpolation full cpu formulation = " << this->cpu << endl;
    Info<< "    coarsening = " << coarsening << endl;
    Info<< "        coarsening tolerance = " << tol << endl;
    Info<< "        coarsening reselection tolerance = "
        << tolLivePointSelection << endl;
    Info<< "        coarsening two-point selection = "
        << twoPointSelection << endl;
    Info<< "    boundary error blending = " << Switch(blending_) << endl;

    if (blending_)
    {
        Info<< "        inner distance = ";
        if (blendingInnerDistance_ >= 0)
        {
            Info<< blendingInnerDistance_ << endl;
        }
        else
        {
            Info<< "automatic" << endl;
        }

        Info<< "        outer distance = ";
        if (blendingOuterDistance_ >= 0)
        {
            Info<< blendingOuterDistance_ << endl;
        }
        else
        {
            Info<< "automatic" << endl;
        }

        Info<< "        neighbours = " << blendingNeighbours_ << endl;
    }
}


RBFMeshMotionSolver::~RBFMeshMotionSolver()
{}


tmp<pointField> RBFMeshMotionSolver::curPoints() const
{
    // Prepare new points: same as old point
    tmp<pointField> tnewPoints
    (
        new vectorField(mesh().nPoints(), vector::zero)
   );

#ifdef OPENFOAM_NOT_EXTEND
    pointField& newPoints = tnewPoints.ref();
#else
    pointField& newPoints = tnewPoints();
#endif

    newPoints = this->newPoints;

    // Add old point positions
    newPoints += mesh().points();

    return tnewPoints;
}


bool RBFMeshMotionSolver::isMovingPatch(const label patchI) const
{
    forAll(movingPatchIDs, i)
    {
        if (movingPatchIDs[i] == patchI)
        {
            return true;
        }
    }

    return false;
}


void RBFMeshMotionSolver::setMotion(const Field<vectorField>& pointMotion)
{
    // Input checking

    assert(pointMotion.size() == mesh().boundaryMesh().size());

    // The motion of each moving patch is given at the patch points
    forAll(movingPatchIDs, i)
    {
        assert
        (
            pointMotion[movingPatchIDs[i]].size()
         == mesh().boundaryMesh()[movingPatchIDs[i]].meshPoints().size()
        );
    }

    // Store the point motion: solve() imposes it on the points of the moving
    // patches, so that they follow the prescribed motion exactly rather than
    // the RBF interpolation of it
    pointMotion_ = pointMotion;

    // The face-centre motion: interpolated from the point motion on the
    // moving patches and zero on the others
    Field<vectorField> faceMotion(mesh().boundaryMesh().size());

    forAll(mesh().boundaryMesh(), patchI)
    {
        const polyPatch& ppatch = mesh().boundaryMesh()[patchI];

        if (isMovingPatch(patchI))
        {
            primitivePatchInterpolation interp(ppatch);

            faceMotion[patchI] =
                interp.pointToFaceInterpolate(pointMotion[patchI]);
        }
        else
        {
            faceMotion[patchI] = vectorField(ppatch.size(), vector::zero);
        }

        // Set values on motionCentersField boundary
#ifdef OPENFOAM_NOT_EXTEND
        accumulatedMotionCentersField_.boundaryFieldRef()[patchI] =
            faceMotion[patchI];
#else
        accumulatedMotionCentersField_.boundaryField()[patchI] =
            faceMotion[patchI];
#endif
    }

    // The control points are the face centres or the points of the patches
    if (faceCellCenters)
    {
        motionCenters = faceMotion;
    }
    else
    {
        motionCenters = pointMotion;
    }

    motionCentersSet_ = true;
}


void RBFMeshMotionSolver::updateMesh(const mapPolyMesh &)
{
    assert(false);
}


void RBFMeshMotionSolver::collectPatchPointMotion
(
    labelList& pointType,
    vectorField& movingPointMotion
) const
{
    // Mark the points of the moving patches (1) and of the fixed patches (2),
    // and collect the motion of the moving patch points.
    //
    // A point on both a moving and a fixed patch stays fixed: the fixed
    // patches win. This keeps the "fixedPatches" contract of the
    // dictionary: the mesh there must not move, e.g. at an inlet or outlet.
    // Such points are where a structure is attached to a fixed boundary,
    // e.g. a flap clamped to a wall, where the solid displacement is zero
    // anyway. The larger type wins in the synchronisation below, so a point
    // that is fixed on any processor is fixed on all of them
    pointType.setSize(mesh().nPoints());
    pointType = 0;
    movingPointMotion.setSize(mesh().nPoints());
    movingPointMotion = vector::zero;

    forAll(movingPatchIDs, i)
    {
        const label patchI = movingPatchIDs[i];
        const labelList& meshPoints =
            mesh().boundaryMesh()[patchI].meshPoints();
        const vectorField& patchMotion = pointMotion_[patchI];

        forAll(meshPoints, pI)
        {
            const label pointI = meshPoints[pI];

            // A point on two moving patches takes the motion that the
            // processor synchronisation below would also choose, so that the
            // result depends neither on the patch order nor on the
            // decomposition
            if (pointType[pointI] == 1)
            {
                maxMagSqrEqOpRBF()(movingPointMotion[pointI], patchMotion[pI]);
            }
            else
            {
                pointType[pointI] = 1;
                movingPointMotion[pointI] = patchMotion[pI];
            }
        }
    }

    forAll(fixedPatchIDs, i)
    {
        const labelList& meshPoints =
            mesh().boundaryMesh()[fixedPatchIDs[i]].meshPoints();

        forAll(meshPoints, pI)
        {
            pointType[meshPoints[pI]] = 2;
        }
    }

    // A point on a processor boundary may belong to a moving or fixed patch
    // on one processor but not on another: share the point types and the
    // prescribed motion, so that every processor moves the point in the
    // same way
#ifdef OPENFOAM_NOT_EXTEND
    syncTools::syncPointList
    (
        mesh(), pointType, maxEqOp<label>(), label(0)
    );
    syncTools::syncPointList
    (
        mesh(), movingPointMotion, maxMagSqrEqOpRBF(), vector::zero
    );
#else
    syncTools::syncPointList
    (
        mesh(), pointType, maxEqOp<label>(), label(0), false
    );
    syncTools::syncPointList
    (
        mesh(), movingPointMotion, maxMagSqrEqOpRBF(), vector::zero, false
    );
#endif
}


void RBFMeshMotionSolver::imposeMovingPatchMotion
(
    vectorField& pointDisplacement
) const
{
    labelList pointType;
    vectorField movingPointMotion;
    collectPatchPointMotion(pointType, movingPointMotion);

    // A moving patch point on a fixed patch is held fixed. That is right
    // where the structure is clamped to the boundary, where the prescribed
    // motion is zero. Where the prescribed motion is not small, e.g. where
    // the interface slides along the fixed patch, the fluid interface cannot
    // follow the solid interface there, and the coupling may stall: warn
    // once. After the synchronisation, movingPointMotion holds the
    // prescribed motion of every moving patch point, also where the moving
    // and the fixed patch are on different processors
    if (!fixedMovingPointsWarned_)
    {
        scalar maxMovingMotion = 0;
        scalar maxHeldMotion = 0;

        forAll(pointType, pointI)
        {
            const scalar magMotion = mag(movingPointMotion[pointI]);

            if (pointType[pointI] == 1)
            {
                maxMovingMotion = max(maxMovingMotion, magMotion);
            }
            else if (pointType[pointI] == 2)
            {
                maxHeldMotion = max(maxHeldMotion, magMotion);
            }
        }

        reduce(maxMovingMotion, maxOp<scalar>());
        reduce(maxHeldMotion, maxOp<scalar>());

        if (maxHeldMotion > 1e-3*maxMovingMotion && maxHeldMotion > VSMALL)
        {
            fixedMovingPointsWarned_ = true;

            WarningInFunction
                << "Points of the moving patches " << movingPatches
                << " that are also on the fixed patches " << fixedPatches
                << " are held fixed, although their prescribed motion is up"
                << " to " << maxHeldMotion << " (the largest prescribed"
                << " motion is " << maxMovingMotion << ")." << nl
                << "    The fluid interface cannot follow the solid there."
                << " A patch that the interface slides along, e.g. a"
                << " symmetry plane, belongs in staticPatches, not in"
                << " fixedPatches." << endl;
        }
    }

    // In 2-D, keep the motion in the plane of the mesh, as the interpolation
    // does
    const Vector<label>& geometricD = mesh().geometricD();

    forAll(pointType, pointI)
    {
        if (pointType[pointI] == 2)
        {
            // Fixed patch point, possibly also on a moving patch: fixed wins
            pointDisplacement[pointI] = vector::zero;
        }
        else if (pointType[pointI] == 1)
        {
            vector motion = movingPointMotion[pointI];

            for (direction cmpt = 0; cmpt < vector::nComponents; ++cmpt)
            {
                if (geometricD[cmpt] < 0)
                {
                    motion[cmpt] = 0;
                }
            }

            pointDisplacement[pointI] = motion;
        }
    }
}


void RBFMeshMotionSolver::calcBlending()
{
    const pointField& points = mesh().points();
    const label nPoints = mesh().nPoints();

    // Automatic distances: multiples of the mean face size of the moving
    // patches, i.e. of the cell size next to the structure. In 2-D and
    // axisymmetric cases, the size of a face is its longest edge projected
    // onto the geometric directions of the mesh
    if (blendingInnerDistance_ < 0 || blendingOuterDistance_ < 0)
    {
        const Vector<label>& geometricD = mesh().geometricD();
        scalar sumSize = 0;
        label nFaces = 0;

        forAll(movingPatchIDs, i)
        {
            const polyPatch& ppatch = mesh().boundaryMesh()[movingPatchIDs[i]];

            forAll(ppatch, faceI)
            {
                if (mesh().nGeometricD() == 3)
                {
                    sumSize += Foam::sqrt(mag(ppatch.faceAreas()[faceI]));
                }
                else
                {
                    const face& f = ppatch[faceI];
                    scalar size = 0;

                    forAll(f, fp)
                    {
                        vector e = points[f.nextLabel(fp)] - points[f[fp]];

                        for
                        (
                            direction cmpt = 0;
                            cmpt < vector::nComponents;
                            ++cmpt
                        )
                        {
                            if (geometricD[cmpt] < 0)
                            {
                                e[cmpt] = 0;
                            }
                        }

                        size = max(size, mag(e));
                    }

                    sumSize += size;
                }

                ++nFaces;
            }
        }

        reduce(sumSize, sumOp<scalar>());
        reduce(nFaces, sumOp<label>());

        if (nFaces == 0)
        {
            // No moving patch faces: nothing to blend
            Info<< "RBF boundary error blending: no moving patch faces"
                << endl;

            blending_ = false;
            blendingReady_ = true;
            return;
        }

        const scalar h = sumSize/nFaces;

        if (blendingInnerDistance_ < 0)
        {
            blendingInnerDistance_ =
                (blendingOuterDistance_ > 0)
              ? blendingOuterDistance_/10
              : 2*h;
        }

        if (blendingOuterDistance_ < 0)
        {
            blendingOuterDistance_ =
                (blendingInnerDistance_ > 0)
              ? 10*blendingInnerDistance_
              : 20*h;
        }

        Info<< "RBF boundary error blending: mean moving patch face size "
            << h << ", inner distance " << blendingInnerDistance_
            << ", outer distance " << blendingOuterDistance_ << endl;
    }

    // Mark the points of the moving and fixed patches, whose motion is
    // prescribed, on every processor that holds them
    labelList isPrescribed(nPoints, 0);

    forAll(movingPatchIDs, i)
    {
        const labelList& meshPoints =
            mesh().boundaryMesh()[movingPatchIDs[i]].meshPoints();

        forAll(meshPoints, pI)
        {
            isPrescribed[meshPoints[pI]] = 1;
        }
    }

    forAll(fixedPatchIDs, i)
    {
        const labelList& meshPoints =
            mesh().boundaryMesh()[fixedPatchIDs[i]].meshPoints();

        forAll(meshPoints, pI)
        {
            isPrescribed[meshPoints[pI]] = 1;
        }
    }

    // The lowest-numbered processor that holds a prescribed point puts it in
    // the global list, so that the list has each point once, whatever the
    // decomposition
    labelList holder(nPoints, labelMax);

    forAll(isPrescribed, pointI)
    {
        if (isPrescribed[pointI])
        {
            holder[pointI] = Pstream::myProcNo();
        }
    }

#ifdef OPENFOAM_NOT_EXTEND
    syncTools::syncPointList
    (
        mesh(), isPrescribed, maxEqOp<label>(), label(0)
    );
    syncTools::syncPointList(mesh(), holder, minEqOp<label>(), labelMax);
#else
    syncTools::syncPointList
    (
        mesh(), isPrescribed, maxEqOp<label>(), label(0), false
    );
    syncTools::syncPointList
    (
        mesh(), holder, minEqOp<label>(), labelMax, false
    );
#endif

    DynamicList<label> ownedPoints;

    forAll(isPrescribed, pointI)
    {
        if (isPrescribed[pointI] && holder[pointI] == Pstream::myProcNo())
        {
            ownedPoints.append(pointI);
        }
    }

    blendingOwnedPoints_.transfer(ownedPoints);

    // The positions of all prescribed points, on every processor
    List<pointField> procPoints(Pstream::nProcs());
    procPoints[Pstream::myProcNo()] = pointField(points, blendingOwnedPoints_);
    Pstream::gatherList(procPoints);
    Pstream::scatterList(procPoints);

    const pointField globalPoints
    (
        ListListOps::combine<pointField>(procPoints, accessOp<pointField>())
    );

    const label nGlobal = globalPoints.size();

    DynamicList<label> blendingPoints;
    DynamicList<scalar> blendingFactors;
    DynamicList<labelList> blendingStencils;
    DynamicList<scalarField> blendingWeights;

    if (nGlobal > 0)
    {
        // Sort the prescribed points into cubic buckets of the size of the
        // outer distance: the prescribed points within the outer distance of
        // a point are in the 27 buckets around it
        const scalar h = blendingOuterDistance_;
        const point origin = min(globalPoints);
        const vector span = max(globalPoints) - origin;
        // Guard against a bucket grid too fine for a label
        if (cmptMax(span)/h > 1e6)
        {
            FatalErrorInFunction
                << "errorBlending: outerDistance " << h
                << " is too small for the extent " << cmptMax(span)
                << " of the moving and fixed patches"
                << abort(FatalError);
        }

        const label nx = label(span.x()/h) + 1;
        const label ny = label(span.y()/h) + 1;
        const label nz = label(span.z()/h) + 1;

        std::unordered_map<int64_t, std::vector<label>> buckets;

        forAll(globalPoints, j)
        {
            const vector r = globalPoints[j] - origin;
            const label ix = min(label(r.x()/h), nx - 1);
            const label iy = min(label(r.y()/h), ny - 1);
            const label iz = min(label(r.z()/h), nz - 1);
            buckets[ix + int64_t(nx)*(iy + int64_t(ny)*iz)].push_back(j);
        }

        std::vector<label> candidates;
        std::vector<scalar> dist;
        std::vector<label> order;

        forAll(points, pointI)
        {
            // The prescribed points take the prescribed motion anyway
            if (isPrescribed[pointI])
            {
                continue;
            }

            // Points beyond the outer distance of the bounding box of the
            // patch points are not corrected, and their bucket indices
            // could overflow
            const vector r = points[pointI] - origin;

            if
            (
                r.x() < -h || r.x() > span.x() + h
             || r.y() < -h || r.y() > span.y() + h
             || r.z() < -h || r.z() > span.z() + h
            )
            {
                continue;
            }

            const label ix = label(std::floor(r.x()/h));
            const label iy = label(std::floor(r.y()/h));
            const label iz = label(std::floor(r.z()/h));

            candidates.clear();

            const label kxMin = max(ix - 1, label(0));
            const label kxMax = min(ix + 1, nx - 1);
            const label kyMin = max(iy - 1, label(0));
            const label kyMax = min(iy + 1, ny - 1);
            const label kzMin = max(iz - 1, label(0));
            const label kzMax = min(iz + 1, nz - 1);

            for (label kz = kzMin; kz <= kzMax; ++kz)
            {
                for (label ky = kyMin; ky <= kyMax; ++ky)
                {
                    for (label kx = kxMin; kx <= kxMax; ++kx)
                    {
                        const int64_t key =
                            kx + int64_t(nx)*(ky + int64_t(ny)*kz);
                        const auto iter = buckets.find(key);

                        if (iter != buckets.end())
                        {
                            candidates.insert
                            (
                                candidates.end(),
                                iter->second.begin(),
                                iter->second.end()
                            );
                        }
                    }
                }
            }

            const label nCand = candidates.size();

            if (nCand == 0)
            {
                continue;
            }

            dist.resize(nCand);
            order.resize(nCand);

            for (label c = 0; c < nCand; ++c)
            {
                dist[c] = mag(globalPoints[candidates[c]] - points[pointI]);
                order[c] = c;
            }

            // The nNei nearest prescribed points, and one more, whose
            // distance is the radius of the weights
            const label nNei = min(blendingNeighbours_, nCand);
            const label nSort = min(nNei + 1, nCand);

            std::partial_sort
            (
                order.begin(),
                order.begin() + nSort,
                order.end(),
                [&dist](const label a, const label b)
                {
                    return dist[a] < dist[b];
                }
            );

            const scalar dMin = dist[order[0]];

            if (dMin >= blendingOuterDistance_)
            {
                continue;
            }

            // Blending factor: one within the inner distance, then a smooth
            // step down to zero at the outer distance
            scalar factor = 1;

            if (dMin > blendingInnerDistance_)
            {
                const scalar s =
                    (dMin - blendingInnerDistance_)
                   /(blendingOuterDistance_ - blendingInnerDistance_);

                factor = 1 - sqr(s)*(3 - 2*s);
            }

            // Modified Shepard (Franke-Nielson) weights: the radius is the
            // distance of the first point outside the stencil, so that a
            // point entering or leaving the stencil has zero weight, and the
            // nearest points dominate close to the boundary
            const scalar radius =
                (nCand > nNei)
              ? dist[order[nNei]]
              : 1.01*dist[order[nCand - 1]] + VSMALL;

            labelList stencil(nNei);
            scalarField weights(nNei, 0);
            scalar sumWeights = 0;

            for (label k = 0; k < nNei; ++k)
            {
                const label c = order[k];
                const scalar d = max(dist[c], SMALL*radius + VSMALL);

                stencil[k] = candidates[c];
                weights[k] = sqr(max(radius - dist[c], scalar(0))/(radius*d));
                sumWeights += weights[k];
            }

            if (sumWeights > VSMALL)
            {
                weights /= sumWeights;
            }
            else
            {
                // All stencil points at the distance of the radius, i.e. the
                // nearest points are tied: average all candidates at the
                // nearest distance with equal weights, so that the result
                // does not depend on the order of the candidates, which
                // depends on the decomposition
                DynamicList<label> tied;

                for (label c = 0; c < nCand; ++c)
                {
                    if (dist[c] <= dMin)
                    {
                        tied.append(candidates[c]);
                    }
                }

                stencil.transfer(tied);
                weights.setSize(stencil.size());
                weights = 1.0/stencil.size();
            }

            blendingPoints.append(pointI);
            blendingFactors.append(factor);
            blendingStencils.append(stencil);
            blendingWeights.append(weights);
        }
    }

    blendingPoints_.transfer(blendingPoints);
    blendingFactors_.transfer(blendingFactors);
    blendingStencils_.transfer(blendingStencils);
    blendingWeights_.transfer(blendingWeights);

    Info<< "RBF boundary error blending: "
        << returnReduce(blendingPoints_.size(), sumOp<label>())
        << " points within " << blendingOuterDistance_ << " of "
        << nGlobal << " moving and fixed patch points" << endl;

    blendingReady_ = true;
}


void RBFMeshMotionSolver::blendBoundaryError
(
    vectorField& pointDisplacement
)
{
    // The interpolation reproduces the prescribed motion only at the control
    // points. The moving and fixed patch points are then set to their
    // prescribed motion, but the points next to them keep the interpolated
    // motion. Where the cells next to these patches are thinner than the
    // interpolation error, e.g. at the sharp edges of a thin structure or at
    // a wall, they fold. Add the error at the moving and fixed patch points,
    // i.e. the prescribed minus the interpolated motion, to the nearby
    // points: in full within the inner distance, so that the cells there
    // follow the patch, and fading out to zero at the outer distance. The
    // error is the inverse-distance weighted average of the errors at the
    // nearest patch points, so the correction is continuous and equals the
    // error at each patch point. Each update corrects the error of its own
    // motion increment, so the accumulated correction is that of the
    // accumulated motion

    if (!blendingReady_)
    {
        calcBlending();

        if (!blending_)
        {
            return;
        }
    }

    labelList pointType;
    vectorField movingPointMotion;
    collectPatchPointMotion(pointType, movingPointMotion);

    const Vector<label>& geometricD = mesh().geometricD();

    // The error at the prescribed points held by this processor: a moving
    // patch point takes the prescribed motion, and a fixed patch point,
    // including one also on a moving patch, does not move
    List<vectorField> procErrors(Pstream::nProcs());
    vectorField& ownedErrors = procErrors[Pstream::myProcNo()];
    ownedErrors.setSize(blendingOwnedPoints_.size());

    forAll(blendingOwnedPoints_, i)
    {
        const label pointI = blendingOwnedPoints_[i];

        vector error = -pointDisplacement[pointI];

        if (pointType[pointI] == 1)
        {
            error += movingPointMotion[pointI];
        }

        for (direction cmpt = 0; cmpt < vector::nComponents; ++cmpt)
        {
            if (geometricD[cmpt] < 0)
            {
                error[cmpt] = 0;
            }
        }

        ownedErrors[i] = error;
    }

    Pstream::gatherList(procErrors);
    Pstream::scatterList(procErrors);

    const vectorField globalErrors
    (
        ListListOps::combine<vectorField>(procErrors, accessOp<vectorField>())
    );

    forAll(blendingPoints_, i)
    {
        const labelList& stencil = blendingStencils_[i];
        const scalarField& weights = blendingWeights_[i];

        vector error = vector::zero;

        forAll(stencil, k)
        {
            error += weights[k]*globalErrors[stencil[k]];
        }

        pointDisplacement[blendingPoints_[i]] += blendingFactors_[i]*error;
    }
}


void RBFMeshMotionSolver::solve()
{
    assert(motionCenters.size() == mesh().boundaryMesh().size());

    if (!motionCentersSet_)
    {
        // Copy the change of motionCentersField to motionCenters. The field
        // holds the face-centre motion. Without faceCellCenters, the control
        // points are the patch points, and the face motion cannot be turned
        // into point motion that is independent of the decomposition: a point
        // on a processor boundary would see only the faces of its own
        // processor. An update without setMotion is then accepted only when
        // the face motion is zero, e.g. a mesh update that moves nothing
        scalar maxFaceMotion = 0;

        forAll(accumulatedMotionCentersField_.boundaryField(), patchI)
        {
            const vectorField faceMotion
            (
                accumulatedMotionCentersField_.boundaryField()[patchI]
              - accumulatedMotionCentersField_.prevIter().boundaryField()
                [
                    patchI
                ]
            );

            if (faceCellCenters)
            {
                motionCenters[patchI] = faceMotion;
            }
            else
            {
                if (isMovingPatch(patchI) && faceMotion.size())
                {
                    maxFaceMotion =
                        max(maxFaceMotion, max(mag(faceMotion)));
                }

                motionCenters[patchI] = vectorField
                (
                    mesh().boundaryMesh()[patchI].nPoints(),
                    vector::zero
                );
            }
        }

        if (!faceCellCenters)
        {
            reduce(maxFaceMotion, maxOp<scalar>());

            if (maxFaceMotion > 0)
            {
                FatalErrorInFunction
                    << "With faceCellCenters no, the motion must be given"
                    << " with setMotion, e.g. by the RBF fluid mesh motion"
                    << " coupler: the face motion of rbfMotionCentersField"
                    << " (max " << maxFaceMotion << ") cannot be used"
                    << abort(FatalError);
            }
        }
    }

    // Whether setMotion has supplied the point motion of the moving patches
    // for this update
    const bool pointMotionSet = motionCentersSet_;

    // Update previous field
    accumulatedMotionCentersField_.storePrevIter();
    motionCentersSet_ = false;


    /*
     * RBF interpolator from face centers to local complete mesh vertices
     * The interpolation consists of the following steps:
     * 1. Build a matrix with the face center positions of the static patches
     *    and the moving patches
     * 2. Build a matrix with the positions of every vertex in the local mesh
     * 3. Build a matrix with the displacement/motion of the face center
     *    positions of the static patches and the moving patches
     * 4. Perform the interpolation from the face centers to the complete mesh
     * 5. Correct the mesh vertices of the static patches. Set these
     *    displacement to zero.
     * 6. Set the motion of the mesh vertices
     */

    /*
     * Step 1: Build a matrix with the face center positions of the static
     * patches and the moving patches
     * The order of the matrix is defined as first a list of the moving patch
     * face centers, thereafter the static patch face centers. These are the
     * control points used by the radial basis function interpolation.
     * The control points should be exactly the same at each processor, and are
     * therefore communicated to each process. As only an absolute RBF
     * interpolation is implemented, this communication step is only performed
     * once per simulation.
     * The global ordering of the data is first the information of the moving
     * patches, thereafter the static patches.
     */

    unsigned int nbFaceCenters = 0;
    unsigned int nbMovingFaceCenters = 0;
    unsigned int nbStaticFaceCenters = 0;
    unsigned int nbFixedFaceCenters = 0;

    std::unordered_map<unsigned int, unsigned int> staticControlPointLabels;
    std::unordered_map<unsigned int, unsigned int> fixedControlPointLabels;
    std::vector<unsigned int> movingControlPointLabelsVector;
    std::unordered_map<unsigned int, unsigned int> movingControlPointLabelsMap;

    std::vector<unsigned int> movingControlPointPatchIds;
    std::vector<unsigned int> movingControlPointIndices;

    std::unordered_map<unsigned int, unsigned int>
        staticControlGlobalPointLabels;
    std::unordered_map<unsigned int, unsigned int>
        fixedControlGlobalPointLabels;
    std::unordered_map<unsigned int, unsigned int>
        movingControlGlobalPointLabelsMap;

    labelList globalStaticPointsListEnabled(nbStaticFaceCenters, 0);
    labelList globalFixedPointsListEnabled(nbFixedFaceCenters, 0);
    labelList globalMovingPointsListEnabled(nbMovingFaceCenters, 0);
    unsigned int globalStaticOffsetNonUnique = 0;
    unsigned int globalFixedOffsetNonUnique = 0;
    unsigned int globalMovingOffsetNonUnique = 0;

    if (sum(nbGlobalFaceCenters) == 0)
    {
        // Determine the number of face centers
        // The total number of face centers is simply the sum of the face
        // centers on each processor.
        nbFaceCenters = 0;

        // First add the static patches, thereafter the fixed patches, and
        // the moving patches as last.

        forAll(staticPatchIDs, i)
        {
            const labelList& meshPoints =
                mesh().boundaryMesh()[staticPatchIDs[i]].meshPoints();

            forAll(meshPoints, j)
            {
                if (twoDCorrector.marker()[meshPoints[j]] != 0)
                {
                    continue;
                }

                if
                (
                    staticControlPointLabels.find(meshPoints[j])
                 == staticControlPointLabels.end()
                )
                {
                    // staticControlPointLabels[meshPoints[j]] =
                    //     staticControlPointLabels.size() - 1;
                    staticControlPointLabels[meshPoints[j]] =
                        staticControlPointLabels.size();
                }
            }
        }

        nbStaticFaceCenters = staticControlPointLabels.size();

        forAll(fixedPatchIDs, i)
        {
            const labelList& meshPoints =
                mesh().boundaryMesh()[fixedPatchIDs[i]].meshPoints();

            forAll(meshPoints, j)
            {
                if (twoDCorrector.marker()[meshPoints[j]] != 0)
                    continue;

                if
                (
                    staticControlPointLabels.find(meshPoints[j])
                 == staticControlPointLabels.end()
                 && fixedControlPointLabels.find(meshPoints[j])
                 == fixedControlPointLabels.end()
                )
                    fixedControlPointLabels[meshPoints[j]] =
                        fixedControlPointLabels.size();
                    // fixedControlPointLabels[meshPoints[j]] =
                    //     fixedControlPointLabels.size() - 1;
            }
        }

        nbFixedFaceCenters = fixedControlPointLabels.size();

        if (faceCellCenters)
        {
            forAll(movingPatchIDs, i)
            {
                nbMovingFaceCenters +=
                    mesh().boundaryMesh()[movingPatchIDs[i]]
                   .faceCentres().size();
            }
        }

        if (not faceCellCenters)
        {
            forAll(movingPatchIDs, patchI)
            {
                const labelList& meshPoints =
                    mesh().boundaryMesh()[movingPatchIDs[patchI]].meshPoints();
                globalMovingPointsLabelList[movingPatchIDs[patchI]] =
                    labelList(meshPoints.size(), 0);

                forAll(meshPoints, j)
                {
                    if (twoDCorrector.marker()[meshPoints[j]] != 0)
                        continue;

                    if
                    (
                        staticControlPointLabels.find(meshPoints[j])
                     == staticControlPointLabels.end()
                     && fixedControlPointLabels.find(meshPoints[j])
                     == fixedControlPointLabels.end()
                     && movingControlPointLabelsMap.find(meshPoints[j])
                     == movingControlPointLabelsMap.end()
                    )
                    {
                        movingControlPointLabelsMap[meshPoints[j]] =
                            movingControlPointLabelsMap.size() - 1;
                        movingControlPointLabelsVector.push_back(meshPoints[j]);
                        movingControlPointPatchIds.push_back
                        (
                            movingPatchIDs[patchI]
                        );
                        movingControlPointIndices.push_back(j);
                        globalMovingPointsLabelList[movingPatchIDs[patchI]][j] =
                            1;
                    }
                }
            }

            nbMovingFaceCenters = movingControlPointLabelsVector.size();
        }

        if (Pstream::nProcs() == 1)
        {
            globalStaticPointsListEnabled.resize(nbStaticFaceCenters);
            globalStaticPointsListEnabled = 1;
            globalFixedPointsListEnabled.resize(nbFixedFaceCenters);
            globalFixedPointsListEnabled = 1;
            globalMovingPointsListEnabled.resize(nbMovingFaceCenters);
            globalMovingPointsListEnabled = 1;
        }

        if (Pstream::nProcs() > 1)
        {
            IOobject addrHeader
            (
                "pointProcAddressing",
                mesh().facesInstance(),
                mesh().meshSubDir,
                mesh(),
                IOobject::MUST_READ
           );

#ifdef OPENFOAM_NOT_EXTEND
            assert(addrHeader.typeHeaderOk<labelIOList>(true));
#else
            assert(addrHeader.headerOk());
#endif
            labelIOList pointProcAddressing(addrHeader);

            assert(pointProcAddressing.size() == mesh().points().size());

            // Count the number of global static points including scalar points
            nbGlobalStaticFaceCenters[Pstream::myProcNo()] =
                nbStaticFaceCenters;
            nbGlobalFixedFaceCenters[Pstream::myProcNo()] = nbFixedFaceCenters;
            nbGlobalMovingFaceCenters[Pstream::myProcNo()] =
                nbMovingFaceCenters;
            reduce(nbGlobalStaticFaceCenters, sumOp<labelList>());
            reduce(nbGlobalFixedFaceCenters, sumOp<labelList>());
            reduce(nbGlobalMovingFaceCenters, sumOp<labelList>());
            nbStaticFaceCenters = sum(nbGlobalStaticFaceCenters);
            nbFixedFaceCenters = sum(nbGlobalFixedFaceCenters);

            if (not faceCellCenters)
                nbMovingFaceCenters = sum(nbGlobalMovingFaceCenters);

            // Construct a list with all the global point labels, thus including
            // also scalar points. Thereafter, construct a list of static
            // control list which indicates whether the point is already
            // included or not. Use this later to build a list of the unique
            // static control points.
            labelList globalStaticPointsList(nbStaticFaceCenters, 0);
            labelList globalFixedPointsList(nbFixedFaceCenters, 0);
            labelList globalMovingPointsList(nbMovingFaceCenters, 0);
            labelList globalMovingPointsPatchIds(nbMovingFaceCenters, 0);
            labelList globalMovingPointsIndices(nbMovingFaceCenters, 0);

            globalStaticOffsetNonUnique = 0;

            for (int i = 0; i < Pstream::myProcNo(); i++)
                globalStaticOffsetNonUnique += nbGlobalStaticFaceCenters[i];

            globalFixedOffsetNonUnique = 0;

            for (int i = 0; i < Pstream::myProcNo(); i++)
                globalFixedOffsetNonUnique += nbGlobalFixedFaceCenters[i];

            globalMovingOffsetNonUnique = 0;

            for (int i = 0; i < Pstream::myProcNo(); i++)
                globalMovingOffsetNonUnique += nbGlobalMovingFaceCenters[i];

            for (auto label : staticControlPointLabels)
            {
                globalStaticPointsList
                [
                    label.second + globalStaticOffsetNonUnique
                ] = pointProcAddressing[label.first];
            }

            for (auto label : fixedControlPointLabels)
            {
                globalFixedPointsList
                [
                    label.second + globalFixedOffsetNonUnique
                ] = pointProcAddressing[label.first];
            }

            for
            (
                unsigned int i = 0;
                i < movingControlPointLabelsVector.size();
                ++i
            )
            {
                globalMovingPointsList[i + globalMovingOffsetNonUnique] =
                    pointProcAddressing[movingControlPointLabelsVector[i]];
                globalMovingPointsPatchIds[i + globalMovingOffsetNonUnique] =
                    movingControlPointPatchIds[i];
                globalMovingPointsIndices[i + globalMovingOffsetNonUnique] =
                    movingControlPointIndices[i];
            }

            reduce(globalStaticPointsList, sumOp<labelList>());
            reduce(globalFixedPointsList, sumOp<labelList>());

            if (not faceCellCenters)
            {
                reduce(globalMovingPointsList, sumOp<labelList>());
                reduce(globalMovingPointsPatchIds, sumOp<labelList>());
                reduce(globalMovingPointsIndices, sumOp<labelList>());
            }

            // Construct a list of static control points which indicate whether
            // should be included or not.

            globalStaticPointsListEnabled.resize(nbStaticFaceCenters);
            globalStaticPointsListEnabled = 0;
            globalFixedPointsListEnabled.resize(nbFixedFaceCenters);
            globalFixedPointsListEnabled = 0;
            globalMovingPointsListEnabled.resize(nbMovingFaceCenters);
            globalMovingPointsListEnabled = 0;
            forAll(globalStaticPointsList, i)
            {
                if
                (
                    staticControlGlobalPointLabels.find
                    (
                        globalStaticPointsList[i]
                    )
                 == staticControlGlobalPointLabels.end()
                )
                {
                    staticControlGlobalPointLabels[globalStaticPointsList[i]] =
                        staticControlGlobalPointLabels.size() - 1;
                    globalStaticPointsListEnabled[i] = 1;
                }
            }

            forAll(globalFixedPointsList, i)
            {
                if
                (
                    staticControlGlobalPointLabels.find
                    (
                        globalFixedPointsList[i]
                    )
                 == staticControlGlobalPointLabels.end()
                 && fixedControlGlobalPointLabels.find(globalFixedPointsList[i])
                 == fixedControlGlobalPointLabels.end()
                )
                {
                    fixedControlGlobalPointLabels[globalFixedPointsList[i]] =
                        fixedControlGlobalPointLabels.size() - 1;
                    globalFixedPointsListEnabled[i] = 1;
                }
            }

            if (not faceCellCenters)
            {
                forAll(movingPatchIDs, patchI)
                {
                    const labelList& meshPoints =
                        mesh().boundaryMesh()[movingPatchIDs[patchI]]
                       .meshPoints();
                    globalMovingPointsLabelList[movingPatchIDs[patchI]] =
                        labelList(meshPoints.size(), 0);
                }

                forAll(globalMovingPointsList, i)
                {
                    if
                    (
                        staticControlGlobalPointLabels.find
                        (
                            globalMovingPointsList[i]
                        )
                     == staticControlGlobalPointLabels.end()
                     && fixedControlGlobalPointLabels.find
                        (
                            globalMovingPointsList[i]
                        )
                     == fixedControlGlobalPointLabels.end()
                     && movingControlGlobalPointLabelsMap.find
                        (
                            globalMovingPointsList[i]
                        )
                     == movingControlGlobalPointLabelsMap.end()
                    )
                    {
                        movingControlGlobalPointLabelsMap
                        [
                            globalMovingPointsList[i]
                        ] = movingControlGlobalPointLabelsMap.size() - 1;
                        globalMovingPointsListEnabled[i] = 1;

                        if
                        (
                            static_cast<unsigned int>(i)
                          < movingControlPointLabelsVector.size()
                          + globalMovingOffsetNonUnique
                         && static_cast<unsigned int>(i)
                         >= globalMovingOffsetNonUnique
                        )
                        {
                            label patchId = globalMovingPointsPatchIds[i];
                            label index = globalMovingPointsIndices[i];
                            globalMovingPointsLabelList[patchId][index] = 1;
                        }
                    }
                }
            }

            // Count the number of local unique static points
            nbStaticFaceCenters = 0;

            for (auto label : staticControlPointLabels)
            {
                if
                (
                    globalStaticPointsListEnabled
                    [
                        label.second + globalStaticOffsetNonUnique
                    ] == 1
                )
                    nbStaticFaceCenters++;
            }

            nbFixedFaceCenters = 0;

            for (auto label : fixedControlPointLabels)
            {
                if
                (
                    globalFixedPointsListEnabled
                    [
                        label.second + globalFixedOffsetNonUnique
                    ] == 1
                )
                    nbFixedFaceCenters++;
            }

            if (not faceCellCenters)
            {
                nbMovingFaceCenters = 0;

                for
                (
                    unsigned int i = 0;
                    i < movingControlPointLabelsVector.size();
                    ++i
                )
                {
                    if
                    (
                        globalMovingPointsListEnabled
                        [
                            i + globalMovingOffsetNonUnique
                        ] == 1
                    )
                        nbMovingFaceCenters++;
                }
            }
        }

        // Calculate sum of all faces on each processor
        nbGlobalStaticFaceCenters = 0;
        nbGlobalFixedFaceCenters = 0;
        nbGlobalMovingFaceCenters = 0;
        nbGlobalMovingFaceCenters[Pstream::myProcNo()] = nbMovingFaceCenters;
        nbGlobalStaticFaceCenters[Pstream::myProcNo()] = nbStaticFaceCenters;
        nbGlobalFixedFaceCenters[Pstream::myProcNo()] = nbFixedFaceCenters;
        nbGlobalFaceCenters[Pstream::myProcNo()] =
            nbMovingFaceCenters + nbStaticFaceCenters + nbFixedFaceCenters;

        reduce(nbGlobalMovingFaceCenters, sumOp<labelList>());
        reduce(nbGlobalStaticFaceCenters, sumOp<labelList>());
        reduce(nbGlobalFixedFaceCenters, sumOp<labelList>());
        reduce(nbGlobalFaceCenters, sumOp<labelList>());
    }

    nbMovingFaceCenters = sum(nbGlobalMovingFaceCenters);
    nbStaticFaceCenters = sum(nbGlobalStaticFaceCenters);
    nbFixedFaceCenters = sum(nbGlobalFixedFaceCenters);
    nbFaceCenters = sum(nbGlobalFaceCenters);


    // Determine the offset taking into account multiple processors

    int globalMovingOffset = 0;

    for (int i = 0; i < Pstream::myProcNo(); i++)
        globalMovingOffset += nbGlobalMovingFaceCenters[i];

    int globalStaticOffset = nbMovingFaceCenters;

    for (int i = 0; i < Pstream::myProcNo(); i++)
        globalStaticOffset += nbGlobalStaticFaceCenters[i];

    int globalFixedOffset = nbMovingFaceCenters + nbStaticFaceCenters;

    for (int i = 0; i < Pstream::myProcNo(); i++)
        globalFixedOffset += nbGlobalFixedFaceCenters[i];

    if (!rbf->rbf->computed)
    {
        rbf::matrix positions(nbFaceCenters, mesh().nGeometricD());
        positions.setZero();

        const Foam::pointField& points = mesh().points();

        vectorField positionsField(positions.rows(), vector::zero);

        if (faceCellCenters)
        {
            int offset = 0;

            forAll(movingPatchIDs, i)
            {
                const Foam::vectorField::subField faceCentres =
                    mesh().boundaryMesh()[movingPatchIDs[i]].faceCentres();

                // Set the positions for patch i
                forAll(faceCentres, j)
                {
                    positionsField[j + offset + globalMovingOffset] =
                        faceCentres[j];
                }

                offset += faceCentres.size();
            }
        }

        int index = 0;

        if (not faceCellCenters)
        {
            for
            (
                unsigned int i = 0;
                i < movingControlPointLabelsVector.size();
                ++i
            )
            {
                if
                (
                    globalMovingPointsListEnabled
                    [
                        i + globalMovingOffsetNonUnique
                    ] == 1
                )
                {
                    assert(index + globalMovingOffset < positionsField.size());
                    positionsField[index + globalMovingOffset] =
                        points[movingControlPointLabelsVector[i]];
                    index++;
                }
            }

            assert(index == nbGlobalMovingFaceCenters[Pstream::myProcNo()]);
        }

        index = 0;

        for (auto label : staticControlPointLabels)
        {
            if
            (
                globalStaticPointsListEnabled
                [
                    label.second + globalStaticOffsetNonUnique
                ] == 1
            )
            {
                positionsField[index + globalStaticOffset] =
                    points[label.first];
                index++;
            }
        }

        assert(index == nbGlobalStaticFaceCenters[Pstream::myProcNo()]);

        index = 0;

        for (auto label : fixedControlPointLabels)
        {
            if
            (
                globalFixedPointsListEnabled
                [
                    label.second + globalFixedOffsetNonUnique
                ] == 1
            )
            {
                assert(index + globalFixedOffset < positionsField.size());
                positionsField[index + globalFixedOffset] = points[label.first];
                index++;
            }
        }

        assert(index == nbGlobalFixedFaceCenters[Pstream::myProcNo()]);

        reduce(positionsField, FieldSumOp<vector>());

        // Copy the FOAM vector field to an Eigen matrix
        for (int i = 0; i < positions.rows(); i++)
            for (int j = 0; j < positions.cols(); j++)
                positions(i, j) = positionsField[i][j];

        /*
         * Step 2: Build a matrix with the positions of every vertex in the
         * local mesh. This is only local information and does not need to be
         * communicated to other processors.
         */

        // Determine the number of points by using the 2d corrector
        nbPoints = 0;
        forAll(points, i)
        {
            if (twoDCorrector.marker()[i] == 0)
                nbPoints++;
        }

        rbf::matrix positionsInterpolation(nbPoints, positions.cols());

        index = 0;
        forAll(points, i)
        {
            if (twoDCorrector.marker()[i] == 0)
            {
                for (int j = 0; j < positionsInterpolation.cols(); j++)
                    positionsInterpolation(index, j) = points[i][j];

                index++;
            }
        }

        rbf->compute(positions, positionsInterpolation);

        rbf->setNbMovingAndStaticFaceCenters
        (
            nbMovingFaceCenters,
            nbStaticFaceCenters + nbFixedFaceCenters
        );
    }

    /*
     * Step 3: Build a matrix with the displacement/motion of the face center
     * positions of the static patches and the moving patches.
     * The motion needs to be communicated to every process at every mesh
     * deformation. This is considered to be the most expensive step with
     * regards to parallel scalability of the overall algorithm.
     */

    rbf::matrix values(nbFaceCenters, mesh().nGeometricD());
    values.setZero();

    vectorField valuesField(values.rows(), vector::zero);

    if (faceCellCenters)
    {
        int offset = 0;

        forAll(movingPatchIDs, i)
        {
            const Foam::vectorField::subField faceCentres =
                mesh().boundaryMesh()[movingPatchIDs[i]].faceCentres();

            forAll(motionCenters[movingPatchIDs[i]], j)
            {
                valuesField[j + offset + globalMovingOffset] =
                    motionCenters[movingPatchIDs[i]][j];
            }

            offset += faceCentres.size();
        }
    }

    if (not faceCellCenters)
    {
        int index = 0;

        forAll(movingPatchIDs, patchI)
        {
            forAll(globalMovingPointsLabelList[movingPatchIDs[patchI]], j)
            {
                if (globalMovingPointsLabelList[movingPatchIDs[patchI]][j] == 1)
                {
                    valuesField[index + globalMovingOffset] =
                        motionCenters[movingPatchIDs[patchI]][j];
                    index++;
                }
            }
        }

        assert(index == nbGlobalMovingFaceCenters[Pstream::myProcNo()]);
    }

    reduce(valuesField, FieldSumOp<vector>());

    // Copy the FOAM vector field to an Eigen matrix
    for (int i = 0; i < values.rows(); i++)
        for (int j = 0; j < values.cols(); j++)
            values(i, j) = valuesField[i][j];

    /*
     * Step 4: Perform the interpolation from the face centers to the complete
     * mesh
     */

    rbf::matrix valuesInterpolation(nbPoints, values.cols());
    valuesInterpolation.setZero();

    if (cpu)
        rbf->rbf->computed = false;

    rbf->interpolate(values, valuesInterpolation);

    // Apply the 2d correction

    vectorField valuesInterpolationField
    (
        mesh().points().size(),
        Foam::vector::zero
    );
    int index = 0;
    forAll(valuesInterpolationField, i)
    {
        if (twoDCorrector.marker()[i] == 0)
        {
            for (int j = 0; j < valuesInterpolation.cols(); j++)
                valuesInterpolationField[i][j] = valuesInterpolation(index, j);

            index++;
        }
    }

    twoDCorrector.setShadowSide(valuesInterpolationField);

    /*
     * Step 4b: Optionally blend the interpolation error at the moving and
     * fixed patch points into the nearby points, before these patch points
     * are set below
     */

    if (blending_ && pointMotionSet)
    {
        blendBoundaryError(valuesInterpolationField);
    }
    else if (blendingExplicit_ && !blendingWarned_)
    {
        // The blending needs the prescribed point motion of setMotion
        WarningInFunction
            << "errorBlending is applied only to motion given with"
            << " setMotion, e.g. by the RBF fluid mesh motion coupler:"
            << " it is skipped for this update" << endl;

        blendingWarned_ = true;
    }

    /*
     * Step 5: Correct the mesh vertices of the fixed patches. Set these
     * displacements to zero.
     */

    // Loop over all the patches, and set the fixed patches to zero.

    forAll(mesh().boundaryMesh(), i)
    {
        const labelList& meshPoints = mesh().boundaryMesh()[i].meshPoints();

        bool isFixedPatch = false;
        forAll(fixedPatchIDs, j)
        {
            if (i == fixedPatchIDs[j])
                isFixedPatch = true;
        }

        if (isFixedPatch)
        {
            for (int j = 0; j < meshPoints.size(); j++)
                valuesInterpolationField[meshPoints[j]] = Foam::vector::zero;
        }
    }


    /*
     * Step 5b: Impose the prescribed point motion on the moving patches.
     * The RBF interpolation reproduces the motion of the control points only,
     * i.e. of the face centres (faceCellCenters) or of the points selected by
     * the coarsening, so the other moving patch points would not follow the
     * prescribed motion. In a fluid-solid interaction, the fluid interface
     * would then not match the solid interface, and the coupling iterations
     * would not converge.
     */

    if (pointMotionSet)
    {
        imposeMovingPatchMotion(valuesInterpolationField);
    }

    /*
     * Step 6: Set the motion of the mesh vertices
     */

    assert(newPoints.size() == valuesInterpolationField.size());

    newPoints = valuesInterpolationField;
}
