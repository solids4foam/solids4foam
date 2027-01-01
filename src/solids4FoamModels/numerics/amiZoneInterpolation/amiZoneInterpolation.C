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

Partly based on
    src/foam/interpolations/GGIInterpolation/GGIInterpolationWeights.C
    of foam-extend-4.1, whose header says:
        For copyright notice see file Copyright
    Author named in the original: Hrvoje Jasak, Wikki Ltd. All rights reserved
    It is distributed under the GNU General Public License, version 3 or
    (at your option) any later version.

\*---------------------------------------------------------------------------*/

#ifdef OPENFOAM_NOT_EXTEND

#include "amiZoneInterpolation.H"
#include "triangleWeights.H"
#include "demandDrivenData.H"
#ifdef OPENFOAM_ORG
    #include "newAMIMethod.H"
    #include "newDirectAMI.H"
    #include "newMapNearestAMI.H"
    #include "newFaceAreaWeightAMI.H"
    #include "newPartialFaceAreaWeightAMI.H"
    #include "newSweptFaceAreaWeightAMI.H"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(amiZoneInterpolation, 0);

#ifdef OPENFOAM_ORG
    makeAMIMethod(amiZoneInterpolation);
    makeAMIMethodType(amiZoneInterpolation, newDirectAMI);
    makeAMIMethodType(amiZoneInterpolation, newMapNearestAMI);
    makeAMIMethodType(amiZoneInterpolation, newFaceAreaWeightAMI);
    makeAMIMethodType(amiZoneInterpolation, newPartialFaceAreaWeightAMI);
    makeAMIMethodType(amiZoneInterpolation, newSweptFaceAreaWeightAMI);
#endif
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::amiZoneInterpolation::calcSourcePointAddressing() const
{
    // Find source points addressing
    if (sourcePointAddressingPtr_)
    {
        FatalErrorIn
        (
            "void amiZoneInterpolation::"
            "calcSourcePointAddressing() const"
        )
            << "Source points addressing already exists"
                << abort(FatalError);
    }

    sourcePointAddressingPtr_ =
        new List<labelPair>
        (
            sourcePatch_.nPoints(),
            labelPair(-1,-1)
        );
    List<labelPair>& sourcePointAddr = *sourcePointAddressingPtr_;

    sourcePointDistancePtr_ =
        new scalarField
        (
            sourcePatch_.nPoints(),
            GREAT
        );
    scalarField& sourcePointDist = *sourcePointDistancePtr_;

    const labelListList& sourceFaceAddr = this->srcAddress();

    const labelListList& pointFaces = sourcePatch_.pointFaces();

    const faceList& targetFaces = targetPatch_.localFaces();
    const pointField& targetPoints = targetPatch_.localPoints();

    const pointField& sourcePoints = sourcePatch_.localPoints();

    forAll(sourcePointAddr, pointI)
    {
        const point& P = sourcePoints[pointI];

        labelHashSet possibleTargetFacesSet;

        const labelList& curPointFaces = pointFaces[pointI];
        forAll(curPointFaces, faceI)
        {
            label curFace = curPointFaces[faceI];

            const labelList& curTargetFaces = sourceFaceAddr[curFace];

            forAll(curTargetFaces, fI)
            {
                if (!possibleTargetFacesSet.found(curTargetFaces[fI]))
                {
                    possibleTargetFacesSet.insert(curTargetFaces[fI]);
                }
            }
        }

        labelList possibleTargetFaces = possibleTargetFacesSet.toc();

        scalar MinEta = -GREAT;
        labelPair faceTriangle(-1, -1);
        scalar distance = GREAT;

        forAll(possibleTargetFaces, faceI)
        {
            label curTargetFace = possibleTargetFaces[faceI];

            const face& f = targetFaces[curTargetFace];

            point ctr = Foam::average(f.points(targetPoints));

            point nextPoint = ctr;

            for (label pI = 0; pI < f.size(); pI++)
            {
                nextPoint = targetPoints[f.nextLabel(pI)];

                triPointRef t
                (
                    targetPoints[f[pI]],
                    nextPoint,
                    ctr
                );

                // Area normal on all versions: t.normal() is the unit normal
                // in OpenFOAM.org, which would break the areal coordinates
                vector n = triangleAreaNormal(t);
                scalar A = mag(n);
                n /= A;

                // Intersection point
                point I = P + n*(n&(t.a() - P));

                // Areal coordinates
                scalarField eta(3, 0);

                eta[0] =
                    (triangleAreaNormal(triPointRef(I, t.b(), t.c())) & n)/A;
                eta[1] =
                    (triangleAreaNormal(triPointRef(I, t.c(), t.a())) & n)/A;
                eta[2] =
                    (triangleAreaNormal(triPointRef(I, t.a(), t.b())) & n)/A;

                scalar minEta = min(eta);

                if (minEta > MinEta)
                {
                    MinEta = minEta;
                    faceTriangle.first() = curTargetFace;
                    faceTriangle.second() = pI;

                    distance = ((P - I)&n);
                }
            }
        }

        sourcePointAddr[pointI] = faceTriangle;
        sourcePointDist[pointI] = distance;
    }
}


void Foam::amiZoneInterpolation::calcSourcePointWeights() const
{
    // Find source point weights
    if (sourcePointWeightsPtr_)
    {
        FatalErrorIn
        (
            "void amiZoneInterpolation::"
            "calcSourcePointAddressing() const"
        )
            << "Source point weights already exist"
                << abort(FatalError);
    }

    // sourcePointWeightsPtr_ =
    //     new FieldField<Field, scalar>(sourcePatch_.nPoints());
    // FieldField<Field, scalar>& sourcePointWeights = *sourcePointWeightsPtr_;
    sourcePointWeightsPtr_ =
        new List< List<scalar> >(sourcePatch_.nPoints());
    List< List<scalar> >& sourcePointWeights = *sourcePointWeightsPtr_;

    const faceList& targetFaces = targetPatch_.localFaces();
    const pointField& targetPoints = targetPatch_.localPoints();

    const pointField& sourcePoints = sourcePatch_.localPoints();

    const List<labelPair>& addr = this->sourcePointAddr();

    forAll(sourcePointWeights, pointI)
    {
        if (addr[pointI].first() != -1)
        {
            const point& P = sourcePoints[pointI];

            const face& hitFace =
                targetFaces[addr[pointI].first()];

            point ctr = Foam::average(hitFace.points(targetPoints));

            label pI = addr[pointI].second();

            triPointRef t
            (
                targetPoints[hitFace[pI]],
                targetPoints[hitFace.nextLabel(pI)],
                ctr
            );

            vector n = t.normal();
            n /= mag(n);

            // Intersection point
            point I = P + n*(n&(t.a() - P));

            sourcePointWeights[pointI] = List<scalar>(3);

            // sourcePointWeights[pointI][0] = t.Ni(0, I);
            // sourcePointWeights[pointI][1] = t.Ni(1, I);
            // sourcePointWeights[pointI][2] = t.Ni(2, I);

            // Scale-invariant weights: triangle::pointToBarycentric takes
            // interface triangles finer than about 0.3 mm as degenerate
            const FixedList<scalar, 3> w(triangleWeights(t, I));
            sourcePointWeights[pointI][0] = w[0];
            sourcePointWeights[pointI][1] = w[1];
            sourcePointWeights[pointI][2] = w[2];
        }
        else
        {
            sourcePointWeights[pointI] = List<scalar>(0);
        }
    }
}


void Foam::amiZoneInterpolation::calcTargetPointAddressing() const
{
    // Find source points addressing
    if (targetPointAddressingPtr_)
    {
        FatalErrorIn
        (
            "void amiZoneInterpolation::"
            "calcTargetPointAddressing() const"
        )
            << "Target points addressing already exists"
                << abort(FatalError);
    }

    targetPointAddressingPtr_ =
        new List<labelPair>
        (
            targetPatch_.nPoints(),
            labelPair(-1,-1)
        );
    List<labelPair>& targetPointAddr = *targetPointAddressingPtr_;

    targetPointDistancePtr_ =
        new scalarField
        (
            targetPatch_.nPoints(),
            GREAT
        );
    scalarField& targetPointDist = *targetPointDistancePtr_;

    const labelListList& targetFaceAddr = this->tgtAddress();

    const labelListList& pointFaces = targetPatch_.pointFaces();

    const faceList& sourceFaces = sourcePatch_.localFaces();
    const pointField& sourcePoints = sourcePatch_.localPoints();

    const pointField& targetPoints = targetPatch_.localPoints();

    forAll(targetPointAddr, pointI)
    {
        const point& P = targetPoints[pointI];

        labelHashSet possibleSourceFacesSet;

        const labelList& curPointFaces = pointFaces[pointI];
        forAll(curPointFaces, faceI)
        {
            label curFace = curPointFaces[faceI];

            const labelList& curSourceFaces = targetFaceAddr[curFace];

            forAll(curSourceFaces, fI)
            {
                if (!possibleSourceFacesSet.found(curSourceFaces[fI]))
                {
                    possibleSourceFacesSet.insert(curSourceFaces[fI]);
                }
            }
        }

        labelList possibleSourceFaces = possibleSourceFacesSet.toc();

        scalar MinEta = -GREAT;
        labelPair faceTriangle(-1, -1);
        scalar distance = GREAT;

        forAll(possibleSourceFaces, faceI)
        {
            label curSourceFace = possibleSourceFaces[faceI];

            const face& f = sourceFaces[curSourceFace];

            point ctr = Foam::average(f.points(sourcePoints));

            point nextPoint = ctr;

            for (label pI = 0; pI < f.size(); pI++)
            {
                nextPoint = sourcePoints[f.nextLabel(pI)];

                triPointRef t
                (
                    sourcePoints[f[pI]],
                    nextPoint,
                    ctr
                );

                // Area normal on all versions: t.normal() is the unit normal
                // in OpenFOAM.org, which would break the areal coordinates
                vector n = triangleAreaNormal(t);
                scalar A = mag(n);
                n /= A;

                // Intersection point
                point I = P + n*(n&(t.a() - P));

                // Areal coordinates
                scalarField eta(3, 0);

                eta[0] =
                    (triangleAreaNormal(triPointRef(I, t.b(), t.c())) & n)/A;
                eta[1] =
                    (triangleAreaNormal(triPointRef(I, t.c(), t.a())) & n)/A;
                eta[2] =
                    (triangleAreaNormal(triPointRef(I, t.a(), t.b())) & n)/A;

                scalar minEta = min(eta);

                if (minEta > MinEta)
                {
                    MinEta = minEta;
                    faceTriangle.first() = curSourceFace;
                    faceTriangle.second() = pI;

                    distance = ((P - I)&n);
                }
            }
        }

//         Info<< "MinEta " << MinEta << endl;

        targetPointAddr[pointI] = faceTriangle;
        targetPointDist[pointI] = distance;
    }
}


void Foam::amiZoneInterpolation::calcTargetPointWeights() const
{
    // Find source point weights
    if (targetPointWeightsPtr_)
    {
        FatalErrorIn
        (
            "void amiZoneInterpolation::"
            "calcTargetPointAddressing() const"
        )
            << "Target point weights already exist"
                << abort(FatalError);
    }

    // targetPointWeightsPtr_ =
    //     new FieldField<Field, scalar>(targetPatch_.nPoints());
    // FieldField<Field, scalar>& targetPointWeights = *targetPointWeightsPtr_;
    targetPointWeightsPtr_ =
        new List< List<scalar> >(targetPatch_.nPoints());
    List< List<scalar> >& targetPointWeights = *targetPointWeightsPtr_;

    const faceList& sourceFaces = sourcePatch_.localFaces();
    const pointField& sourcePoints = sourcePatch_.localPoints();

    const pointField& targetPoints = targetPatch_.localPoints();

    const List<labelPair>& addr = this->targetPointAddr();

    forAll(targetPointWeights, pointI)
    {
        if (addr[pointI].first() != -1)
        {
            const point& P = targetPoints[pointI];

            const face& hitFace =
                sourceFaces[addr[pointI].first()];

            point ctr = Foam::average(hitFace.points(sourcePoints));

            label pI = addr[pointI].second();

            triPointRef t
            (
                sourcePoints[hitFace[pI]],
                sourcePoints[hitFace.nextLabel(pI)],
                ctr
            );

            vector n = t.normal();
            n /= mag(n);

            // Intersection point
            point I = P + n*(n&(t.a() - P));

            targetPointWeights[pointI] = List<scalar>(3);

            // targetPointWeights[pointI][0] = t.Ni(0, I);
            // targetPointWeights[pointI][1] = t.Ni(1, I);
            // targetPointWeights[pointI][2] = t.Ni(2, I);

            // Scale-invariant weights: triangle::pointToBarycentric takes
            // interface triangles finer than about 0.3 mm as degenerate
            const FixedList<scalar, 3> w(triangleWeights(t, I));
            targetPointWeights[pointI][0] = w[0];
            targetPointWeights[pointI][1] = w[1];
            targetPointWeights[pointI][2] = w[2];
        }
        else
        {
            targetPointWeights[pointI] = List<scalar>(0);
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::amiZoneInterpolation::amiZoneInterpolation
(
    const standAlonePatch& srcPatch,
    const standAlonePatch& tgtPatch,
    const faceAreaIntersect::triangulationMode& triMode,
    const bool requireMatch,
    const scalar lowWeightCorrection,
    const bool reverseTarget,
    const bool useGlobalPolyPatch
)
:
#ifdef OPENFOAM_COM
    faceAreaWeightAMIS4F
    (
        requireMatch,
        reverseTarget,
        lowWeightCorrection,
        triMode,
        true // restartUncoveredSourceFace
        // useGlobalPolyPatch: this is set below
    ),
#else
    newAMIInterpolation<standAlonePatch, standAlonePatch>
    (
        srcPatch,
        tgtPatch,
        triMode,
        true,
        imFaceAreaWeight,
        -1,
        false,
        useGlobalPolyPatch
    ),
#endif
    sourcePatch_(srcPatch),
    targetPatch_(tgtPatch),
// #ifdef OPENFOAM_COM
//     sourcePrimPatchPtr_(),
//     targetPrimPatchPtr_(),
// #endif
    sourcePatchInterp_(sourcePatch_),
    targetPatchInterp_(targetPatch_),
    sourcePointAddressingPtr_(nullptr),
    sourcePointWeightsPtr_(nullptr),
    sourcePointDistancePtr_(nullptr),
    targetPointAddressingPtr_(nullptr),
    targetPointWeightsPtr_(nullptr),
    targetPointDistancePtr_(nullptr)
{
#ifdef OPENFOAM_COM
    // Set useGlobalPolyPatch switch before calling calculate
    this->useGlobalPolyPatch() = useGlobalPolyPatch;

    // Calculate AMI weights and addressing
    calculate(sourcePatch_, targetPatch_);
#endif
}


// * * * * * * * * * * * * * * * * Destructor * * * * * * * * * * * * * * * //

Foam::amiZoneInterpolation::~amiZoneInterpolation()
{
    deleteDemandDrivenData(sourcePointAddressingPtr_);
    deleteDemandDrivenData(sourcePointWeightsPtr_);
    deleteDemandDrivenData(sourcePointDistancePtr_);
    deleteDemandDrivenData(targetPointAddressingPtr_);
    deleteDemandDrivenData(targetPointWeightsPtr_);
    deleteDemandDrivenData(targetPointDistancePtr_);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

const Foam::List<Foam::labelPair>&
Foam::amiZoneInterpolation::sourcePointAddr() const
{
    if (!sourcePointAddressingPtr_)
    {
        calcSourcePointAddressing();
    }

    return *sourcePointAddressingPtr_;
}


const Foam::List< Foam::List<Foam::scalar> >&
Foam::amiZoneInterpolation::sourcePointWeights() const
{
    if (!sourcePointWeightsPtr_)
    {
        calcSourcePointWeights();
    }

    return *sourcePointWeightsPtr_;
}


const Foam::scalarField&
Foam::amiZoneInterpolation::sourcePointDistanceToIntersection() const
{
    if (!sourcePointDistancePtr_)
    {
        calcSourcePointAddressing();
    }

    return *sourcePointDistancePtr_;
}


const Foam::List<Foam::labelPair>&
Foam::amiZoneInterpolation::targetPointAddr() const
{
    if (!targetPointAddressingPtr_)
    {
        calcTargetPointAddressing();
    }

    return *targetPointAddressingPtr_;
}


const Foam::List< Foam::List<Foam::scalar> >&
Foam::amiZoneInterpolation::targetPointWeights() const
{
    if (!targetPointWeightsPtr_)
    {
        calcTargetPointWeights();
    }

    return *targetPointWeightsPtr_;
}


const Foam::scalarField&
Foam::amiZoneInterpolation::targetPointDistanceToIntersection() const
{
    if (!targetPointDistancePtr_)
    {
        calcTargetPointAddressing();
    }

    return *targetPointDistancePtr_;
}

void Foam::amiZoneInterpolation::movePoints()
{
#ifdef OPENFOAM_COM
    this->upToDate() = false;

    calculate(sourcePatch_, targetPatch_);
#endif
}

#endif // end of #ifdef OPENFOAM_NOT_EXTEND

// ************************************************************************* //
