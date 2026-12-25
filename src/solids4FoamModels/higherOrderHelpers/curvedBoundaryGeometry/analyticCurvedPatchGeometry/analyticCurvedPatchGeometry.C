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

#include "analyticCurvedPatchGeometry.H"
#include "addToRunTimeSelectionTable.H"
#include "polyMesh.H"
#include "PstreamReduceOps.H"
#ifdef FOAMEXTEND
    #include "foamTime.H"
#else
    #include "Time.H"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(analyticCurvedPatchGeometry, 0);
addToRunTimeSelectionTable
(
    curvedPatchGeometry,
    analyticCurvedPatchGeometry,
    dictionary
);


// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

scalar analyticCurvedPatchGeometry::differenceStep(const polyPatch& patch)
{
    const edgeList& edges = patch.edges();
    const pointField& points = patch.localPoints();

    scalar minEdgeLength = GREAT;

    forAll(edges, edgeI)
    {
        minEdgeLength = min(minEdgeLength, edges[edgeI].mag(points));
    }

    // The shortest edge of the whole patch, so that the step, and with it
    // the area scale, does not depend on the decomposition
    reduce(minEdgeLength, minOp<scalar>());

    // A patch without faces has no point to project
    if (minEdgeLength > 0.5*GREAT)
    {
        return 0;
    }

    return 1e-3*minEdgeLength;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

analyticCurvedPatchGeometry::analyticCurvedPatchGeometry
(
    const polyPatch& patch,
    const dictionary& dict
)
:
    curvedPatchGeometry(),
    surfacePtr_
    (
        searchableSurface::New
        (
            word(dict.lookup("surface")),
            IOobject
            (
                word(patch.name() + "CurvedPatchGeometry"),
                patch.boundaryMesh().mesh().time().constant(),
                patch.boundaryMesh().mesh().time(),
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            dict
        )
    ),
    step_(differenceStep(patch))
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void analyticCurvedPatchGeometry::project
(
    const point& x,
    const vector& faceNormal,
    point& surfacePoint,
    vector& surfaceNormal,
    scalar& areaScale
) const
{
    const searchableSurface& surface = surfacePtr_();

    // Two unit vectors in the plane of the face, normal to each other
    vector t1 = faceNormal ^ vector(1, 0, 0);

    if (mag(t1) < 0.5)
    {
        t1 = faceNormal ^ vector(0, 1, 0);
    }

    t1 /= mag(t1);

    const vector t2 = faceNormal ^ t1;

    // The point x, and the points one step away from it along t1 and t2
    pointField samples(5, x);
    samples[1] += step_*t1;
    samples[2] -= step_*t1;
    samples[3] += step_*t2;
    samples[4] -= step_*t2;

    // The closest points of the surface
    List<pointIndexHit> nearest;
    surface.findNearest(samples, scalarField(samples.size(), GREAT), nearest);

    forAll(nearest, sampleI)
    {
        if (!nearest[sampleI].hit())
        {
            FatalErrorInFunction
                << "No point of the " << surface.type() << " surface was"
                << " found for the point " << samples[sampleI]
                << exit(FatalError);
        }
    }

    surfacePoint = nearest[0].hitPoint();

    // The normal of the surface, which points out of the domain as the face
    // normal does
    vectorField normals;
    surface.getNormal(List<pointIndexHit>(1, nearest[0]), normals);

    surfaceNormal = normals[0]/mag(normals[0]);

    if ((surfaceNormal & faceNormal) < 0)
    {
        surfaceNormal = -surfaceNormal;
    }

    // The area scale is the area of the image of a unit square of the face
    // with its sides along t1 and t2
    areaScale =
        mag
        (
            (nearest[1].hitPoint() - nearest[2].hitPoint())
          ^ (nearest[3].hitPoint() - nearest[4].hitPoint())
        )
       /sqr(2*step_);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
