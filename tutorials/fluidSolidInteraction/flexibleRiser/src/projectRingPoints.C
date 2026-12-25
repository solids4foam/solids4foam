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

Application
    projectRingPoints

Description
    Moves the points that refineMesh added to the O-grid ring around the
    riser onto the circles.

    refineMesh puts new points at the middle of the straight mesh edges, so
    the points that it adds between two neighbouring points of a circular
    mesh line lie on the chord rather than on the circle. The riser surface
    of the fluid mesh then does not coincide with that of the solid mesh,
    whose points are all on the circle of radius D/2.

    This utility moves these points radially back onto their circle, so that
    the fluid and solid meshes conform at the interface. It must be run
    exactly once, after refineMesh has refined the cells next to the riser
    once. The riser axis is the z axis.

Usage
    projectRingPoints [-region name] <nCirc> <ringRadius>

    where nCirc is the number of cells around the riser per quadrant in the
    blockMeshDict, that is, before refinement, and ringRadius is the outer
    radius of the O-grid ring.

Author
    Ivan Batistić, University of Zagreb.

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "polyMesh.H"
#include "pointIOField.H"
#include "mathematicalConstants.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Move the points that refineMesh added to the O-grid ring around the"
        " riser from the chords onto the circles"
    );
    argList::noParallel();
    argList::addArgument
    (
        "nCirc",
        "Number of cells around the riser per quadrant, before refinement"
    );
    argList::addArgument("ringRadius", "Outer radius of the O-grid ring");

    #include "addRegionOption.H"
    #include "setRootCase.H"
    #include "createTime.H"
    #include "getRegionOption.H"

    const label nCirc = args.get<label>(1);
    const scalar ringRadius = args.get<scalar>(2);

    const fileName meshDir(polyMesh::meshDir(regionName));

    pointIOField points
    (
        IOobject
        (
            "points",
            runTime.findInstance(meshDir, "points"),
            meshDir,
            runTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        )
    );

    // Angle between neighbouring points of a circular line after refinement
    const scalar dTheta = 2*constant::mathematical::pi/(8*nCirc);

    // A point on the chord halfway between two points of a circle is at
    // cos(dTheta) times the radius of the circle
    const scalar scale = 1/Foam::cos(dTheta);

    label nRing = 0;
    label nMoved = 0;

    forAll(points, pointI)
    {
        point& p = points[pointI];

        if (Foam::sqrt(sqr(p.x()) + sqr(p.y())) > ringRadius*(1 + 1e-6))
        {
            continue;
        }

        ++nRing;

        // The points of the block mesh are at 45 degrees plus a multiple of
        // 2*dTheta; the points added by refineMesh are halfway between them
        const scalar k = Foam::atan2(p.y(), p.x())/dTheta;
        const label kRound = label(std::round(k));

        if (mag(k - kRound) > 1e-3)
        {
            FatalErrorInFunction
                << "The point " << p << " is not on a radial line of the"
                << " refined ring: check nCirc and the ring radius"
                << exit(FatalError);
        }

        if ((kRound - nCirc) % 2 != 0)
        {
            p.x() *= scale;
            p.y() *= scale;
            ++nMoved;
        }
    }

    if (nMoved == 0)
    {
        FatalErrorInFunction
            << "No points were moved in " << points.objectPath()
            << exit(FatalError);
    }

    points.write();

    Info<< "Moved " << nMoved << " of the " << nRing << " ring points in "
        << points.objectPath() << nl << nl << "End" << nl << endl;

    return 0;
}


// ************************************************************************* //
