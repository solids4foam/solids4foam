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
    Test-curvedPatchGeometry

Description
    Tests the curvedPatchGeometry models on the patches listed in
    constant/curvedBoundaryDict, at every face quadrature point x of these
    patches.

    The flat geometry is tested on every listed patch. It must return x, the
    normal of the face and an area scale of one.

    The cylinder geometry is tested on the listed patches of that type, each
    of which must be a full circular cylinder, as the walls of the annulus
    in applications/test/curvedBoundaryGeometry/case are. It passes if, to
    round-off,
      - the surface point lies on the cylinder, on the radius through x and
        at the same position along the axis,
      - the surface normal is a unit vector along that radius and points out
        of the domain,
      - the area scale is positive,
    and if two sums over the points are much closer to their exact values
    than the area of the flat faces is to the area of the cylinder:
      - weight times area scale, which is the area of the cylinder,
      - weight times area scale times normal, which is zero for a full
        cylinder.

    The analytic geometry is tested in two ways. On each cylinder patch, the
    same cylinder given as a searchableCylinder must return the points and
    normals of the cylinder geometry to round-off, and its area scales to the
    accuracy of the differentiation. A searchableSphere must do the same
    against the closed form, at points near the sphere and for face normals
    inclined to the radius.

Author
    Amirhossein Taran, UCD.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "fvMeshQuadrature.H"
#include "curvedPatchGeometry.H"
#include "compatibilityFunctions.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    if (Pstream::parRun())
    {
        FatalErrorInFunction
            << "This test runs in serial" << abort(FatalError);
    }

    const IOdictionary curvedBoundaryDict
    (
        IOobject
        (
            "curvedBoundaryDict",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    // The face quadrature of the fourth-order schemes
    const fvMeshQuadrature quad(mesh, 3, 2, true);
    auto& quadPoints = compactListListCRef(quad.faceQuadPoints());
    auto& quadWeights = compactListListCRef(quad.faceQuadWeights());

    // Round-off tolerance of the lengths, and the largest allowed ratio of
    // an error of the surface area to the error of the flat faces
    const scalar tolerance = 1e-10;
    const scalar maxAreaErrorRatio = 0.05;
    const scalar twoPi = 8.0*Foam::atan(scalar(1));

    // A flat geometry is tested on every listed patch
    dictionary flatDict;
    flatDict.add("type", word("flat"));

    const vectorField& Sf = mesh.faceAreas();

    // Tolerance for an area scale found by differentiation
    const scalar scaleTolerance = 1e-6;

    // The first listed patch, for the test of the sphere
    label firstListedPatchI = -1;

    bool passed = true;
    label nListedPatches = 0;

    forAll(mesh.boundaryMesh(), patchI)
    {
        const polyPatch& pp = mesh.boundaryMesh()[patchI];

        if (!curvedBoundaryDict.found(pp.name()))
        {
            continue;
        }

        ++nListedPatches;

        if (firstListedPatchI == -1)
        {
            firstListedPatchI = patchI;
        }

        const dictionary& dict = curvedBoundaryDict.subDict(pp.name());
        const word geometryType(dict.lookup("type"));

        // The geometry of the patch. An unknown type stops the test here
        autoPtr<curvedPatchGeometry> geometryPtr =
            curvedPatchGeometry::New(pp, dict);
        const curvedPatchGeometry& geometry = geometryPtr();

        autoPtr<curvedPatchGeometry> flatPtr =
            curvedPatchGeometry::New(pp, flatDict);
        const curvedPatchGeometry& flat = flatPtr();

        // Largest difference of the flat geometry from the point of the
        // face, the normal of the face and an area scale of one
        scalar flatDifference = 0;

        forAll(pp, patchFaceI)
        {
            const label faceI = pp.start() + patchFaceI;
            const vector faceNormal = Sf[faceI]/mag(Sf[faceI]);

            forAll(quadPoints[faceI], qpI)
            {
                const point& x = quadPoints[faceI][qpI];

                point o(point::zero);
                vector n(vector::zero);
                scalar J = 0;
                flat.project(x, faceNormal, o, n, J);

                flatDifference = max
                (
                    flatDifference,
                    mag(o - x) + mag(n - faceNormal) + mag(J - 1)
                );
            }
        }

        const bool flatPassed = flatDifference <= tolerance;

        passed = passed && flatPassed;

        Info<< nl << "Patch " << pp.name() << ", " << pp.size() << " faces"
            << nl
            << "    flat geometry, largest difference  " << flatDifference
            << nl
            << "    flat: " << (flatPassed ? "PASSED" : "FAILED") << endl;

        if (geometryType != "cylinder")
        {
            if (geometryType != "flat")
            {
                Info<< "    the " << geometryType
                    << " geometry of this patch is not tested" << endl;
            }

            continue;
        }

        // The cylinder, read here again to check the projection against it
        const point origin(dict.lookup("origin"));
        vector axis(dict.lookup("axis"));
        axis /= mag(axis);
        const scalar radius = readScalar(dict.lookup("radius"));

        // The same cylinder as an analytic geometry, with its end caps far
        // from the mesh
        const point meshCentre =
            0.5*(mesh.bounds().min() + mesh.bounds().max());
        const point axisCentre =
            origin + ((meshCentre - origin) & axis)*axis;
        const scalar halfLength = mesh.bounds().mag();

        dictionary analyticDict;
        analyticDict.add("type", word("analytic"));
        analyticDict.add("surface", word("searchableCylinder"));
        analyticDict.add("point1", point(axisCentre - halfLength*axis));
        analyticDict.add("point2", point(axisCentre + halfLength*axis));
        analyticDict.add("radius", radius);

        autoPtr<curvedPatchGeometry> analyticPtr =
            curvedPatchGeometry::New(pp, analyticDict);
        const curvedPatchGeometry& analytic = analyticPtr();

        // Largest differences of the analytic geometry from the cylinder
        scalar analyticPoint = 0;
        scalar analyticNormal = 0;
        scalar analyticScale = 0;

        // Largest errors over the quadrature points of the patch
        scalar offCylinder = 0;
        scalar offRadius = 0;
        scalar alongAxis = 0;
        scalar normalLength = 0;
        scalar normalDirection = 0;
        label nInward = 0;
        label nBadScale = 0;

        // Areas of the flat faces from the mesh and from the quadrature,
        // area of the surface, and its closure
        scalar meshArea = 0;
        scalar flatArea = 0;
        scalar surfaceArea = 0;
        vector closure(vector::zero);

        forAll(pp, patchFaceI)
        {
            const label faceI = pp.start() + patchFaceI;
            const vector faceNormal = Sf[faceI]/mag(Sf[faceI]);

            meshArea += mag(Sf[faceI]);

            forAll(quadPoints[faceI], qpI)
            {
                const point& x = quadPoints[faceI][qpI];
                const scalar w = quadWeights[faceI][qpI];

                point o(point::zero);
                vector n(vector::zero);
                scalar J = 0;
                geometry.project(x, faceNormal, o, n, J);

                // Radial parts of x and o, and the unit vector along the
                // radius through o
                const vector dx = x - origin;
                const vector rx = dx - (dx & axis)*axis;
                const vector dO = o - origin;
                const vector ro = dO - (dO & axis)*axis;
                const vector er = ro/mag(ro);

                offCylinder = max(offCylinder, mag(mag(ro) - radius));
                offRadius = max(offRadius, mag((rx/mag(rx)) ^ er));
                alongAxis = max(alongAxis, mag((o - x) & axis));
                normalLength = max(normalLength, mag(mag(n) - 1));
                normalDirection = max(normalDirection, mag(n ^ er));

                if ((n & faceNormal) <= 0)
                {
                    ++nInward;
                }

                if (J <= 0)
                {
                    ++nBadScale;
                }

                flatArea += w;
                surfaceArea += w*J;
                closure += w*J*n;

                point oAnalytic(point::zero);
                vector nAnalytic(vector::zero);
                scalar JAnalytic = 0;
                analytic.project
                (
                    x,
                    faceNormal,
                    oAnalytic,
                    nAnalytic,
                    JAnalytic
                );

                analyticPoint = max(analyticPoint, mag(oAnalytic - o));
                analyticNormal = max(analyticNormal, mag(nAnalytic - n));
                analyticScale = max(analyticScale, mag(JAnalytic - J));
            }
        }

        // Exact area of the full cylinder over the extent of the patch
        // along the axis
        scalar minAxial = GREAT;
        scalar maxAxial = -GREAT;
        forAll(pp.localPoints(), pointI)
        {
            const scalar axial = (pp.localPoints()[pointI] - origin) & axis;
            minAxial = min(minAxial, axial);
            maxAxial = max(maxAxial, axial);
        }
        const scalar exactArea = twoPi*radius*(maxAxial - minAxial);

        const scalar weightError = mag(flatArea - meshArea)/meshArea;
        const scalar flatError = mag(flatArea - exactArea)/exactArea;
        const scalar surfaceError = mag(surfaceArea - exactArea)/exactArea;
        const scalar closureError = mag(closure)/exactArea;

        const bool geometryPassed =
            offCylinder <= tolerance
         && offRadius <= tolerance
         && alongAxis <= tolerance
         && normalLength <= tolerance
         && normalDirection <= tolerance
         && nInward == 0
         && nBadScale == 0
         && weightError <= tolerance;

        const bool areaPassed =
            surfaceError <= max(maxAreaErrorRatio*flatError, tolerance)
         && closureError <= max(maxAreaErrorRatio*flatError, tolerance);

        const bool analyticPassed =
            analyticPoint <= tolerance
         && analyticNormal <= tolerance
         && analyticScale <= scaleTolerance;

        passed = passed && geometryPassed && areaPassed && analyticPassed;

        Info<< "    cylinder of radius " << radius << nl
            << "    surface point off the cylinder     " << offCylinder << nl
            << "    surface point off the radius of x  " << offRadius << nl
            << "    surface point shift along the axis " << alongAxis << nl
            << "    normal length error                " << normalLength
            << nl
            << "    normal off the radius              " << normalDirection
            << nl
            << "    normals into the domain            " << nInward << nl
            << "    area scales not positive           " << nBadScale << nl
            << "    geometry: " << (geometryPassed ? "PASSED" : "FAILED")
            << nl
            << "    exact area                         " << exactArea << nl
            << "    flat face area, relative error     " << flatError << nl
            << "    surface area, relative error       " << surfaceError
            << nl
            << "    closure, relative to the area      " << closureError
            << nl
            << "    area: " << (areaPassed ? "PASSED" : "FAILED") << nl
            << "    analytic geometry of the same cylinder" << nl
            << "    surface point difference           " << analyticPoint
            << nl
            << "    normal difference                  " << analyticNormal
            << nl
            << "    area scale difference              " << analyticScale
            << nl
            << "    analytic: " << (analyticPassed ? "PASSED" : "FAILED")
            << endl;
    }

    if (nListedPatches == 0)
    {
        Info<< nl << "No patch of the mesh is listed in "
            << curvedBoundaryDict.name() << endl;
        passed = false;
    }
    else
    {
        // The analytic geometry of a sphere against the closed form. The
        // patch gives the step of the differentiation only
        const point centre(0.3, -0.2, 0.5);
        const scalar radius = 2;

        dictionary sphereDict;
        sphereDict.add("type", word("analytic"));
        sphereDict.add("surface", word("searchableSphere"));
        sphereDict.add("centre", centre);
        sphereDict.add("radius", radius);

        autoPtr<curvedPatchGeometry> spherePtr = curvedPatchGeometry::New
        (
            mesh.boundaryMesh()[firstListedPatchI],
            sphereDict
        );
        const curvedPatchGeometry& sphere = spherePtr();

        const label nSpherePoints = 12;

        scalar spherePoint = 0;
        scalar sphereNormal = 0;
        scalar sphereScale = 0;

        for (label i = 0; i < nSpherePoints; ++i)
        {
            // A unit vector er from the centre, and a point x on it inside
            // or outside the sphere
            const scalar phi = 0.5*i + 0.2;
            const scalar psi = 0.3*i + 0.4;
            const vector er
            (
                Foam::sin(psi)*Foam::cos(phi),
                Foam::sin(psi)*Foam::sin(phi),
                Foam::cos(psi)
            );
            const scalar r =
                radius*(1 + (i % 2 ? 0.01 : -0.01)*(i + 1)/nSpherePoints);
            const point x = centre + r*er;

            // A face normal at the angle theta to the radius, pointing away
            // from the centre or towards it
            vector t = er ^ vector(0, 0, 1);

            if (mag(t) < 0.1)
            {
                t = er ^ vector(1, 0, 0);
            }

            t /= mag(t);

            const scalar theta = 0.02*i;
            const scalar side = (i % 3 ? 1 : -1);
            const vector faceNormal =
                side*(Foam::cos(theta)*er + Foam::sin(theta)*t);

            point o(point::zero);
            vector n(vector::zero);
            scalar J = 0;
            sphere.project(x, faceNormal, o, n, J);

            // The closest point is on the radius, the normal is along it,
            // and lengths scale by radius/r in both directions around it
            spherePoint = max(spherePoint, mag(o - (centre + radius*er)));
            sphereNormal = max(sphereNormal, mag(n - side*er));
            sphereScale =
                max(sphereScale, mag(J - Foam::cos(theta)*sqr(radius/r)));
        }

        const bool spherePassed =
            spherePoint <= tolerance
         && sphereNormal <= tolerance
         && sphereScale <= scaleTolerance;

        passed = passed && spherePassed;

        Info<< nl << "Analytic geometry of a sphere, " << nSpherePoints
            << " points" << nl
            << "    surface point difference           " << spherePoint << nl
            << "    normal difference                  " << sphereNormal
            << nl
            << "    area scale difference              " << sphereScale << nl
            << "    sphere: " << (spherePassed ? "PASSED" : "FAILED")
            << endl;
    }

    Info<< nl << "Test-curvedPatchGeometry "
        << (passed ? "PASSED" : "FAILED") << nl << endl;

    return passed ? 0 : 1;
}


// ************************************************************************* //
