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
    Test-curvedBoundaryGeometry

Description
    Tests the curvedBoundaryGeometry mesh object on the mesh of the case.

      - The object read from the optional constant/curvedBoundaryDict has a
        geometry of the listed type on every listed patch, and none on the
        other patches.
      - The boundary quadrature of fvMeshQuadrature has a row for every
        boundary face. On a patch without a geometry it holds the points and
        weights of the flat face and the normal of the face, and on a patch
        with a geometry the projection of these by the geometry. It is the
        same after fvMeshQuadrature::clear().
      - Moving the points that are not on a patch whose geometry is fixed in
        space is accepted, and moving all points stops with an error.
      - With every listed patch given as flat, moving all points is accepted.
      - A dictionary with an entry that is not a patch of the mesh, or with a
        patch entry that is not a dictionary, stops with an error.

    The check of the patches with a geometry is skipped, and reported as
    skipped, if the case lists no patch, as are the two checks of mesh motion
    with a geometry fixed in space if the case lists no such patch.

Author
    Amirhossein Taran, UCD.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "curvedBoundaryGeometry.H"
#include "fvMeshQuadrature.H"
#include "compatibilityFunctions.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Print the result of a check and return it
bool report(const char* description, const bool passed)
{
    Info<< "    " << (passed ? "PASSED" : "FAILED") << ": " << description
        << endl;

    return passed;
}


// Move the mesh to the given points. Return true if this stops with an error
bool movePointsStops(fvMesh& mesh, const pointField& points)
{
    bool stopped = false;

    FatalError.throwExceptions();
    try
    {
        mesh.movePoints(points);
    }
    catch (const Foam::error&)
    {
        stopped = true;
    }
    FatalError.dontThrowExceptions();

    return stopped;
}


// Construct the mesh object from a dictionary. Return true if this stops
// with an error
bool constructionStops(const fvMesh& mesh, const dictionary& dict)
{
    bool stopped = false;

    FatalError.throwExceptions();
    FatalIOError.throwExceptions();
    try
    {
        const curvedBoundaryGeometry geometry(mesh, dict);
    }
    catch (const Foam::error&)
    {
        stopped = true;
    }
    FatalIOError.dontThrowExceptions();
    FatalError.dontThrowExceptions();

    return stopped;
}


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

    const polyBoundaryMesh& patches = mesh.boundaryMesh();

    // The optional dictionary of the case, read here again to check the mesh
    // object against it
    const IOdictionary caseDict
    (
        IOobject
        (
            "curvedBoundaryDict",
            runTime.constant(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE,
            false
        )
    );

    dictionary flatPatchDict;
    flatPatchDict.add("type", word("flat"));

    bool passed = true;
    label nSkipped = 0;


    // The mesh object of the case

    Info<< nl << "Geometry read from the case" << endl;

    // Every listed patch given as flat, the points of the patches whose
    // geometry is fixed in space, and the number of these patches
    dictionary flatDict;
    boolList onFixedPatch(mesh.nPoints(), false);
    label nFixedPatches = 0;

    {
        const curvedBoundaryGeometry& geometry =
            curvedBoundaryGeometry::New(mesh);
        const PtrList<curvedPatchGeometry>& geometries =
            geometry.patchGeometries();

        bool listedMatch = (geometries.size() == patches.size());
        bool typesMatch = true;

        forAll(patches, patchI)
        {
            const word& patchName = patches[patchI].name();
            const bool listed = caseDict.found(patchName);

            if (!listedMatch || listed != bool(geometries.set(patchI)))
            {
                listedMatch = false;
                continue;
            }

            if (!listed)
            {
                continue;
            }

            const curvedPatchGeometry& patchGeometry = geometries[patchI];
            const word listedType
            (
                caseDict.subDict(patchName).lookup("type")
            );

            Info<< "    patch " << patchName << ": " << patchGeometry.type()
                << endl;

            typesMatch = typesMatch && (patchGeometry.type() == listedType);

            flatDict.add(patchName, flatPatchDict);

            if (patchGeometry.fixedInSpace())
            {
                ++nFixedPatches;

                const labelList& meshPoints = patches[patchI].meshPoints();

                forAll(meshPoints, pointI)
                {
                    onFixedPatch[meshPoints[pointI]] = true;
                }
            }
        }

        passed =
            report
            (
                "every listed patch has a geometry, and no other patch",
                listedMatch
            )
         && passed;

        passed =
            report("the geometries are of the listed types", typesMatch)
         && passed;


        // The boundary quadrature of the fourth-order schemes

        Info<< nl << "Boundary quadrature" << endl;

        fvMeshQuadrature quad(mesh, 3, 2, true);

        const label nInternalFaces = mesh.nInternalFaces();
        const vectorField& Sf = mesh.faceAreas();
        const scalar tolerance = 1e-12;

        bool rowsMatch = true;
        scalar flatDifference = 0;
        scalar curvedDifference = 0;
        label nCurvedPatches = 0;
        scalar weightSum = 0;

        {
            auto& faceQP = compactListListCRef(quad.faceQuadPoints());
            auto& faceQW = compactListListCRef(quad.faceQuadWeights());
            auto& points =
                compactListListCRef(quad.curvedBoundaryQuadPoints());
            auto& normals =
                compactListListCRef(quad.curvedBoundaryQuadNormals());
            auto& weights =
                compactListListCRef(quad.curvedBoundaryQuadWeights());

            const label nBoundaryFaces = mesh.nFaces() - nInternalFaces;

            rowsMatch =
                points.size() == nBoundaryFaces
             && normals.size() == nBoundaryFaces
             && weights.size() == nBoundaryFaces;

            forAll(patches, patchI)
            {
                const polyPatch& pp = patches[patchI];
                const bool curved = geometries.set(patchI);

                if (curved)
                {
                    ++nCurvedPatches;
                }

                forAll(pp, patchFaceI)
                {
                    const label faceI = pp.start() + patchFaceI;
                    const label bFaceI = faceI - nInternalFaces;
                    const label nQP = faceQP[faceI].size();

                    if
                    (
                        !rowsMatch
                     || points[bFaceI].size() != nQP
                     || normals[bFaceI].size() != nQP
                     || weights[bFaceI].size() != nQP
                    )
                    {
                        rowsMatch = false;
                        continue;
                    }

                    if (nQP == 0)
                    {
                        continue;
                    }

                    const vector faceNormal = Sf[faceI]/mag(Sf[faceI]);

                    forAll(faceQP[faceI], qpI)
                    {
                        // Expected point, normal and weight
                        point o = faceQP[faceI][qpI];
                        vector n = faceNormal;
                        scalar J = 1;

                        if (curved)
                        {
                            geometries[patchI].project
                            (
                                faceQP[faceI][qpI],
                                faceNormal,
                                o,
                                n,
                                J
                            );
                        }

                        const scalar difference =
                            mag(points[bFaceI][qpI] - o)
                          + mag(normals[bFaceI][qpI] - n)
                          + mag(weights[bFaceI][qpI] - faceQW[faceI][qpI]*J);

                        if (curved)
                        {
                            curvedDifference =
                                max(curvedDifference, difference);
                        }
                        else
                        {
                            flatDifference = max(flatDifference, difference);
                        }

                        weightSum += weights[bFaceI][qpI];
                    }
                }
            }
        }

        passed =
            report
            (
                "it has a row for every boundary face, of the size of the"
                " face quadrature",
                rowsMatch
            )
         && passed;

        passed =
            report
            (
                "on the patches without a geometry it is that of the flat"
                " faces",
                rowsMatch && flatDifference <= tolerance
            )
         && passed;

        if (nCurvedPatches == 0)
        {
            Info<< "    SKIPPED: the case lists no patch" << endl;

            ++nSkipped;
        }
        else
        {
            passed =
                report
                (
                    "on the patches with a geometry it is the projection by"
                    " the geometry",
                    rowsMatch && curvedDifference <= tolerance
                )
             && passed;
        }

        // The sum of the weights, which is the area of the true boundary,
        // must be the same when the quadrature is calculated again
        quad.clear();

        scalar weightSumAgain = 0;

        {
            auto& weights =
                compactListListCRef(quad.curvedBoundaryQuadWeights());

            forAll(weights, bFaceI)
            {
                forAll(weights[bFaceI], qpI)
                {
                    weightSumAgain += weights[bFaceI][qpI];
                }
            }
        }

        passed =
            report
            (
                "it is the same after fvMeshQuadrature::clear()",
                rowsMatch && mag(weightSumAgain - weightSum) <= tolerance
            )
         && passed;
    }


    // Mesh motion. The displacement is small against the cells of the mesh

    const pointField points0(mesh.points());
    const vector shift(1e-3*mesh.bounds().mag(), 0, 0);

    const pointField allPointsMoved(points0 + shift);
    pointField freePointsMoved(points0);

    forAll(freePointsMoved, pointI)
    {
        if (!onFixedPatch[pointI])
        {
            freePointsMoved[pointI] += shift;
        }
    }

    Info<< nl << "Mesh motion with the geometry of the case" << endl;

    if (nFixedPatches == 0)
    {
        Info<< "    SKIPPED: no listed patch has a geometry that is fixed in"
            << " space" << endl;

        nSkipped += 2;
    }
    else
    {
        passed =
            report
            (
                "moving the points off the patches whose geometry is fixed"
                " in space is accepted",
                !movePointsStops(mesh, freePointsMoved)
            )
         && passed;

        mesh.movePoints(points0);

        passed =
            report
            (
                "moving all points stops with an error",
                movePointsStops(mesh, allPointsMoved)
            )
         && passed;

        mesh.movePoints(points0);
    }

    curvedBoundaryGeometry::Delete(mesh);

    Info<< nl << "Mesh motion with every listed patch given as flat" << endl;

    {
        const curvedBoundaryGeometry flatGeometry(mesh, flatDict);

        passed =
            report
            (
                "moving all points is accepted",
                !movePointsStops(mesh, allPointsMoved)
            )
         && passed;

        mesh.movePoints(points0);
    }


    // Dictionaries with errors

    Info<< nl << "Dictionaries with errors" << endl;

    dictionary unknownPatchDict(flatDict);
    unknownPatchDict.add("notAPatchOfThisMesh", flatPatchDict);

    passed =
        report
        (
            "an entry that is not a patch of the mesh stops with an error",
            constructionStops(mesh, unknownPatchDict)
        )
     && passed;

    dictionary notADictionaryDict;
    notADictionaryDict.add(patches[0].name(), word("flat"));

    passed =
        report
        (
            "a patch entry that is not a dictionary stops with an error",
            constructionStops(mesh, notADictionaryDict)
        )
     && passed;


    Info<< nl << "Test-curvedBoundaryGeometry "
        << (passed ? "PASSED" : "FAILED");

    if (nSkipped > 0)
    {
        Info<< " (" << nSkipped << " checks skipped)";
    }

    Info<< nl << endl;

    return passed ? 0 : 1;
}


// ************************************************************************* //
