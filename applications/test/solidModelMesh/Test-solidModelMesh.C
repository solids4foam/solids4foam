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
    Test-solidModelMesh

Description
    Checks who deletes the mesh of a solidModel:
    - a mesh that the model creates is deleted with the model, so a second
      model in the same run creates its own mesh;
    - a mesh that exists before the model is shared, and is left alone when the
      model is deleted.

    Run in a solid case with a mesh. The application returns a non-zero exit
    code if any check fails.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "solidModel.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Print the result of a check. Return the number of failures
label check(const bool pass, const char* description)
{
    Info<< (pass ? "PASS" : "FAIL") << ": " << description << endl;

    return pass ? 0 : 1;
}


int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"

    const word region(dynamicFvMesh::defaultRegion);
    label nFailed = 0;

    // Two models, one after the other
    for (label i = 0; i < 2; ++i)
    {
        {
            autoPtr<solidModel> solid = solidModel::New(runTime, region);

            nFailed += check
            (
                !solid().sharedMesh()
             && runTime.foundObject<dynamicFvMesh>(region),
                "the solid model creates its own mesh"
            );
        }

        nFailed += check
        (
            !runTime.foundObject<dynamicFvMesh>(region),
            "the mesh is deleted with the solid model that created it"
        );
    }

    // A model that shares a mesh. The mesh of a model above, if it was not
    // deleted, would be shared too
    if (!nFailed)
    {
        autoPtr<dynamicFvMesh> mesh = dynamicFvMesh::New
        (
            IOobject
            (
                region,
                runTime.timeName(),
                runTime,
                IOobject::MUST_READ
            )
        );

        {
            autoPtr<solidModel> solid = solidModel::New(runTime, region);

            nFailed += check
            (
                solid().sharedMesh() && &solid().mesh() == &mesh(),
                "the solid model shares an existing mesh"
            );
        }

        nFailed += check
        (
            runTime.foundObject<dynamicFvMesh>(region),
            "a shared mesh is left to its owner"
        );
    }

    if (nFailed)
    {
        Info<< nl << "FAILED: " << nFailed << " checks" << endl;
        return 1;
    }

    Info<< nl << "All checks passed" << endl;
    return 0;
}


// ************************************************************************* //
