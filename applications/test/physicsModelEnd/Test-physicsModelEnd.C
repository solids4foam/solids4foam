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
    Test-physicsModelEnd

Description
    Checks that the properties dictionaries of a physics model leave the object
    registry of Time when the model is deleted, after its end() function has
    renamed and written them.

    A name that is left in the registry refers to a deleted object, which Time
    reads when it is destroyed.

    Run in a case with a mesh. The application returns a non-zero exit code if
    any check fails.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "physicsModel.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"

    wordList names(4);
    names[0] = "physicsProperties";
    names[1] = "fluidProperties";
    names[2] = "solidProperties";
    names[3] = "fsiProperties";

    boolList used(names.size(), false);

    {
        autoPtr<physicsModel> physics = physicsModel::New(runTime);

        forAll(names, i)
        {
            used[i] = runTime.found(names[i]);
        }

        physics().end();
    }

    label nFailed = 0;

    forAll(names, i)
    {
        if (used[i])
        {
            const bool pass =
                !runTime.found(names[i])
             && !runTime.found(names[i] + ".withDefaultValues");

            Info<< (pass ? "PASS" : "FAIL") << ": " << names[i]
                << (pass ? " leaves" : " is left in")
                << " the registry when the model is deleted" << endl;

            if (!pass)
            {
                ++nFailed;
            }
        }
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
