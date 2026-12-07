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

Function
    Foam::bdfFsiCheck

Description
    Stops with a fatal error if the fluid ddt scheme is BDF.

    The Robin interface updates of pimpleFluid, fluidModel and interFluid,
    elasticWallVelocity, elasticSlipWallVelocity and the Robin coefficient of
    elasticWallPressure choose their form by the name of the ddt scheme,
    Euler or backward. With BDF they would take their
    Euler form or skip the update without saying so, and the FSI coupling
    would not be consistent with the fluid ddt. These sites call this check
    until they take their weights from bdfDdtScheme::fieldWeights instead.

    The scheme is checked for ddt(U), used by pimpleFluid, and ddt(rho,U),
    used by interFluid, so that BDF selected for either key is caught
    whatever the fluid model. If either key is given in ddtSchemes, only the
    given key or keys are checked, as the fluid model uses the key it was
    given and the other key's fallback to default does not apply; the
    default scheme is checked only if neither key is given.

    Fluid-only cases, on static or moving meshes, do not reach these sites.
    newMovingWallVelocity takes its weights from bdfDdtScheme::fieldWeights,
    so it can be used with BDF, as can OpenFOAM's movingWallVelocity, whose
    normal wall velocity comes from meshPhi.

Author
    David Kelly, UCD.

\*---------------------------------------------------------------------------*/

#ifndef bdfFsiCheck_H
#define bdfFsiCheck_H

#include "error.H"
#include "word.H"
#include "fvMesh.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

//- Stop if ddtScheme, the scheme name read for ddtName, is BDF. The caller
//  is named in the message by functionName.
inline void bdfFsiCheck
(
    const word& ddtScheme,
    const word& ddtName,
    const char* functionName
)
{
    if (ddtScheme == "BDF")
    {
        FatalErrorIn(functionName)
            << "The ddt scheme of " << ddtName << " is BDF, which is not yet"
            << " consistent with the fluid-solid interaction coupling: this"
            << " part of it supports only the Euler and backward schemes."
            << nl << "Use Euler or backward for " << ddtName
            << " in fluid-solid interaction cases."
            << exit(FatalError);
    }
}


//- Stop if the ddt scheme of the momentum equation, ddt(UName) or
//  ddt(rho,UName), is BDF
inline void bdfFsiCheck
(
    const fvMesh& mesh,
    const word& UName,
    const char* functionName
)
{
    // Filled element by element: foam-extend would read a two-element
    // initialiser list as an iterator range
    wordList ddtNames(2);
    ddtNames[0] = "ddt(" + UName + ')';
    ddtNames[1] = "ddt(rho," + UName + ')';

    // Read the dictionary rather than look the schemes up, as a case need
    // not give a scheme for a key its fluid model does not use
#ifdef OPENFOAM_NOT_EXTEND
    const dictionary& ddtDict = mesh.schemesDict().subDict("ddtSchemes");
#else
    const dictionary& ddtDict =
        mesh.schemesDict().schemesDict().subDict("ddtSchemes");
#endif

    // Check only the keys given explicitly, as the key the fluid model does
    // not use would otherwise fall back to default; check default only if
    // neither key is given
    bool foundKey = false;

    forAll(ddtNames, i)
    {
        if (ddtDict.found(ddtNames[i]))
        {
            foundKey = true;

            bdfFsiCheck
            (
                word(ddtDict.lookup(ddtNames[i])),
                ddtNames[i],
                functionName
            );
        }
    }

    if (!foundKey && ddtDict.found("default"))
    {
        bdfFsiCheck
        (
            word(ddtDict.lookup("default")),
            ddtNames[0],
            functionName
        );
    }
}

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
